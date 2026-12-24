#!/usr/bin/env python3
"""Check box shapes and molecular extents over the trajectories."""
import os
import re
import sys
import json
import time
import hashlib
import argparse
import platform
import glob
import numpy as np
import multiprocessing as mp

ORTHO_OFFDIAG_TOL_NM = 1e-9
D_MAX_CHEM_NM = 2.5
UNIQUE_IMAGE_MARGIN = 2.0
CUTOFF_NM = 0.6
L_BOND_MAX_NM = 0.6
HALF_BOX_TOL = 1e-6
N_EXPECTED = 114
N_COPIES_EXPECTED = 1200
N_TIMEBLOCKS = 6
GRID_RESIDUAL_TOL_PS = 0.5
FP_SAMPLES = 32
FP_BLOCK = 1 << 20
SCHEMA_VERSION = 'box_dmol-rev5-result-v1'
SCRIPT_VERSION = 'box_dmol_audit-rev5.2-2026-07-25'

_REASON = {0: None, 1: 'non_orthorhombic_box', 2: 'half_box_tie_intramolecular',
           3: 'molecule_exceeds_chem_bound'}


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=False, allow_nan=False)


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def full_sha256(path, chunk=32 << 20):
    st = os.stat(path)
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(chunk), b''):
            h.update(blk)
    st2 = os.stat(path)
    return dict(algorithm='sha256', digest=h.hexdigest(), size_bytes=st.st_size,
                mtime_ns_at_hash=st.st_mtime_ns, integrity_level='FULL_SHA256',
                stable_during_hash=(st.st_size == st2.st_size
                                    and st.st_mtime_ns == st2.st_mtime_ns))


def sampled_fingerprint(path, relpath, n=FP_SAMPLES, block=FP_BLOCK):
    st = os.stat(path)
    size = st.st_size
    seed = int(_sha(f'{relpath}:{size}'.encode())[:16], 16)
    rng = np.random.default_rng(seed)
    offs = {0}
    if size > block:
        offs.add(max(0, size - block))
    for _ in range(n):
        offs.add(int(rng.integers(0, max(1, size - block))))
    offs = sorted(offs)
    h = hashlib.sha256()
    h.update(np.asarray([size] + offs, '<i8').tobytes())
    with open(path, 'rb') as f:
        for o in offs:
            f.seek(o)
            h.update(f.read(block))
    return dict(integrity_level='SAMPLED_FINGERPRINT', digest=h.hexdigest(),
                size_bytes=size, mtime_ns=st.st_mtime_ns,
                sample_block_bytes=block, sample_count=len(offs))


def read_solute_index(ndx_path):
    grp, cur = {}, None
    with open(ndx_path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('['):
                cur = line.strip('[] ').strip()
                grp[cur] = []
            elif cur and line:
                grp[cur] += [int(x) - 1 for x in line.split()]
    if 'Solute' not in grp:
        raise KeyError(f'{ndx_path} has no [Solute]')
    return grp['Solute']


def read_ncopies(meta_path):
    vals = []
    with open(meta_path) as fh:
        for line in fh:
            if line.lstrip().startswith('#'):
                continue
            m = re.match(r'\s*ncopies_actual\s*=\s*(\d+)\b', line)
            if m:
                vals.append(int(m.group(1)))
    if len(vals) != 1:
        raise ValueError(f'{meta_path}: ncopies_actual not unique (uncommented matches={len(vals)})')
    return vals[0]


def read_meta_dt_ps(meta_path):
    keys = ('dt_save_ps', 'xtc_dt_ps', 'save_interval_ps', 'nstxout_ps')
    try:
        with open(meta_path) as fh:
            for line in fh:
                if line.lstrip().startswith('#'):
                    continue
                for k in keys:
                    m = re.match(r'\s*' + k + r'\s*=\s*([0-9.]+)\b', line)
                    if m:
                        return float(m.group(1))
    except Exception:
        pass
    return None


def validate_solute_indices(solute_idx, n_atoms, ncopies_expected):
    a = np.asarray(solute_idx)
    if a.ndim != 1 or a.size == 0:
        raise ValueError('solute_empty_or_not_1d')
    if not np.issubdtype(a.dtype, np.integer):
        raise ValueError('solute_non_integer_index')
    if np.any(a < 0):
        raise ValueError('solute_negative_index')
    if np.any(a >= n_atoms):
        raise ValueError('solute_index_out_of_bounds')
    if int(ncopies_expected) <= 0:
        raise ValueError('ncopies_expected_nonpositive')
    if a.size % int(ncopies_expected) != 0:
        raise ValueError('solute_len_not_divisible_by_ncopies')
    if not np.array_equal(a, np.arange(int(a[0]), int(a[0]) + a.size)):
        raise ValueError('solute_not_strictly_ascending_contiguous')
    bpm = a.size // int(ncopies_expected)
    blocks = [a[i * bpm:(i + 1) * bpm] for i in range(int(ncopies_expected))]
    return blocks, bpm


def check_template_consistency(atom_names, resnames, ncopies, bpm):
    an = np.asarray(atom_names).reshape(int(ncopies), int(bpm))
    rn = np.asarray(resnames).reshape(int(ncopies), int(bpm))
    for i in range(1, int(ncopies)):
        if not (np.array_equal(an[i], an[0]) and np.array_equal(rn[i], rn[0])):
            raise ValueError(f'molecule_block_{i}_template_differs_from_copy0')
    return True


def check_box_frame(M):
    M = np.asarray(M, float)
    if not np.all(np.isfinite(M)):
        raise ValueError('non_finite_box')
    diag = np.diag(M).copy()
    if np.any(diag <= 0):
        raise ValueError('non_positive_box_length')
    offdiag = float(np.abs(M - np.diag(diag)).max())
    return offdiag, diag


def canonical_wrap(sp_raw, L):
    sp_raw = np.asarray(sp_raw, float)
    L = np.asarray(L, float)
    n_out = int(np.count_nonzero((sp_raw < 0) | (sp_raw >= L)))
    wrapped = np.minimum(np.mod(sp_raw, L), np.nextafter(L, 0.0))
    return wrapped, n_out


def vectorized_extent(solute_pos_nm, ncopies, bpm, L, anchor_index=0):
    P = np.asarray(solute_pos_nm, float).reshape(int(ncopies), int(bpm), 3)
    L = np.asarray(L, float)
    a = P[:, anchor_index:anchor_index + 1, :]
    rel = P - a
    rel = rel - L * np.round(rel / L)
    whole = a + rel
    return (whole.max(axis=1) - whole.min(axis=1)).max(axis=1)


def frame_half_box_tie(solute_pos_nm, ncopies, bpm, L, anchor_index=0, tol=HALF_BOX_TOL):
    P = np.asarray(solute_pos_nm, float).reshape(int(ncopies), int(bpm), 3)
    L = np.asarray(L, float)
    ratio = (P - P[:, anchor_index:anchor_index + 1, :]) / L
    return bool(np.any(np.abs(np.abs(ratio - np.round(ratio)) - 0.5) < tol))


def classify_frame_support(offdiag, tie, extent_max):
    if offdiag >= ORTHO_OFFDIAG_TOL_NM:
        return 1
    if tie:
        return 2
    if extent_max >= D_MAX_CHEM_NM:
        return 3
    return 0


def dedup_time_contract(times, payload_hashes, dt_ps, origin_ps=None,
                        grid_residual_tol_ps=GRID_RESIDUAL_TOL_PS):
    n = len(times)
    if n == 0:
        return [], []
    ts = [float(t) for t in times]
    tol = float(grid_residual_tol_ps)
    maxabs = max((abs(t) for t in ts), default=0.0)
    ulp32 = float(np.spacing(np.float32(maxabs))) if maxabs > 0 else 0.0
    if tol <= 4.0 * ulp32:
        raise ValueError(f'grid_residual_tol_ps={tol} <= 4×float32-ULP(max|t|={maxabs})={4*ulp32:g}; tol must be increased')
    origin = ts[0] if origin_ps is None else float(origin_ps)
    slots = []
    for i, t in enumerate(ts):
        s = int(round((t - origin) / float(dt_ps)))
        if abs(t - (origin + s * float(dt_ps))) > tol:
            raise ValueError(f'off_grid@frame{i}: t={t} residual>{tol} (not on the frozen grid; includes out-of-order such as 40→36)')
        slots.append(s)
    canon_idx = [0]
    dropped = []
    for i in range(1, n):
        prev = canon_idx[-1]
        if slots[i] < slots[prev]:
            raise ValueError(f'time_reversal@frame{i}: slot {slots[i]} < prev canonical {slots[prev]}')
        if slots[i] == slots[prev]:  # same slot = same nominal time
            if payload_hashes[i] == payload_hashes[prev]:
                dropped.append((i, ts[i], payload_hashes[i].hex()))
                continue
            raise ValueError(f'same_slot_different_payload@frame{i}: slot={slots[i]}')
        canon_idx.append(i)
    return canon_idx, dropped


def parse_seq_seed(relrun):
    base = os.path.basename(relrun.rstrip('/'))
    m = re.match(r'cg_([A-Za-z0-9]+)_martini\d+_path_s(\d+)$', base)
    if m:
        return m.group(1), 's' + m.group(2)
    return None, None


def audit_run(run_dir, root, gro_name, xtc_name, ndx_name, meta_name, xtc_level='fingerprint'):
    import MDAnalysis as mda
    import morphology_engine_v21 as _E
    assert ORTHO_OFFDIAG_TOL_NM == _E.ORTHO_OFFDIAG_TOL_NM, 'ORTHO_OFFDIAG_TOL_NM drift: audit vs engine'
    relrun = os.path.relpath(run_dir, root)
    gro = os.path.join(run_dir, gro_name)
    ndx = os.path.join(run_dir, ndx_name)
    meta = os.path.join(run_dir, meta_name)
    xtcs = sorted(glob.glob(os.path.join(run_dir, xtc_name)))
    for f in (gro, ndx, meta):
        if not os.path.exists(f):
            raise FileNotFoundError(f)
    if len(xtcs) != 1:
        raise NotImplementedError(f'rev5 dedup contract single segment only; this run has {len(xtcs)} segments, multi-segment to be implemented')
    xtc = xtcs[0]

    small = {'gro': full_sha256(gro), 'ndx': full_sha256(ndx), 'meta': full_sha256(meta)}
    relx = os.path.join(relrun, os.path.basename(xtc))
    xh = full_sha256(xtc) if xtc_level == 'full' else sampled_fingerprint(xtc, relx)
    segment = dict(segment_id=0, segment_relpath=relx, **xh)

    ncopies_meta = read_ncopies(meta)
    if ncopies_meta != N_COPIES_EXPECTED:
        raise ValueError(f'ncopies_actual={ncopies_meta} != expected {N_COPIES_EXPECTED}')
    solute = read_solute_index(ndx)
    u = mda.Universe(gro, xtc)
    n_atoms = len(u.atoms)
    solute_arr = np.asarray(solute, dtype=np.int64)
    blocks, bpm = validate_solute_indices(solute_arr, n_atoms, N_COPIES_EXPECTED)
    if int(solute_arr[0]) != 0 or int(solute_arr[-1]) != N_COPIES_EXPECTED * bpm - 1:
        raise ValueError(f'Solute start and end should be 0..{N_COPIES_EXPECTED*bpm-1}, actual {solute_arr[0]}..{solute_arr[-1]}')
    check_template_consistency(u.atoms.names[solute_arr], u.atoms.resnames[solute_arr],
                               N_COPIES_EXPECTED, bpm)

    n_total = len(u.trajectory)
    times = np.empty(n_total)
    ph_list = [b''] * n_total
    offdiag_f = np.empty(n_total)
    Lmin_f = np.empty(n_total)
    extmax_f = np.empty(n_total)
    argmol_f = np.empty(n_total, dtype=np.int64)
    reason_f = np.empty(n_total, dtype=np.int64)
    nout_f = np.empty(n_total, dtype=np.int64)
    for fi, ts in enumerate(u.trajectory):
        M = ts.triclinic_dimensions * 0.1
        offdiag, L = check_box_frame(M)
        sp, n_out = canonical_wrap(u.atoms.positions[solute_arr] * 0.1, L)
        if not np.all(np.isfinite(sp)):
            raise ValueError('non_finite_coordinate')
        ext = vectorized_extent(sp, N_COPIES_EXPECTED, bpm, L)
        tie = frame_half_box_tie(sp, N_COPIES_EXPECTED, bpm, L)
        emax = float(ext.max())
        times[fi] = float(ts.time)
        ph_list[fi] = hashlib.sha256(np.ascontiguousarray(M, '<f8').tobytes()
                                     + np.ascontiguousarray(sp, '<f4').tobytes()).digest()
        offdiag_f[fi] = offdiag
        Lmin_f[fi] = float(L.min())
        extmax_f[fi] = emax
        argmol_f[fi] = int(ext.argmax())
        reason_f[fi] = classify_frame_support(offdiag, tie, emax)
        nout_f[fi] = n_out

    dt_meta = read_meta_dt_ps(meta)
    diffs = np.diff(times)
    pos_diffs = diffs[diffs > 1e-9]
    dt_ps = float(dt_meta) if (dt_meta and dt_meta > 0) else (float(np.median(pos_diffs)) if pos_diffs.size else 1.0)

    canon_idx, dropped = dedup_time_contract(list(times), ph_list, dt_ps)
    ci = np.asarray(canon_idx, dtype=np.int64)
    n_raw, n_canon, n_dedup = n_total, len(ci), len(dropped)

    offdiag_max = float(offdiag_f[ci].max())
    Lmin = float(Lmin_f[ci].min())
    ext_c = extmax_f[ci]
    tc = times[ci]
    reason_c = reason_f[ci]
    extent_max = float(ext_c.max())
    quant = {str(q): float(np.quantile(ext_c, q)) for q in (0.5, 0.9, 0.99, 1.0)}
    na_mask = reason_c != 0
    n_valid = int((~na_mask).sum()); n_NA = int(na_mask.sum())
    na_reason_counts = {}
    for code in (1, 2, 3):
        c = int((reason_c == code).sum())
        if c:
            na_reason_counts[_REASON[code]] = c
    n_outside = int(nout_f[ci].sum())

    tmin, tmax = float(tc.min()), float(tc.max())
    span = (tmax - tmin) if tmax > tmin else 1.0
    blk = np.minimum(((tc - tmin) / span * N_TIMEBLOCKS).astype(int), N_TIMEBLOCKS - 1)
    na_by_timeblock = [int(na_mask[blk == b].sum()) for b in range(N_TIMEBLOCKS)]
    na_longtable = []
    for j in np.where(na_mask)[0]:
        gj = int(ci[j])
        na_longtable.append(dict(frame=gj, time_ps=float(times[gj]), reason=_REASON[int(reason_f[gj])],
                                 molecule=int(argmol_f[gj]), extent_nm=float(extmax_f[gj])))
    first_fail = na_longtable[0] if na_longtable else None

    margin = (Lmin / 2.0 / extent_max) if extent_max > 0 else None
    contour = _E.contour_support_bound(bpm, [Lmin, Lmin, Lmin])
    if not (contour['cond1_intramolecular'] and contour['cond2_multiimage']):
        raise ValueError(f'contour_support_domain_violated: {contour}')

    sd = hashlib.sha256((relrun + '|ncopies=' + str(N_COPIES_EXPECTED) + '|bpm=' + str(bpm) + '|').encode())
    for gi in ci:
        sd.update(np.asarray([gi], '<i8').tobytes())
        sd.update(np.asarray([times[gi]], '<f8').tobytes())
        sd.update(ph_list[int(gi)])
    audit_stream_digest = sd.hexdigest()

    na_dedup_digest = _sha(canon([
        [[d['frame'], round(d['time_ps'], 6), d['reason'], d['molecule'], round(d['extent_nm'], 9)]
         for d in na_longtable],
        [[int(f), round(float(t), 6)] for (f, t, h) in dropped]]).encode())

    seq, seed = parse_seq_seed(relrun)
    rec = dict(
        run=relrun, seq=seq, seed=seed, ncopies=N_COPIES_EXPECTED, bpm=bpm, n_solute=int(solute_arr.size),
        n_segments=1, segment=segment,
        n_raw_frames=n_raw, n_canonical_frames=n_canon, n_deduplicated=n_dedup,
        dropped_frames=[dict(frame=f, time_ps=t, payload_hex=h[:16]) for (f, t, h) in dropped],
        dt_ps=dt_ps, dt_source=('meta' if (dt_meta and dt_meta > 0) else 'measured_median'),
        n_coordinates_outside_before_wrap=n_outside,
        offdiag_max_nm=offdiag_max,
        orthorhombic_all_frames=bool(offdiag_max < ORTHO_OFFDIAG_TOL_NM),
        Lmin_nm=Lmin, L_axes_first=[float(x) for x in np.diag(u.trajectory[int(ci[0])].triclinic_dimensions * 0.1)],
        engine_reconstruction_extent_max_nm=extent_max,
        engine_reconstruction_extent_quantiles_nm=quant,
        n_frames_valid=n_valid, n_frames_NA_technical=n_NA,
        na_reason_counts=na_reason_counts, na_by_timeblock=na_by_timeblock,
        na_longtable=na_longtable, first_na_frame=first_fail, na_dedup_digest=na_dedup_digest,
        Dmol_lt_chem_bound=bool(extent_max < D_MAX_CHEM_NM),
        unique_image_margin=margin,
        unique_image_ok=bool(margin is not None and margin >= UNIQUE_IMAGE_MARGIN),
        contour_support=contour,
        audit_stream_digest=audit_stream_digest,
        small_file_hashes={k: v['digest'] for k, v in small.items()})
    rec['run_digest'] = _sha(canon(dict(
        run=relrun, small={k: v['digest'] for k, v in small.items()},
        segment=(segment['segment_relpath'], segment['digest'], segment['integrity_level']))).encode())
    return rec


def _worker(args):
    try:
        return audit_run(*args)
    except Exception as e:
        return dict(run=os.path.relpath(args[0], args[1]), error=f'{type(e).__name__}: {e}')


_RESULT_FIELDS = (
    'run', 'seq', 'seed', 'ncopies', 'bpm', 'n_solute', 'n_segments',
    'n_raw_frames', 'n_canonical_frames', 'n_deduplicated', 'dt_ps', 'dt_source',
    'n_coordinates_outside_before_wrap',
    'offdiag_max_nm', 'orthorhombic_all_frames', 'Lmin_nm',
    'engine_reconstruction_extent_max_nm', 'engine_reconstruction_extent_quantiles_nm',
    'n_frames_valid', 'n_frames_NA_technical', 'na_reason_counts', 'na_by_timeblock',
    'na_dedup_digest',
    'audit_stream_digest',
    'Dmol_lt_chem_bound', 'unique_image_margin', 'unique_image_ok', 'contour_support')


def result_projection(rows, passed):
    proj = []
    for r in sorted(rows, key=lambda x: x.get('run', '')):
        if 'error' in r:
            proj.append(dict(run=r['run'], error=r['error']))
        else:
            proj.append({k: r[k] for k in _RESULT_FIELDS})
    return dict(schema_version=SCHEMA_VERSION, passed=bool(passed), runs=proj)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--root', required=True)
    ap.add_argument('--gro', default='md.gro')
    ap.add_argument('--xtc', default='md.xtc')
    ap.add_argument('--ndx', default='index.ndx')
    ap.add_argument('--meta', default='meta.txt')
    ap.add_argument('--xtc-level', default='fingerprint', choices=['fingerprint', 'full'])
    ap.add_argument('--nproc', type=int, default=8)
    ap.add_argument('--expect', type=int, default=N_EXPECTED)
    ap.add_argument('--out', default='box_dmol_report.json')
    a = ap.parse_args()

    script_sha_start = full_sha256(os.path.abspath(__file__))
    manifest_sha_start = full_sha256(a.manifest)
    expected = [ln.strip() for ln in open(a.manifest) if ln.strip() and not ln.startswith('#')]
    if len(expected) != a.expect:
        sys.exit(f'manifest {len(expected)} entries != expected {a.expect}, refusing to run')
    if len(set(expected)) != len(expected):
        sys.exit('manifest has duplicates, refusing to run')
    manifest_semantic_digest = _sha(canon(expected).encode())

    t0 = time.time()
    jobs = [(os.path.join(a.root, d) if not os.path.isabs(d) else d, a.root,
             a.gro, a.xtc, a.ndx, a.meta, a.xtc_level) for d in expected]
    if a.nproc > 1:
        with mp.Pool(a.nproc) as pool:
            rows = pool.map(_worker, jobs)
    else:
        rows = [_worker(j) for j in jobs]
    wall = time.time() - t0
    script_sha_end = full_sha256(os.path.abspath(__file__))
    manifest_sha_end = full_sha256(a.manifest)
    script_manifest_stable = (script_sha_start['digest'] == script_sha_end['digest']
                              and manifest_sha_start['digest'] == manifest_sha_end['digest'])

    ok_rows = [r for r in rows if 'error' not in r]
    n_ok = len(ok_rows)
    all_ortho = all(r['orthorhombic_all_frames'] for r in ok_rows) if ok_rows else False
    all_uniq = all(r['unique_image_ok'] for r in ok_rows) if ok_rows else False
    all_dmol = all(r['Dmol_lt_chem_bound'] for r in ok_rows) if ok_rows else False
    all_contour = all(r['contour_support']['cond1_intramolecular']
                      and r['contour_support']['cond2_multiimage'] for r in ok_rows) if ok_rows else False
    total_NA = sum(r['n_frames_NA_technical'] for r in ok_rows)
    total_dedup = sum(r['n_deduplicated'] for r in ok_rows)
    total_outside = sum(r['n_coordinates_outside_before_wrap'] for r in ok_rows)
    passed = (len(expected) == len(rows) == n_ok == a.expect
              and all_ortho and all_uniq and all_dmol and all_contour and total_NA == 0
              and script_manifest_stable)

    contract = dict(ORTHO_OFFDIAG_TOL_NM=ORTHO_OFFDIAG_TOL_NM, D_MAX_CHEM_NM=D_MAX_CHEM_NM,
                    UNIQUE_IMAGE_MARGIN=UNIQUE_IMAGE_MARGIN, CUTOFF_NM=CUTOFF_NM,
                    L_BOND_MAX_NM=L_BOND_MAX_NM, N_EXPECTED=a.expect, N_COPIES_EXPECTED=N_COPIES_EXPECTED,
                    N_TIMEBLOCKS=N_TIMEBLOCKS, GRID_RESIDUAL_TOL_PS=GRID_RESIDUAL_TOL_PS,
                    xtc_level=a.xtc_level)
    contract_sha = _sha(canon(contract).encode())
    rows_by_run = {r['run']: r for r in rows}
    ordered_run_digests = [rows_by_run[os.path.relpath(os.path.join(a.root, d), a.root)].get('run_digest', 'ERR')
                           for d in expected]
    panel_digest = _sha(canon(ordered_run_digests).encode())

    proj = result_projection(rows, passed)
    result_digest = _sha(canon(proj).encode())
    import MDAnalysis as _mda
    env = dict(python=platform.python_version(), numpy=np.__version__,
               mdanalysis=_mda.__version__, script_version=SCRIPT_VERSION)
    analysis_run_id = _sha(canon(dict(
        schema_version=SCHEMA_VERSION, panel_digest=panel_digest, contract_sha=contract_sha,
        script_sha=script_sha_start['digest'], manifest_sha=manifest_sha_start['digest'],
        manifest_semantic_digest=manifest_semantic_digest, result_digest=result_digest,
        environment=env)).encode())

    summ = dict(
        contract=contract, contract_sha=contract_sha,
        n_expected=len(expected), n_found=len(rows), n_ok=n_ok,
        all_orthorhombic=all_ortho, all_unique_image_ok=all_uniq, all_dmol_lt_chem=all_dmol,
        all_contour_conditions=all_contour, total_frames_NA_technical=total_NA,
        total_frames_deduplicated=total_dedup, total_coordinates_outside_before_wrap=total_outside,
        passed=passed, wall_seconds=round(wall, 1), nproc=a.nproc,
        schema_version=SCHEMA_VERSION, panel_digest=panel_digest, result_digest=result_digest,
        analysis_run_id=analysis_run_id,
        script_sha256_start=script_sha_start['digest'], script_sha256_end=script_sha_end['digest'],
        manifest_sha256_start=manifest_sha_start['digest'], manifest_sha256_end=manifest_sha_end['digest'],
        manifest_semantic_digest=manifest_semantic_digest,
        script_manifest_stable=script_manifest_stable,
        environment=env, rows=rows)
    try:
        body = canon(summ)
    except ValueError as e:
        bad = [r['run'] for r in rows if 'error' not in r
               and not all(np.isfinite(v) for v in (r['offdiag_max_nm'], r['Lmin_nm'],
                           r['engine_reconstruction_extent_max_nm']))]
        with open(a.out + '.partial', 'w') as f:
            json.dump(summ, f, allow_nan=True, default=str)
        sys.exit(f'canon failed (non-finite value): {e}; suspected run={bad}; written to {a.out}.partial')
    with open(a.out, 'w') as f:
        f.write(body)
    with open(a.out + '.sha256', 'w') as f:
        f.write(_sha(body.encode()) + '  ' + os.path.basename(a.out) + '\n')

    print(f"verified {len(rows)}/{a.expect} run, {wall:.0f}s @nproc={a.nproc} → {a.out}(+.sha256)")
    print(f"  n_ok={n_ok} all_orthogonal={all_ortho} all_unique={all_uniq} all_Dmol<{D_MAX_CHEM_NM}={all_dmol} "
          f"all_contour={all_contour} total_NA={total_NA} total_dedup={total_dedup} total_outside_box={total_outside} → passed={passed}")
    print(f"  result_digest={result_digest[:16]} analysis_run_id={analysis_run_id[:16]} "
          f"script/manifest_stable={script_manifest_stable}")
    if ok_rows:
        mx = max(ok_rows, key=lambda r: r['engine_reconstruction_extent_max_nm'])
        mn = min(ok_rows, key=lambda r: (r['unique_image_margin'] or 9e9))
        print(f"  max extent: {mx['run']} = {mx['engine_reconstruction_extent_max_nm']:.2f}nm; "
              f"min margin: {mn['run']} = {mn['unique_image_margin']:.1f}×")
    sys.exit(0 if passed else 2)


if __name__ == '__main__':
    main()
