#!/usr/bin/env python3
"""1b, G4 part: per-frame arrays of the KWW/WKW operation arms, regressed exactly on the signed reads.

Runs on the node that holds the trajectories (m3: KWW/WKW A and OFF; xb3n: KWW H and H').  All physics and graph code
is the original: the functions and constants of the original reading program, loaded unchanged and SHA-checked by
graph_R_read.load_math() of the portable package, and the first-paper graph code, SHA-checked by
load_frozen_graph_code().  This program adds bookkeeping only: it keeps per-frame arrays that the original program
computed and then discarded (component membership and winding rank, association edges, site-level contact keys,
per-peptide site partner counts and two-site distance) and adds one geometric quantity, the two scFix SC-BB-BB-SC
dihedrals of every peptide.

A run's arrays count only if the run reproduces, exactly, the signed frame-identity digest, frame-result digest and
cross-layer frame digest (the last covers per-frame P and largest-component fraction), the window and block aggregates
of the site layer, the cross layer and the largest component, and the terminal-frame QC.  md.xtc is opened read-only;
the frozen scanner checks its sha256 over the whole file.  Writes only under --out.  No statistic beyond the signed
values is computed here.

usage: org_arrays_extract.py --package PKG --plan PLAN_G4.json --out OUTDIR [--runs RID,RID] [--workers N] [--smoke K]
--smoke K stops after frame 0 and the first K grid frames and skips the regression (code-path test only).
"""
import argparse
import concurrent.futures
import datetime
import hashlib
import json
import multiprocessing
import os
import socket
import sys
import time
from pathlib import Path

SCHEMA = 'p2-org-arrays-v1'
ARRAYS = {
    'frame_index': 'XTC frame index (20 ps per frame); row 0 is frame 0 (0 ps), rows 1..350 the signed 1 ns grid',
    'time_ps': 'frame time in ps',
    'box_nm': 'orthorhombic box lengths, nm',
    'P': 'any component with winding rank > 0 (frozen first-paper association graph, 0.60 nm, primary rule)',
    'lcc': 'largest component size / N (same graph)',
    'comp_label': 'component index of each peptide per frame; components ordered by size (desc), then smallest member',
    'comp_ptr': 'offsets into comp_size / comp_rank / comp_finite, one block per frame (length frames + 1)',
    'comp_size': 'component sizes, singletons included', 'comp_rank': 'winding rank 0..3 of each component',
    'comp_finite': 'winding rank == 0',
    'eg_ptr': 'offsets into eg_u / eg_v per frame', 'eg_u': 'association edge, smaller peptide index',
    'eg_v': 'association edge, larger peptide index',
    'sk_ptr': 'offsets into sk_key per frame',
    'sk_key': 'aromatic residue contact keys low*(2N)+high, residue id = 2*peptide + site (site 0 = first aromatic residue)',
    'd_nm': 'two-site distance of each peptide (frozen site_center_distances), float32',
    'n_site0': 'partner peptides of site 0', 'n_site1': 'partner peptides of site 1',
    'n_shared': 'partner peptides contacting both sites',
    'phi_deg': 'the two scFix SC-BB-BB-SC dihedrals of each peptide in ITP order, IUPAC (cis = 0), minimum-image bonds, float32',
}


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def canon(v):
    return json.dumps(v, sort_keys=True, separators=(',', ':'), allow_nan=False)


def file_sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def frozen(package):
    sys.path.insert(0, str(package))
    import graph_R_read as GR                    # load_math: package pins, original program SHA, function and constant SHAs
    k = GR.load_math(xdr=True)
    need(k.MODEL == 'M3' and k.N == 600, 'frozen_model_or_N_ne')
    G = k.load_frozen_graph_code(k.CODE)
    return k, G


def scfix_quads(itp_text):
    """The SC-BB-BB-SC dihedrals of the scFix block, in ITP order, as 0-based local atom indices."""
    section, quads = None, []
    for line in itp_text.split('\n'):
        body, _, comment = line.partition(';')
        body = body.strip()
        if body.startswith('[') and body.endswith(']'):
            section = body[1:-1].strip().lower()
            continue
        if section == 'dihedrals' and body and 'SC-BB-BB-SC' in comment:
            t = body.split()
            need(len(t) >= 5 and t[4] == '1', 'scfix_line_not_funct_1:' + line)
            quads.append(tuple(int(x) - 1 for x in t[:4]))
    need(len(quads) == 2, 'scfix_dihedral_count_ne_2:%d' % len(quads))
    return quads


def dihedrals_deg(np, per, box, quads):
    out = np.empty((per.shape[0], len(quads)), dtype=np.float64)
    for q, (i, j, k, l) in enumerate(quads):
        def mic(v):
            return v - box * np.round(v / box)
        b1, b2, b3 = mic(per[:, j] - per[:, i]), mic(per[:, k] - per[:, j]), mic(per[:, l] - per[:, k])
        n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
        x = np.einsum('ij,ij->i', n1, n2)
        y = np.einsum('ij,ij->i', np.cross(n1, n2), b2) / np.linalg.norm(b2, axis=1)
        out[:, q] = np.degrees(np.arctan2(y, x))
    return out


def site_keys(np, k, xyz, box, n, site_counts, cutoff=0.600):
    """The contact keys of the frozen site_partner_sets, kept instead of folded into partner sets (same lines)."""
    mol, slot, _ = k.site_layout(n, site_counts)
    wrapped = np.mod(xyz, box)
    keys = np.empty(0, dtype=np.int64)
    bead_pairs = k.cKDTree(wrapped, boxsize=box).query_pairs(r=float(cutoff), output_type='ndarray')
    if len(bead_pairs):
        left, right = bead_pairs.T
        cross = mol[left] != mol[right]
        left, right = left[cross], right[cross]
        delta = wrapped[right] - wrapped[left]
        delta -= box * np.round(delta / box)
        inside = np.linalg.norm(delta, axis=1) <= cutoff
        rl = 2 * mol[left[inside]] + slot[left[inside]]
        rr = 2 * mol[right[inside]] + slot[right[inside]]
        keys = np.unique(np.minimum(rl, rr) * (2 * n) + np.maximum(rl, rr))
    return keys


def bind(np, k, G, r):
    run = Path(r['dir'])
    itp, iid = k.read_bound(run / 'PEP_0.itp', r['itp']['sha256'])
    _, tid = k.read_bound(run / 'md.tpr', r['tpr']['sha256'])
    gro, gid = k.read_bound(run / 'md.gro', r['gro']['sha256'])
    for name, got in (('itp', iid), ('tpr', tid), ('gro', gid)):
        need(got['path'] == r[name]['path'] and got['size'] == r[name]['size'], name + '_identity_ne_signed:' + r['run'])
    text = itp.decode('utf-8')
    template = k.parse_itp_atoms(text)
    bpp = len(template)
    local, counts, residues = k.aromatic_selection(r['sequence'], template)
    natoms, gro_xyz = k.parse_gro_prefix(gro, bpp * k.N, lambda i: (template[i % bpp]['residue_name'], template[i % bpp]['bead_name']))
    n_pep = k.gro_peptide_atoms(gro)
    need(n_pep == bpp * k.N, 'gro_peptide_atoms_ne_N:' + r['run'])
    xtc = Path(r['xtc']['path'])
    st = xtc.lstat()
    need(xtc.is_file() and not xtc.is_symlink() and st.st_size == r['xtc']['size'], 'xtc_stat_ne_signed:' + r['run'])
    k.check_xtc_header(xtc, st, natoms)
    select = np.array([bpp * m + i for m in range(k.N) for i in local], dtype=int)
    info = {'n_molecules': k.N, 'n_molecules_actual_gro': n_pep // bpp, 'beads_per_peptide': bpp, 'n_solute': bpp * k.N,
            'natoms': natoms, 'site_counts': counts, 'aromatic_residues': residues,
            'gro_composition_by_residue_name': k.gro_composition(gro)}
    for key, value in r['expected_info'].items():
        need(canon(info[key]) == canon(value), 'info_ne_signed:%s:%s' % (r['run'], key))
    ident = {'itp': iid, 'tpr': tid, 'gro': gid, 'xtc': dict(r['xtc'])}
    b = dict(run=r['run'], sequence=r['sequence'], dir=str(run), itp={'sha256': r['itp']['sha256']})
    graph, gident = k.bind_graph(b, G, info, ident)
    quads = scfix_quads(text)
    labels = ['%s%d%s-%s%d%s' % (template[i]['residue_name'], template[i]['residue_index'], template[i]['bead_name'],
                                 template[l]['residue_name'], template[l]['residue_index'], template[l]['bead_name'])
              for i, _, _, l in quads]
    return ident, info, select, gro_xyz, graph, gident, quads, labels


def extract(job):
    package, r, out_dir, smoke = job
    need(os.nice(0) >= 19, 'child_not_nice19')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        need(os.environ.get(key) == '1', 'one_thread:' + key)
    import numpy as np
    t_start = time.monotonic()
    k, G = frozen(package)
    ident, info, select, gro_xyz, graph, gident, quads, phi_labels = bind(np, k, G, r)
    N, bpp, natoms, n_solute = k.N, info['beads_per_peptide'], info['natoms'], info['n_solute']
    sc = tuple(info['site_counts'])
    reg = graph['registry']
    xtc = Path(ident['xtc']['path'])
    before = xtc.stat()
    wanted = set(k.WANTED) | {0}
    ns, frames = k.scanner_namespace(k.SCAN_SOURCE, wanted)
    with xtc.open('rb', buffering=8 << 20) as handle:
        need(k.stable(os.fstat(handle.fileno())) == k.stable(before), 'xtc_open_identity_ne')
        scan = ns['_scan_stream'](handle, before.st_size, expected_size=ident['xtc']['size'], expected_sha256=ident['xtc']['sha256'],
                                  expected_frames=k.XTC_FRAMES, expected_step_delta=k.STEP_DELTA, expected_time_delta_ps=k.TIME_DELTA_PS)
        need(k.stable(os.fstat(handle.fileno())) == k.stable(before), 'xtc_changed_in_hash')
    need(scan['natoms'] == natoms and scan['file_sha256'] == ident['xtc']['sha256'] and scan['first_step'] == 0
         and scan['first_time_ps'] == 0.0 and scan['last_step'] == k.LAST_STEP and scan['last_time_ps'] == k.LAST_PS
         and [f['frame_index'] for f in frames] == sorted(wanted) and frames[-1]['frame_index'] == k.QC_FRAME, 'scan_or_selection_ne')
    t_scan = time.monotonic() - t_start

    rows, xrows, xgroups, gframes, kernel_rows, cross_rows = [], [], [], [], [], []
    row_hash, header_hash, x_hash = hashlib.sha256(), hashlib.sha256(), hashlib.sha256()
    qc = None
    T = len(frames) - 1
    A = {'frame_index': np.empty(T, np.int32), 'time_ps': np.empty(T, np.float64), 'box_nm': np.empty((T, 3), np.float64),
         'P': np.empty(T, np.int8), 'lcc': np.empty(T, np.float64), 'comp_label': np.empty((T, N), np.int16),
         'd_nm': np.empty((T, N), np.float32), 'n_site0': np.empty((T, N), np.uint8), 'n_site1': np.empty((T, N), np.uint8),
         'n_shared': np.empty((T, N), np.uint8), 'phi_deg': np.empty((T, N, 2), np.float32)}
    # ragged per-frame blocks kept as small numpy arrays (the container may have only 2 GiB for every worker together)
    comp_parts, comp_ptr, eg_parts, eg_ptr, sk_parts, sk_ptr = [], [0], [], [0], [], [0]
    t_graph = 0.0
    need(not xtc.is_symlink() and k.stable(xtc.stat()) == k.stable(before), 'xtc_changed_before_decode')
    slot = 0
    with k.XTCFile(str(xtc), 'r') as xdr:
        for frame in frames:
            if smoke and len(kernel_rows) >= smoke + 1 and frame['frame_index'] != k.QC_FRAME:
                continue
            xdr._bytes_seek(frame['byte_offset'])
            data = xdr.read()
            need(data.step == frame['step'] and data.time == frame['time_ps'] and data.x.shape == (natoms, 3)
                 and np.isfinite(data.x).all(), 'decoded_frame_identity_ne')
            box = np.asarray(data.box, dtype=float)
            need(np.array_equal(box, np.array(frame['box']).reshape(3, 3)), 'decoded_box_ne_header')
            lengths = np.diag(box)
            need(np.max(np.abs(box - np.diag(lengths))) < 1e-12 and (lengths > 1.2).all(), 'box_not_orthorhombic')
            grid = frame['frame_index'] != 0
            if grid:
                header_hash.update(k.canonical(frame) + b'\n')
            coords = np.asarray(data.x[select], dtype=float)
            result = k.compute_sites_frame(coords, lengths, N, sc, 0.600)
            if frame['frame_index'] == k.QC_FRAME:
                delta = np.asarray(data.x[:n_solute], dtype=float) - gro_xyz
                delta -= lengths * np.round(delta / lengths)
                me = float(np.linalg.norm(delta, axis=1).max())
                qc = {'frame_index': k.QC_FRAME, 'time_ps': float(data.time), 'gro_max_peptide_MIC_difference_nm': me,
                      'agreement_within_0_002nm': me <= 0.002, 'gating': False, 'metrics': result}
                continue
            if grid:
                row = {'frame_index': frame['frame_index'], 'logical_time_ps': frame['time_ps'],
                       'concentration_mM': k.concentration_mM(N, lengths),
                       'decoded_site_xyz_f32le_sha256': hashlib.sha256(np.ascontiguousarray(data.x[select], dtype='<f4').tobytes()).hexdigest(),
                       **result}
                rows.append(row)
                row_hash.update(k.canonical(row) + b'\n')
            # graph: the M3 branch of the frozen graph_frame_edges, same calls and order, keeping the component list
            xyz_full = np.asarray(data.x, dtype=float)
            t_ = time.monotonic()
            gf = G['reader'].reconstruct_m3(xyz_full, box, reg, graph['topology'], G)
            a = G['null'].evaluate_graph_frame(gf, reg['beads'], graph['rule'], .6, prepared=G['null'].prepare_graph_frame(gf, .6))
            t_graph += time.monotonic() - t_
            edges = [(int(e['u'][1:]) - 1, int(e['v'][1:]) - 1) for e in a['edges']]
            P, lcc = int(a['p_assoc']), a['largest_n'] / reg['n_molecules']
            E = set((min(u, v), max(u, v)) for u, v in edges)
            need(len(E) == len(edges) and all(0 <= u < v < N for u, v in E), 'E_G_pairs_not_unique_or_out_of_range')
            comps = sorted((([int(m[1:]) - 1 for m in c['members']], int(c['winding_rank']), bool(c['finite']))
                            for c in a['components']), key=lambda c: (-len(c[0]), min(c[0])))
            label = np.full(N, -1, dtype=np.int64)
            for idx, (members, rank, finite) in enumerate(comps):
                need(finite == (rank == 0) and (label[members] == -1).all(), 'component_rank_or_overlap')
                label[members] = idx
            need((label >= 0).all() and len(comps[0][0]) == a['largest_n'] and P == int(any(c[1] > 0 for c in comps)),
                 'components_ne_frozen_summary')
            comp_parts.append(np.array([(len(c[0]), c[1], int(c[2])) for c in comps], dtype=np.int16))
            comp_ptr.append(comp_ptr[-1] + len(comps))
            eg_parts.append(np.array(sorted(E), dtype=np.int16).reshape(-1, 2))
            eg_ptr.append(eg_ptr[-1] + len(E))
            # site layer: frozen partner sets, plus the contact keys they were folded from
            R, E_A, part = k.site_partner_sets(coords, lengths, N, sc)
            keys = site_keys(np, k, coords, lengths, N, sc)
            need(len(keys) == R == result['residue_pair_count'], 'site_keys_ne_frozen_residue_pairs')
            rebuilt = [(set(), set()) for _ in range(N)]
            for key in keys.tolist():
                ru, rv = divmod(key, 2 * N)
                mu, su = divmod(ru, 2)
                mv, sv = divmod(rv, 2)
                rebuilt[mu][su].add(mv)
                rebuilt[mv][sv].add(mu)
            need(rebuilt == part, 'site_keys_do_not_rebuild_frozen_partner_sets')
            sk_parts.append(keys.astype(np.int32))
            sk_ptr.append(sk_ptr[-1] + len(keys))
            xrow, groups = k.crosslayer_frame(coords, lengths, sc, result, E)
            if grid:
                g = {'slot': slot, 'logical_time_ps': frame['time_ps'], 'P': P, 'lcc': lcc}
                slot += 1
                xrows.append(xrow); xgroups.append(groups); gframes.append(g)
                x_hash.update(k.canonical(xrow) + b'\n' + k.canonical(g) + b'\n')
            dist = k.site_center_distances(coords, lengths, N, sc)
            need(float(np.mean(dist)) == result['distance_mean_nm'], 'd_ne_frozen_kernel')
            i = len(kernel_rows)
            A['frame_index'][i] = frame['frame_index']; A['time_ps'][i] = frame['time_ps']; A['box_nm'][i] = lengths
            A['P'][i] = P; A['lcc'][i] = lcc; A['comp_label'][i] = label; A['d_nm'][i] = dist
            A['n_site0'][i] = [len(s0) for s0, _ in part]; A['n_site1'][i] = [len(s1) for _, s1 in part]
            A['n_shared'][i] = [len(s0 & s1) for s0, s1 in part]
            A['phi_deg'][i] = dihedrals_deg(np, xyz_full[:n_solute].reshape(N, bpp, 3), lengths, quads)
            kernel_rows.append(result); cross_rows.append(xrow)
    need(not xtc.is_symlink() and k.stable(xtc.stat()) == k.stable(before), 'xtc_changed_during_decode')
    if smoke:
        T = len(kernel_rows)
        for key in list(A):
            A[key] = A[key][:T]
        rows = xrows = xgroups = gframes = None
    need(smoke or qc is not None and len(kernel_rows) == T == 351 and len(rows) == 350
         and [q['logical_time_ps'] for q in rows] == list(range(500, 350000, 1000)) and len(xrows) == len(gframes) == 350, 'output_grid_ne')

    layers, xl, lc = {}, {}, {}
    for w, (a0, z0) in ({} if smoke else k.WINDOW_SLICES).items():
        layers[w] = k.window_layer(rows, a0, z0)
        xr, gp, gfr = xrows[a0:z0], xgroups[a0:z0], gframes[a0:z0]
        span = [{'block_index': b, 'start_ns': rows[a0 + b * 50]['logical_time_ps'] / 1000,
                 'end_ns': rows[a0 + b * 50 + 49]['logical_time_ps'] / 1000} for b in range(6)]
        head = {'start_ns': rows[a0]['logical_time_ps'] / 1000, 'end_ns': rows[z0 - 1]['logical_time_ps'] / 1000}
        xl[w] = {**head, 'run_mean': k.xsummarize(xr, gp),
                 'blocks': [{**span[b], **k.xsummarize(xr[b * 50:(b + 1) * 50], gp[b * 50:(b + 1) * 50])} for b in range(6)]}
        lc[w] = {**head, 'run_mean': k.lsummarize(gfr), 'blocks': [{**span[b], **k.lsummarize(gfr[b * 50:(b + 1) * 50])} for b in range(6)]}
    exp = r['expected']
    regression = {} if smoke else {'frame_identity_digest': header_hash.hexdigest() == exp['frame_identity_digest'],
                  'frame_result_digest': row_hash.hexdigest() == exp['frame_result_digest'],
                  'crosslayer_frame_digest': x_hash.hexdigest() == exp['crosslayer_frame_digest'],
                  'layers': canon(layers) == canon(exp['layers']),
                  'crosslayer': canon(xl) == canon(exp['crosslayer']),
                  'largest_component': canon(lc) == canon(exp['largest_component']),
                  'final_xtc_vs_GRO_qc': canon(qc) == canon(exp['final_xtc_vs_GRO_qc'])}
    if smoke:
        regression = {}
    status = 'REGRESSION_EXACT' if all(regression.values()) else 'REGRESSION_FAILED'
    if smoke:
        regression, status = {}, 'SMOKE_ONLY_NOT_REGRESSED'

    out = Path(out_dir)
    comp = np.concatenate(comp_parts)
    eg = np.concatenate(eg_parts)
    A.update(comp_ptr=np.asarray(comp_ptr, np.int32), comp_size=comp[:, 0].astype(np.int16), comp_rank=comp[:, 1].astype(np.int8),
             comp_finite=comp[:, 2].astype(np.bool_), eg_ptr=np.asarray(eg_ptr, np.int32), eg_u=eg[:, 0].copy(), eg_v=eg[:, 1].copy(),
             sk_ptr=np.asarray(sk_ptr, np.int32), sk_key=np.concatenate(sk_parts).astype(np.int32))
    need(A['comp_ptr'][-1] == len(comp) and A['eg_ptr'][-1] == len(eg) and A['sk_ptr'][-1] == len(A['sk_key']), 'ragged_offsets_ne')
    need(set(A) == set(ARRAYS), 'array_set_ne_description')
    npz = out / (r['run'] + '.npz')
    with npz.open('xb') as fh:
        np.savez_compressed(fh, **A)
    meta = {'schema': SCHEMA, 'run': r['run'], 'sequence': r['sequence'], 'arm': r['arm'], 'common_id': r['common_id'],
            'node': r['node'], 'host': socket.gethostname(), 'status': status, 'regression': regression,
            'source_identity': ident, 'info': info, 'first_paper_graph': gident, 'xtc_scan': {key: scan[key] for key in
            ('file_sha256', 'frames', 'natoms', 'header_grid_digest', 'first_step', 'first_time_ps', 'last_step', 'last_time_ps')},
            'digests': {'frame_identity': header_hash.hexdigest(), 'frame_result': row_hash.hexdigest(), 'crosslayer_frame': x_hash.hexdigest()},
            'phi_quads_local_0based': [list(q) for q in quads], 'phi_labels': phi_labels,
            'site_order': [res['residue_name'] + str(res['residue_index']) for res in info['aromatic_residues']],
            'arrays': ARRAYS, 'npz': {'file': npz.name, 'sha256': file_sha(npz), 'size': npz.stat().st_size},
            'kernel_rows': kernel_rows, 'crosslayer_rows': cross_rows, 'qc': qc,
            'timing_s': {'scan': t_scan, 'graph': t_graph, 'total': time.monotonic() - t_start},
            'science_quantities_beyond_signed_values': False}
    with (out / (r['run'] + '.json')).open('x') as fh:
        json.dump(meta, fh, sort_keys=True, allow_nan=False)
        fh.write('\n')
    return {'run': r['run'], 'status': status, 'regression': regression, 'npz_sha256': meta['npz']['sha256'],
            'seconds': round(meta['timing_s']['total'], 1)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--package', required=True, type=Path)
    p.add_argument('--plan', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--runs', default='')
    p.add_argument('--workers', type=int, default=0)
    p.add_argument('--smoke', type=int, default=0)
    a = p.parse_args()
    need(os.nice(0) >= 19, 'run me with nice -n 19')
    plan = json.loads(a.plan.read_bytes())
    host = socket.gethostname()
    runs = [r for r in plan['runs'] if r['host'] == host]
    if a.runs:
        wanted = a.runs.split(',')
        runs = [r for r in runs if r['run'] in wanted]
        need(len(runs) == len(wanted), 'unknown_run_for_this_host')
    need(runs, 'no_run_of_this_plan_lives_on_' + host)
    a.out.mkdir(parents=True, exist_ok=False)
    start = {'event': 'START', 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'host': host,
             'boot_id': Path('/proc/sys/kernel/random/boot_id').read_text().strip(), 'program_sha256': file_sha(__file__),
             'plan_sha256': file_sha(a.plan), 'package_manifest_sha256': file_sha(a.package / 'GRAPH_PACKAGE.json'),
             'python': sys.version.split()[0], 'runs': [r['run'] for r in runs], 'niceness': os.nice(0)}
    print(json.dumps(start), flush=True)
    done = []
    workers = a.workers or len(runs)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn')) as pool:
        futures = {pool.submit(extract, (str(a.package.resolve()), r, str(a.out), a.smoke)): r['run'] for r in runs}
        for f in concurrent.futures.as_completed(futures):
            try:
                res = f.result()
            except Exception as exc:
                res = {'run': futures[f], 'status': 'ERROR', 'error': type(exc).__name__ + ':' + str(exc)}
            done.append(res)
            print(json.dumps({'event': 'RUN_DONE', **res}), flush=True)
    final = {**start, 'event': 'FINAL', 'utc_end': datetime.datetime.now(datetime.timezone.utc).isoformat(),
             'results': sorted(done, key=lambda x: x['run']),
             'smoke': a.smoke, 'all_exact': all(x['status'] == 'REGRESSION_EXACT' for x in done) and len(done) == len(runs)}
    with (a.out / 'FINAL.json').open('x') as fh:
        json.dump(final, fh, sort_keys=True, indent=1)
        fh.write('\n')
    print(json.dumps({'event': 'FINAL', 'all_exact': final['all_exact']}), flush=True)
    return 0 if final['all_exact'] else 1


if __name__ == '__main__':
    sys.exit(main())
