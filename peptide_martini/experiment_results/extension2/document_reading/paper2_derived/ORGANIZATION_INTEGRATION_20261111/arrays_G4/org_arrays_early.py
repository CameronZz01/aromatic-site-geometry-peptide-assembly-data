#!/usr/bin/env python3
"""Early fine grid for the G4 operation arms: 0-50 ns, one frame every 100 ps (501 frames per run).

Same per-frame quantities, array names and dtypes as org_arrays_extract.py (v2), from the same unchanged original
functions and first-paper graph code.  No signed read exists on this grid, so the acceptance test is different: every
frame that the fine grid shares with the already regressed 1 ns arrays (0 ps and 0.5, 1.5 ... 49.5 ns, 51 frames per
run) must be identical in every stored array.  A run counts only with status OVERLAP_EXACT.

Raw arrays only: no window statistic is computed here.  md.xtc is opened read-only and its sha256 is checked over the
whole file by the frozen scanner.  Writes only under --out.

usage: org_arrays_early.py --base org_arrays_extract_v2.py --package PKG --plan PLAN_G4.json --ref OUT_V2 --out OUTDIR
                           [--runs RID,RID] [--workers N] [--smoke K]
"""
import argparse
import concurrent.futures
import datetime
import hashlib
import importlib.util
import json
import multiprocessing
import os
import socket
import sys
import time
from pathlib import Path

SCHEMA = 'p2-org-arrays-early-v1'
BASE_SHA256 = '210afb70242c4e7485147d6c40107434d73bb035feca8abb5b0b19a84ae02bcd'    # org_arrays_extract.py v2
STRIDE, LAST = 5, 2500                           # XTC frames are 20 ps apart: every 100 ps up to 50 ns
FIXED = ('frame_index', 'time_ps', 'box_nm', 'P', 'lcc', 'comp_label', 'd_nm', 'n_site0', 'n_site1', 'n_shared', 'phi_deg')
RAGGED = (('comp_ptr', ('comp_size', 'comp_rank', 'comp_finite')), ('eg_ptr', ('eg_u', 'eg_v')), ('sk_ptr', ('sk_key',)))


def load_base(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != BASE_SHA256:
        raise RuntimeError('base_program_is_not_the_v2_extractor')
    spec = importlib.util.spec_from_file_location('org_arrays_extract_v2', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def extract(job):
    base_path, package, r, out_dir, ref_dir, smoke = job
    B = load_base(base_path)
    need = B.need
    need(os.nice(0) >= 19, 'child_not_nice19')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        need(os.environ.get(key) == '1', 'one_thread:' + key)
    import numpy as np
    t_start = time.monotonic()
    k, G = B.frozen(package)
    ident, info, select, gro_xyz, graph, gident, quads, phi_labels = B.bind(np, k, G, r)
    N, bpp, natoms, n_solute = k.N, info['beads_per_peptide'], info['natoms'], info['n_solute']
    sc = tuple(info['site_counts'])
    reg = graph['registry']
    xtc = Path(ident['xtc']['path'])
    before = xtc.stat()
    wanted = set(range(0, LAST + 1, STRIDE))
    ns, frames = k.scanner_namespace(k.SCAN_SOURCE, wanted)
    with xtc.open('rb', buffering=8 << 20) as handle:
        need(k.stable(os.fstat(handle.fileno())) == k.stable(before), 'xtc_open_identity_ne')
        scan = ns['_scan_stream'](handle, before.st_size, expected_size=ident['xtc']['size'], expected_sha256=ident['xtc']['sha256'],
                                  expected_frames=k.XTC_FRAMES, expected_step_delta=k.STEP_DELTA, expected_time_delta_ps=k.TIME_DELTA_PS)
        need(k.stable(os.fstat(handle.fileno())) == k.stable(before), 'xtc_changed_in_hash')
    need(scan['natoms'] == natoms and scan['file_sha256'] == ident['xtc']['sha256'] and scan['first_step'] == 0
         and scan['first_time_ps'] == 0.0 and scan['last_step'] == k.LAST_STEP and scan['last_time_ps'] == k.LAST_PS
         and [f['frame_index'] for f in frames] == sorted(wanted), 'scan_or_selection_ne')
    if smoke:
        frames = frames[:smoke]
    T = len(frames)
    A = {'frame_index': np.empty(T, np.int32), 'time_ps': np.empty(T, np.float64), 'box_nm': np.empty((T, 3), np.float64),
         'P': np.empty(T, np.int8), 'lcc': np.empty(T, np.float64), 'comp_label': np.empty((T, N), np.int16),
         'd_nm': np.empty((T, N), np.float32), 'n_site0': np.empty((T, N), np.uint8), 'n_site1': np.empty((T, N), np.uint8),
         'n_shared': np.empty((T, N), np.uint8), 'phi_deg': np.empty((T, N, 2), np.float32)}
    comp_parts, comp_ptr, eg_parts, eg_ptr, sk_parts, sk_ptr = [], [0], [], [0], [], [0]
    kernel_rows, cross_rows = [], []
    t_graph = 0.0
    need(not xtc.is_symlink() and k.stable(xtc.stat()) == k.stable(before), 'xtc_changed_before_decode')
    with k.XTCFile(str(xtc), 'r') as xdr:
        for i, frame in enumerate(frames):
            xdr._bytes_seek(frame['byte_offset'])
            data = xdr.read()
            need(data.step == frame['step'] and data.time == frame['time_ps'] and data.x.shape == (natoms, 3)
                 and np.isfinite(data.x).all(), 'decoded_frame_identity_ne')
            box = np.asarray(data.box, dtype=float)
            need(np.array_equal(box, np.array(frame['box']).reshape(3, 3)), 'decoded_box_ne_header')
            lengths = np.diag(box)
            need(np.max(np.abs(box - np.diag(lengths))) < 1e-12 and (lengths > 1.2).all(), 'box_not_orthorhombic')
            coords = np.asarray(data.x[select], dtype=float)
            result = k.compute_sites_frame(coords, lengths, N, sc, 0.600)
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
            R, E_A, part = k.site_partner_sets(coords, lengths, N, sc)
            keys = B.site_keys(np, k, coords, lengths, N, sc)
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
            xrow, _ = k.crosslayer_frame(coords, lengths, sc, result, E)
            dist = k.site_center_distances(coords, lengths, N, sc)
            need(float(np.mean(dist)) == result['distance_mean_nm'], 'd_ne_frozen_kernel')
            A['frame_index'][i] = frame['frame_index']; A['time_ps'][i] = frame['time_ps']; A['box_nm'][i] = lengths
            A['P'][i] = P; A['lcc'][i] = lcc; A['comp_label'][i] = label; A['d_nm'][i] = dist
            A['n_site0'][i] = [len(s0) for s0, _ in part]; A['n_site1'][i] = [len(s1) for _, s1 in part]
            A['n_shared'][i] = [len(s0 & s1) for s0, s1 in part]
            A['phi_deg'][i] = B.dihedrals_deg(np, xyz_full[:n_solute].reshape(N, bpp, 3), lengths, quads)
            kernel_rows.append(result); cross_rows.append(xrow)
    need(not xtc.is_symlink() and k.stable(xtc.stat()) == k.stable(before), 'xtc_changed_during_decode')
    comp = np.concatenate(comp_parts)
    eg = np.concatenate(eg_parts)
    A.update(comp_ptr=np.asarray(comp_ptr, np.int32), comp_size=comp[:, 0].astype(np.int16), comp_rank=comp[:, 1].astype(np.int8),
             comp_finite=comp[:, 2].astype(np.bool_), eg_ptr=np.asarray(eg_ptr, np.int32), eg_u=eg[:, 0].copy(), eg_v=eg[:, 1].copy(),
             sk_ptr=np.asarray(sk_ptr, np.int32), sk_key=np.concatenate(sk_parts).astype(np.int32))
    need(set(A) == set(B.ARRAYS) and A['comp_ptr'][-1] == len(comp) and A['eg_ptr'][-1] == len(eg)
         and A['sk_ptr'][-1] == len(A['sk_key']), 'array_set_or_offsets_ne')

    # overlap with the regressed 1 ns arrays: every shared frame identical in every array
    ref_path = Path(ref_dir) / (r['run'] + '.npz')
    ref_meta = json.loads((Path(ref_dir) / (r['run'] + '.json')).read_bytes())
    need(ref_meta['status'] == 'REGRESSION_EXACT' and B.file_sha(ref_path) == ref_meta['npz']['sha256']
         and ref_meta['source_identity']['xtc']['sha256'] == ident['xtc']['sha256'], 'reference_arrays_not_the_regressed_ones')
    ref = np.load(ref_path)
    where = {int(fi): j for j, fi in enumerate(ref['frame_index'])}
    last = int(A['frame_index'][-1])
    expected = sum(1 for fi in where if fi <= last)
    checked, different = 0, []
    for i in range(T):
        fi = int(A['frame_index'][i])
        if fi not in where:
            continue
        j = where[fi]
        checked += 1
        same = all(np.array_equal(A[name][i], ref[name][j]) for name in FIXED)
        for ptr, names in RAGGED:
            a0, a1, b0, b1 = A[ptr][i], A[ptr][i + 1], ref[ptr][j], ref[ptr][j + 1]
            same = same and all(np.array_equal(A[name][a0:a1], ref[name][b0:b1]) for name in names)
        if not same:
            different.append(fi)
    exact = checked == expected and not different and (smoke or expected == 51)
    status = ('SMOKE_' if smoke else '') + ('OVERLAP_EXACT' if exact else 'OVERLAP_FAILED')

    out = Path(out_dir)
    npz = out / (r['run'] + '.early.npz')
    with npz.open('xb') as fh:
        np.savez_compressed(fh, **A)
    meta = {'schema': SCHEMA, 'run': r['run'], 'sequence': r['sequence'], 'arm': r['arm'], 'common_id': r['common_id'],
            'node': r['node'], 'host': socket.gethostname(), 'status': status,
            'grid': {'first_ps': float(A['time_ps'][0]), 'last_ps': float(A['time_ps'][-1]), 'stride_ps': STRIDE * k.TIME_DELTA_PS, 'frames': T},
            'overlap': {'reference_npz_sha256': ref_meta['npz']['sha256'], 'frames_expected': expected, 'frames_checked': checked,
                        'frames_different': different, 'arrays_compared': list(FIXED) + [n for _, names in RAGGED for n in names]},
            'source_identity': ident, 'info': info, 'first_paper_graph': gident,
            'xtc_scan': {key: scan[key] for key in ('file_sha256', 'frames', 'natoms', 'header_grid_digest', 'first_step',
                                                    'first_time_ps', 'last_step', 'last_time_ps')},
            'phi_quads_local_0based': [list(q) for q in quads], 'phi_labels': phi_labels,
            'site_order': [res['residue_name'] + str(res['residue_index']) for res in info['aromatic_residues']],
            'arrays': B.ARRAYS, 'npz': {'file': npz.name, 'sha256': B.file_sha(npz), 'size': npz.stat().st_size},
            'kernel_rows': kernel_rows, 'crosslayer_rows': cross_rows,
            'timing_s': {'graph': t_graph, 'total': time.monotonic() - t_start}, 'window_statistics_computed': False}
    with (out / (r['run'] + '.early.json')).open('x') as fh:
        json.dump(meta, fh, sort_keys=True, allow_nan=False)
        fh.write('\n')
    return {'run': r['run'], 'status': status, 'overlap_checked': checked, 'overlap_expected': expected,
            'overlap_different': len(different), 'npz_sha256': meta['npz']['sha256'], 'seconds': round(meta['timing_s']['total'], 1)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--base', required=True, type=Path)
    p.add_argument('--package', required=True, type=Path)
    p.add_argument('--plan', required=True, type=Path)
    p.add_argument('--ref', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--runs', default='')
    p.add_argument('--workers', type=int, default=3)
    p.add_argument('--smoke', type=int, default=0)
    a = p.parse_args()
    B = load_base(a.base)
    B.need(os.nice(0) >= 19, 'run me with nice -n 19')
    plan = json.loads(a.plan.read_bytes())
    host = socket.gethostname()
    runs = [r for r in plan['runs'] if r['host'] == host]
    if a.runs:
        wanted = a.runs.split(',')
        runs = [r for r in runs if r['run'] in wanted]
        B.need(len(runs) == len(wanted), 'unknown_run_for_this_host')
    B.need(runs, 'no_run_of_this_plan_lives_on_' + host)
    a.out.mkdir(parents=True, exist_ok=False)
    start = {'event': 'START', 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'host': host,
             'boot_id': Path('/proc/sys/kernel/random/boot_id').read_text().strip(), 'program_sha256': B.file_sha(__file__),
             'base_sha256': BASE_SHA256, 'plan_sha256': B.file_sha(a.plan),
             'package_manifest_sha256': B.file_sha(a.package / 'GRAPH_PACKAGE.json'), 'python': sys.version.split()[0],
             'runs': [r['run'] for r in runs], 'niceness': os.nice(0), 'smoke': a.smoke,
             'grid': '0-50 ns every 100 ps' if not a.smoke else 'first %d frames of the 100 ps grid' % a.smoke}
    print(json.dumps(start), flush=True)
    done = []
    jobs = [(str(a.base.resolve()), str(a.package.resolve()), r, str(a.out), str(a.ref.resolve()), a.smoke) for r in runs]
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers, mp_context=multiprocessing.get_context('spawn')) as pool:
        futures = {pool.submit(extract, job): job[2]['run'] for job in jobs}
        for f in concurrent.futures.as_completed(futures):
            try:
                res = f.result()
            except Exception as exc:
                res = {'run': futures[f], 'status': 'ERROR', 'error': type(exc).__name__ + ':' + str(exc)}
            done.append(res)
            print(json.dumps({'event': 'RUN_DONE', **res}), flush=True)
    final = {**start, 'event': 'FINAL', 'utc_end': datetime.datetime.now(datetime.timezone.utc).isoformat(),
             'results': sorted(done, key=lambda x: x['run']),
             'all_exact': all(x['status'] == 'OVERLAP_EXACT' for x in done) and len(done) == len(runs)}
    with (a.out / 'FINAL.json').open('x') as fh:
        json.dump(final, fh, sort_keys=True, indent=1)
        fh.write('\n')
    print(json.dumps({'event': 'FINAL', 'all_exact': final['all_exact']}), flush=True)
    return 0 if final['all_exact'] else 1


if __name__ == '__main__':
    sys.exit(main())
