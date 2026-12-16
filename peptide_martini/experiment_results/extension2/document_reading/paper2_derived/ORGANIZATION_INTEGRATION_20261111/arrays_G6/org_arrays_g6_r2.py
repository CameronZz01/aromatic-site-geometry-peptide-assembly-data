#!/usr/bin/env python3
"""1b, G6 part: per-frame arrays of the WFD/WDF operation arms on bj1 (WFD A/H/H'/OFF, WDF A/OFF; 18 runs).

Same array names and meanings as the G4 extractor.  All physics and graph code is the accepted G6 math: read_single.py's
load_math()/bind_graph()/topology_selection() with its three pinned frozen sources, and the frozen graph_frame_edges.
Component membership and winding ranks are captured from the frozen evaluate_graph_frame call it already makes; no
graph function is changed.

--mode cache  1 ns grid (0.5 ... 349.5 ns, 350 frames) from the accepted per-frame caches of the signed read
              (SCIENCE/arrays/frame_%03d.npz and graph_%03d.json).  Every frame must reproduce the cached site-kernel
              row, P, largest-component fraction and cross-layer row exactly; every cache file must match its index,
              and the run's READ_COMPLETE / SMALL_RESULTS must match the copies collected for the signed acceptance.
--mode early  0-50 ns every 100 ps (501 frames) decoded from md.xtc.  The 50 frames shared with the cache arrays
              (0.5 ... 49.5 ns) must be identical in every array.

Raw arrays only; no window statistic.  Opens md.xtc and the caches read-only; writes only under --out.
usage: org_arrays_g6.py --mode cache|early --base org_arrays_extract_v2.py --plan PLAN_G6.json
                        --out OUT [--ref CACHE_OUT] [--runs RID,..] [--workers N] [--smoke K]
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

SCHEMA = 'p2-org-arrays-g6-v1'
BASE_SHA256 = '210afb70242c4e7485147d6c40107434d73bb035feca8abb5b0b19a84ae02bcd'
N, BPP, SITE_COUNTS = 600, 12, (5, 3)
FIXED = ('frame_index', 'time_ps', 'box_nm', 'P', 'lcc', 'comp_label', 'd_nm', 'n_site0', 'n_site1', 'n_shared', 'phi_deg')
RAGGED = (('comp_ptr', ('comp_size', 'comp_rank', 'comp_finite')), ('eg_ptr', ('eg_u', 'eg_v')), ('sk_ptr', ('sk_key',)))


def module(path, name, expect=None):
    raw = Path(path).read_bytes()
    if expect and hashlib.sha256(raw).hexdigest() != expect:
        raise RuntimeError('module_sha_ne:' + str(path))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def canon(v):
    return json.dumps(v, sort_keys=True, separators=(',', ':'), allow_nan=False)


def extract(job):
    mode, base_path, r, out_dir, ref_dir, smoke = job
    B = module(base_path, 'org_arrays_extract_v2', BASE_SHA256)
    need = B.need
    need(os.nice(0) >= 19, 'child_not_nice19')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        need(os.environ.get(key) == '1', 'one_thread:' + key)
    sys.path.insert(0, r['reader_dir'])            # the reader as it ran for the signed read: identity digests carry its paths
    RS = module(Path(r['reader_dir']) / r['reader_file'], 'g6_signed_reader', r['reader_sha256'])
    import numpy as np
    t_start = time.monotonic()
    run = Path(r['dir'])
    sci = run / 'SCIENCE'
    complete = json.loads((sci / 'READ_COMPLETE.json').read_bytes())
    need(B.file_sha(sci / 'READ_COMPLETE.json') == r['read_complete_sha256'], 'READ_COMPLETE_ne_collected:' + r['run'])
    for rel, digest in complete['output_sha256'].items():
        need(B.file_sha(sci / rel) == digest == r['small_results_sha256'][rel], 'small_result_ne:' + rel)
    files = complete['source_identity']['files']
    k = RS.load_math()
    text = (run / 'PEP_0.itp').read_text()
    need(B.file_sha(run / 'PEP_0.itp') == files['PEP_0.itp']['sha256'], 'itp_ne_signed')
    template, select, residues = RS.topology_selection(k, r['sequence'], text)
    G, graph, graph_identity = RS.bind_graph(k, r['sequence'], run / 'PEP_0.itp')
    quads = B.scfix_quads(text)
    labels = ['%s%d%s-%s%d%s' % (template[i]['residue_name'], template[i]['residue_index'], template[i]['bead_name'],
                                 template[l]['residue_name'], template[l]['residue_index'], template[l]['bead_name']) for i, _, _, l in quads]
    captured = {}
    original = G['null'].evaluate_graph_frame

    def capture(*a, **kw):
        value = original(*a, **kw)
        captured['a'] = value
        return value
    G['null'].evaluate_graph_frame = capture

    # ---- the frame source -------------------------------------------------------------------
    if mode == 'cache':
        index = json.loads((sci / 'FRAME_INDEX.json').read_bytes())
        gindex = json.loads((sci / 'GRAPH_INDEX.json').read_bytes())
        need(len(index['frames']) == 351 and gindex['graph_identity'] == graph_identity, 'cache_index_or_graph_identity')
        frames = list(range(350))[:smoke] if smoke else list(range(350))

        def source(j):
            rec = index['frames'][j]
            need(B.file_sha(sci / rec['path']) == rec['sha256'], 'frame_cache_sha:%d' % j)
            with np.load(sci / rec['path'], allow_pickle=False) as z:
                q = {key: z[key] for key in z.files}
            gpath = sci / 'arrays' / ('graph_%03d.json' % j)
            need(B.file_sha(gpath) == gindex['frames'][str(j)], 'graph_cache_sha:%d' % j)
            return 25 + 50 * j, float(rec['time_ps']), q['xyz'], q['box'], json.loads(str(q['row'])), json.loads(gpath.read_text())
    else:
        xtc = run / 'md.xtc'
        st = xtc.stat()
        need(not xtc.is_symlink() and st.st_size == files['md.xtc']['size'], 'xtc_size_ne_signed')
        wanted = set(range(0, 2501, 5))
        ns, headers = k.scanner_namespace(k.SCAN_SOURCE, wanted)
        with xtc.open('rb', buffering=8 << 20) as fh:
            scan = ns['_scan_stream'](fh, st.st_size, expected_size=st.st_size, expected_sha256=files['md.xtc']['sha256'],
                                      expected_frames=17501, expected_step_delta=1000, expected_time_delta_ps=20.)
        need(scan['last_time_ps'] == 350000. and [h['frame_index'] for h in headers] == sorted(wanted), 'xtc_grid')
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        xdr = XTCFile(str(xtc), 'r')
        headers = headers[:smoke] if smoke else headers
        frames = list(range(len(headers)))

        def source(j):
            h = headers[j]
            xdr._bytes_seek(h['byte_offset'])
            f = xdr.read()
            need(f.time == h['time_ps'] and f.step == h['step'] and np.isfinite(f.x).all(), 'decoded_frame_identity')
            return h['frame_index'], float(h['time_ps']), np.asarray(f.x[:N * BPP], dtype=np.float32), np.asarray(f.box, dtype=float), None, None

    T = len(frames)
    A = {'frame_index': np.empty(T, np.int32), 'time_ps': np.empty(T, np.float64), 'box_nm': np.empty((T, 3), np.float64),
         'P': np.empty(T, np.int8), 'lcc': np.empty(T, np.float64), 'comp_label': np.empty((T, N), np.int16),
         'd_nm': np.empty((T, N), np.float32), 'n_site0': np.empty((T, N), np.uint8), 'n_site1': np.empty((T, N), np.uint8),
         'n_shared': np.empty((T, N), np.uint8), 'phi_deg': np.empty((T, N, 2), np.float32)}
    comp_parts, comp_ptr, eg_parts, eg_ptr, sk_parts, sk_ptr = [], [0], [], [0], [], [0]
    kernel_rows, cross_rows, mismatches = [], [], []
    for i, j in enumerate(frames):
        fi, tps, xyz32, box, cached_row, cached_graph = source(j)
        box = np.asarray(box, dtype=float)
        lengths = np.diag(box)
        need(np.max(np.abs(box - np.diag(lengths))) < 1e-12 and min(lengths) > 1.2, 'orthorhombic_box')
        xyz = np.asarray(xyz32, dtype=float)
        coords = np.asarray(xyz32[select], dtype=float)
        result = k.compute_sites_frame(coords, lengths, N, SITE_COUNTS)
        P, lcc, E = k.graph_frame_edges(G, graph, xyz, box)
        a = captured.pop('a')
        cross, _ = k.crosslayer_frame(coords, lengths, SITE_COUNTS, result, E)
        if cached_row is not None:
            same = (canon({q: cached_row[q] for q in result}) == canon(result) and cached_row['logical_time_ps'] == tps == 500. + 1000. * j
                    and cached_graph['graph_identity'] == graph_identity and cached_graph['P'] == P and cached_graph['lcc'] == lcc
                    and canon(cached_graph['cross']) == canon(cross))
            if not same:
                mismatches.append(j)
        comps = sorted((([int(m[1:]) - 1 for m in c['members']], int(c['winding_rank']), bool(c['finite'])) for c in a['components']),
                       key=lambda c: (-len(c[0]), min(c[0])))
        label = np.full(N, -1, dtype=np.int64)
        for idx, (members, rank, finite) in enumerate(comps):
            need(finite == (rank == 0) and (label[members] == -1).all(), 'component_rank_or_overlap')
            label[members] = idx
        need((label >= 0).all() and len(comps[0][0]) == a['largest_n'] and P == int(any(c[1] > 0 for c in comps)), 'components_ne_frozen')
        comp_parts.append(np.array([(len(c[0]), c[1], int(c[2])) for c in comps], dtype=np.int16))
        comp_ptr.append(comp_ptr[-1] + len(comps))
        eg_parts.append(np.array(sorted(E), dtype=np.int16).reshape(-1, 2))
        eg_ptr.append(eg_ptr[-1] + len(E))
        R, _, part = k.site_partner_sets(coords, lengths, N, SITE_COUNTS)
        keys = B.site_keys(np, k, coords, lengths, N, SITE_COUNTS)
        need(len(keys) == R == result['residue_pair_count'], 'site_keys_ne_frozen')
        rebuilt = [(set(), set()) for _ in range(N)]
        for key in keys.tolist():
            ru, rv = divmod(key, 2 * N)
            mu, su = divmod(ru, 2)
            mv, sv = divmod(rv, 2)
            rebuilt[mu][su].add(mv)
            rebuilt[mv][sv].add(mu)
        need(rebuilt == part, 'site_keys_do_not_rebuild_partner_sets')
        sk_parts.append(keys.astype(np.int32))
        sk_ptr.append(sk_ptr[-1] + len(keys))
        dist = k.site_center_distances(coords, lengths, N, SITE_COUNTS)
        need(float(np.mean(dist)) == result['distance_mean_nm'], 'd_ne_kernel')
        A['frame_index'][i] = fi; A['time_ps'][i] = tps; A['box_nm'][i] = lengths; A['P'][i] = P; A['lcc'][i] = lcc
        A['comp_label'][i] = label; A['d_nm'][i] = dist
        A['n_site0'][i] = [len(s0) for s0, _ in part]; A['n_site1'][i] = [len(s1) for _, s1 in part]
        A['n_shared'][i] = [len(s0 & s1) for s0, s1 in part]
        A['phi_deg'][i] = B.dihedrals_deg(np, xyz.reshape(N, BPP, 3), lengths, quads)
        kernel_rows.append(result); cross_rows.append(cross)
    G['null'].evaluate_graph_frame = original
    comp, eg = np.concatenate(comp_parts), np.concatenate(eg_parts)
    A.update(comp_ptr=np.asarray(comp_ptr, np.int32), comp_size=comp[:, 0].astype(np.int16), comp_rank=comp[:, 1].astype(np.int8),
             comp_finite=comp[:, 2].astype(np.bool_), eg_ptr=np.asarray(eg_ptr, np.int32), eg_u=eg[:, 0].copy(), eg_v=eg[:, 1].copy(),
             sk_ptr=np.asarray(sk_ptr, np.int32), sk_key=np.concatenate(sk_parts).astype(np.int32))
    need(set(A) == set(B.ARRAYS), 'array_set_ne')

    if mode == 'cache':
        status = 'CACHE_EXACT' if not mismatches and (smoke or T == 350) else 'CACHE_FAILED'
        overlap = None
    else:
        ref_meta = json.loads((Path(ref_dir) / (r['run'] + '.json')).read_bytes())
        ref_npz = Path(ref_dir) / (r['run'] + '.npz')
        need((ref_meta['status'] == 'CACHE_EXACT' or (smoke and ref_meta['status'] == 'SMOKE_CACHE_EXACT')) and B.file_sha(ref_npz) == ref_meta['npz']['sha256'], 'reference_not_exact')
        ref = np.load(ref_npz)
        where = {int(f): q for q, f in enumerate(ref['frame_index'])}
        checked, different = 0, []
        for i in range(T):
            f = int(A['frame_index'][i])
            if f not in where:
                continue
            q = where[f]; checked += 1
            same = all(np.array_equal(A[name][i], ref[name][q]) for name in FIXED)
            for ptr, names in RAGGED:
                same = same and all(np.array_equal(A[n][A[ptr][i]:A[ptr][i + 1]], ref[n][ref[ptr][q]:ref[ptr][q + 1]]) for n in names)
            if not same:
                different.append(f)
        expected = sum(1 for f in where if f <= int(A['frame_index'][-1]))
        status = ('SMOKE_' if smoke else '') + ('OVERLAP_EXACT' if checked == expected and not different and (smoke or expected == 50) else 'OVERLAP_FAILED')
        overlap = {'frames_expected': expected, 'frames_checked': checked, 'frames_different': different, 'reference_npz_sha256': ref_meta['npz']['sha256']}
    if smoke and mode == 'cache':
        status = 'SMOKE_' + status
    out = Path(out_dir)
    tag = '' if mode == 'cache' else '.early'
    npz = out / (r['run'] + tag + '.npz')
    with npz.open('xb') as fh:
        np.savez_compressed(fh, **A)
    meta = {'schema': SCHEMA, 'mode': mode, 'run': r['run'], 'sequence': r['sequence'], 'arm': r['arm'], 'common_id': r['common_id'],
            'host': socket.gethostname(), 'status': status, 'cache_frames_mismatched': mismatches, 'overlap': overlap,
            'source_identity': complete['source_identity'], 'graph_identity': graph_identity, 'site_roles': residues,
            'phi_quads_local_0based': [list(q) for q in quads], 'phi_labels': labels,
            'site_order': [x['residue_name'] + str(x['residue_index']) for x in residues], 'arrays': B.ARRAYS,
            'npz': {'file': npz.name, 'sha256': B.file_sha(npz), 'size': npz.stat().st_size},
            'kernel_rows': kernel_rows, 'crosslayer_rows': cross_rows, 'seconds': time.monotonic() - t_start,
            'window_statistics_computed': False}
    with (out / (r['run'] + tag + '.json')).open('x') as fh:
        json.dump(meta, fh, sort_keys=True, allow_nan=False)
        fh.write('\n')
    return {'run': r['run'], 'status': status, 'mismatched': len(mismatches), 'overlap': overlap and {q: overlap[q] for q in ('frames_checked', 'frames_expected')},
            'npz_sha256': meta['npz']['sha256'], 'seconds': round(meta['seconds'], 1)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mode', choices=['cache', 'early'], required=True)
    p.add_argument('--base', required=True, type=Path)
    p.add_argument('--plan', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--ref', type=Path)
    p.add_argument('--runs', default='')
    p.add_argument('--workers', type=int, default=3)
    p.add_argument('--smoke', type=int, default=0)
    a = p.parse_args()
    B = module(a.base, 'org_arrays_extract_v2', BASE_SHA256)
    B.need(os.nice(0) >= 19, 'run me with nice -n 19')
    B.need(a.mode == 'cache' or a.ref, '--ref (the cache arrays) is required for --mode early')
    plan = json.loads(a.plan.read_bytes())
    runs = plan['runs']
    if a.runs:
        wanted = a.runs.split(',')
        runs = [r for r in runs if r['run'] in wanted]
        B.need(len(runs) == len(wanted), 'unknown_run')
    a.out.mkdir(parents=True, exist_ok=False)
    start = {'event': 'START', 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'host': socket.gethostname(),
             'mode': a.mode, 'program_sha256': B.file_sha(__file__), 'plan_sha256': B.file_sha(a.plan),
             'readers': sorted({(r['reader_file'], r['reader_sha256']) for r in plan['runs']}), 'runs': [r['run'] for r in runs], 'smoke': a.smoke, 'niceness': os.nice(0)}
    print(json.dumps(start), flush=True)
    jobs = [(a.mode, str(a.base.resolve()), r, str(a.out),
             str(a.ref.resolve()) if a.ref else None, a.smoke) for r in runs]
    done = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers, mp_context=multiprocessing.get_context('spawn'), max_tasks_per_child=1) as pool:
        futures = {pool.submit(extract, job): job[2]['run'] for job in jobs}
        for f in concurrent.futures.as_completed(futures):
            try:
                res = f.result()
            except Exception as exc:
                res = {'run': futures[f], 'status': 'ERROR', 'error': type(exc).__name__ + ':' + str(exc)}
            done.append(res)
            print(json.dumps({'event': 'RUN_DONE', **res}), flush=True)
    good = 'CACHE_EXACT' if a.mode == 'cache' else 'OVERLAP_EXACT'
    final = {**start, 'event': 'FINAL', 'utc_end': datetime.datetime.now(datetime.timezone.utc).isoformat(),
             'results': sorted(done, key=lambda x: x['run']), 'all_exact': all(x['status'] == good for x in done) and len(done) == len(runs)}
    with (a.out / 'FINAL.json').open('x') as fh:
        json.dump(final, fh, sort_keys=True, indent=1)
        fh.write('\n')
    print(json.dumps({'event': 'FINAL', 'all_exact': final['all_exact']}), flush=True)
    return 0 if final['all_exact'] else 1


if __name__ == '__main__':
    sys.exit(main())
