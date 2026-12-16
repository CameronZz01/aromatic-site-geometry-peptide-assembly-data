#!/usr/bin/env python3
"""WFD four-cell distance-conditional analysis (definitions in READING_NOTE.md, written before computation).

Reads only the TARGET_FRAMES.npz of the 24 signed-off runs; reads no trajectories, runs no MD.
- source loading and sha chain: the original integration core integrate_n200.load_run (bytes unchanged);
- d binning: the d column of the frozen binner mono_bin_contract.encode_seven_readouts;
- two cells on a single background: the original conditional algorithm analyze_conditional_sites.standardize (bytes unchanged);
- four-cell common standardization: the multi-cell generalization of standardize; given only two cells it must equal the original function item by item.
"""
import csv
import datetime
import hashlib
import importlib.util
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
H = HERE.parent
N = H.parent
D = N.parents[2]
T = D / 'THREE_NODE_NEXT_STAGE_20261025/WFD_N200_FOURCELL'
NEW, OLD = H / 'COLLECTED/wfd24/remote/work', N / 'SEGMENTED_COLLECTED/wfd24/remote/work'
B12 = H / 'SCIENCE_B12_20261103'
ALG_PATH = D / 'G4_AA_BRIDGE_PREPARATION_20261019/EXECUTION_20261020/CONDITIONAL_SITE_INTEGRATION_20261026/analyze_conditional_sites.py'
BIN_PATH = D / 'BJ5_ORIGINAL_AAF4_20261029/SOURCE/source_tree/MONO_AA_CG/mono_bin_contract.py'
FIELDS13 = ['d', 'phi_a', 'phi_b', 'theta_BBB', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only', 'random_E_Jaccard']
TARGETS = ('O', 'I_site', 'U', 'n1_only', 'n2_only', 'n1', 'n2', 'zero_partner')
CELLS = ('A/A', 'OFF/A', 'A/OFF', 'OFF/OFF')
KINDS = {'target_OFF_minus_A_given_partners_A': ('OFF/A', 'A/A'),
         'target_OFF_minus_A_given_partners_OFF': ('OFF/OFF', 'A/OFF')}
INTERACTION = 'linear_difference_interaction'
checks = 0


def need(ok, label):
    global checks
    checks += 1
    if not ok:
        raise AssertionError(label)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def mod(name, p):
    s = importlib.util.spec_from_file_location(name, p)
    v = importlib.util.module_from_spec(s)
    sys.modules[name] = v
    s.loader.exec_module(v)
    return v


core = mod('original_wfd_integrator', T / 'BJ5_EXECUTION_20261029/integrate_n200.py')
alg = mod('original_conditional', ALG_PATH)
bins = mod('frozen_mono_bin_contract', BIN_PATH)
need(sha(BIN_PATH) == alg.BIN_SHA, 'bin_contract_is_the_frozen_one')


def rel(p):
    return str(pathlib.Path(p).relative_to(D))


def close(a, b, tol=1e-12):
    return (a is None and b is None) or (a is not None and b is not None and abs(a - b) <= tol * max(1.0, abs(b)))


def stats(values):
    a = np.asarray(values, float)
    return {'per_box': a.tolist(), 'mean': float(a.mean()), 'range': [float(a.min()), float(a.max())],
            'same_sign_boxes': f'{int((a > 0).sum())}+/{int((a < 0).sum())}-/{len(a)}'}


def load():
    acc = json.loads((B12 / 'ROOT_ACCEPTANCE.json').read_text())
    for name in ('B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json', 'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json'):
        need(sha(B12 / name) == acc['files_sha256'][name], 'signed_unchanged:' + name)
    cand = json.loads((B12 / 'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json').read_text())
    need(cand['source_SHA256'][rel(core.__file__)] == sha(core.__file__), 'original_kernel_unchanged')
    static = json.loads((B12 / 'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json').read_text())
    rows = core.queue_rows(T / 'package/QUEUE.json')
    runs = {}
    for row in rows:
        work = OLD if row['common_id'] == 'WFD_A1' else NEW
        value, status = core.load_run(work / 'science', row)
        need(value is not None, 'load_run:' + row['run_id'] + str(status))
        rdir = work / 'science' / row['run_id']
        tf = rdir / 'TARGET_FRAMES.npz'
        if row['common_id'] != 'WFD_A1':
            need(static['source_SHA256'][rel(tf)] == sha(tf), 'static_replay_pin:' + row['run_id'])
        summary = json.loads((rdir / 'RUN_SUMMARY.json').read_text())
        need([list(w) for w in summary['window_indices']] == [['primary', 0, 300], ['late', 300, 600]], 'window_indices')
        with np.load(tf, allow_pickle=False) as f:
            fields = [str(x) for x in f['fields']]
            vals = np.array(f['values'])
            tid = int(f['target_id'])
        need(fields == FIELDS13 and vals.shape == (600, 13) and tid == 0, 'target_frames_schema')
        runs[row['run_id']] = {'row': row, 'summary': summary, 'v': {k: vals[:, i] for i, k in enumerate(fields)},
                               'sha': {'TARGET_FRAMES.npz': sha(tf), 'RUN_SUMMARY.json': sha(rdir / 'RUN_SUMMARY.json')},
                               'path': rel(tf)}
    return rows, runs, static


def frame_algebra(v):
    for k in ('n1', 'n2', 'I_site', 'U', 'A', 'n1_only', 'n2_only'):
        need(np.isfinite(v[k]).all() and (v[k] >= 0).all() and np.array_equal(v[k], np.round(v[k])), 'integer_count:' + k)
    need(np.array_equal(v['n1_only'], v['n1'] - v['I_site']) and np.array_equal(v['n2_only'], v['n2'] - v['I_site']), 'only_algebra')
    need(np.array_equal(v['U'], v['n1'] + v['n2'] - v['I_site']), 'U_algebra')
    pos = v['U'] > 0
    need(np.array_equal(pos, np.isfinite(v['O'])), 'O_defined_iff_U_positive')
    need(np.allclose(v['O'][pos], v['I_site'][pos] / v['U'][pos], rtol=0, atol=1e-15), 'O_equals_I_over_U')
    need(np.isfinite(v['d']).all() and (v['d'] > 0).all(), 'finite_d')


def window_means(run, win, s, e):
    v = run['v']
    ref = run['summary']['windows'][win]['target_run_mean']
    need(ref['n_frames'] == e - s, 'frames_per_window')
    for k in ('d', 'n1', 'n2', 'I_site', 'U', 'A', 'n1_only', 'n2_only'):
        need(close(float(v[k][s:e].mean()), ref[k]), f'full_mean:{run["row"]["run_id"]}:{win}:{k}')
    o = v['O'][s:e]
    need(close(float(o[np.isfinite(o)].mean()), ref['O']), 'full_mean_O')
    need(close(float(np.isfinite(o).mean()), ref['O_coverage_fraction']), 'O_coverage')


def histograms(run, s, e, grid):
    v = run['v']
    enc = bins.encode_seven_readouts(d_nm=v['d'][s:e].tolist(), phi_a_deg=v['phi_a'][s:e].tolist(),
                                     phi_b_deg=v['phi_b'][s:e].tolist(), theta_bbb_deg=v['theta_BBB'][s:e].tolist(), grid=grid)
    need(enc.columns[0] == 'd', 'd_column')
    idx = np.array([r[0] for r in enc.rows])
    nb = enc.n_bins[0]
    out = {}
    for t in TARGETS:
        if t == 'O':
            val = v['O'][s:e]
            ok = np.isfinite(val)
        elif t == 'zero_partner':
            val = (v['U'][s:e] == 0).astype(float)
            ok = np.ones(e - s, bool)
        else:
            val = v[t][s:e]
            ok = np.ones(e - s, bool)
        c = np.bincount(idx[ok], minlength=nb).astype(float)
        sm = np.bincount(idx[ok], weights=val[ok], minlength=nb)
        need(int(c.sum()) == int(ok.sum()), 'histogram_conservation')
        out[t] = (c, sm)
    return out, idx, nb


def standardize_cells(cs, ss):
    """Multi-cell generalization of the original standardize: common support = every run of every cell has records in that bin; q = the bin-wise minimum of the mean populations of the cells, then renormalized."""
    names = list(cs)
    n = {g: cs[g].sum(1) for g in names}
    need(all((n[g] > 0).all() for g in names), 'empty_run_coverage')
    p = {g: (cs[g] / n[g][:, None]).mean(0) for g in names}
    support = np.logical_and.reduce([(cs[g] > 0).all(0) for g in names])
    overlap = np.min([p[g] for g in names], axis=0) * support
    z = float(overlap.sum())
    out = {'common_cells': int(support.sum()), 'total_cells': int(support.size), 'overlap_mass_Z': z,
           'full': {g: (ss[g].sum(1) / n[g]).tolist() for g in names}}
    if z == 0:
        out['estimable'] = False
        return out
    q = overlap / z
    std, una, ret = {}, {}, {}
    for g in names:
        c, s = cs[g][:, support], ss[g][:, support]
        std[g] = ((s / c) @ q[support]).tolist()
        una[g] = (s.sum(1) / c.sum(1)).tolist()
        ret[g] = (c.sum(1) / n[g]).tolist()
    out.update(estimable=True, standardized=std, same_support_unadjusted=una, retained_fraction=ret,
               minimum_cell_count=int(min(cs[g][:, support].min() for g in names)))
    return out


def relabel(obj):
    m = {'KWW': 'TA', 'WKW': 'TOFF'}
    drop = {'q', 'support_flat_indices', 'nine_cross_run_differences_not_replicates'}
    f = lambda t: t.replace('WKW_minus_KWW', 'TOFF_minus_TA').replace('KWW', m['KWW']).replace('WKW', m['WKW'])
    if isinstance(obj, dict):
        return {f(k): relabel(v) for k, v in obj.items() if k not in drop}
    if isinstance(obj, list):
        return [relabel(v) for v in obj]
    return f(obj) if isinstance(obj, str) else obj


def main():
    rows, runs, static = load()
    tsv = {(r['run_id'], r['window']): r for r in csv.DictReader((B12 / 'TARGET_MEMBER_RUNS.tsv').open(), delimiter='\t')}
    for run in runs.values():
        frame_algebra(run['v'])
        for win, s, e in run['summary']['window_indices']:
            window_means(run, win, s, e)
            t = tsv[(run['row']['run_id'], win)]
            for k in ('d', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only'):
                need(close(float(run['summary']['windows'][win]['target_run_mean'][k]), float(t[k])), 'signed_tsv:' + k)
    cells_out = []
    for batch in 'AB':
        boxes = sorted({r['common_id'] for r in rows if r['batch'] == batch})
        need(len(boxes) == 3, 'three_boxes')
        member = {c: [next(x for x in runs.values() if x['row']['common_id'] == b and
                           x['row']['target_state'] + '/' + x['row']['partner_state'] == c) for b in boxes] for c in CELLS}
        for win, s, e in (('primary', 0, 300), ('late', 300, 600)):
            ref_pairs = {p['common_id']: p['responses'] for p in static['groups'][batch]['windows'][win]['paired_common_box_responses']}
            for grid in ('primary', 'sensitivity'):
                hist = {c: [histograms(r, s, e, grid) for r in member[c]] for c in CELLS}
                cell = {'batch': batch, 'window': win, 'grid': grid, 'boxes': boxes,
                        'run_order': {c: [r['row']['run_id'] for r in member[c]] for c in CELLS},
                        'd_bin_counts_all_frames': {c: [np.bincount(h[1], minlength=h[2]).astype(int).tolist() for h in hist[c]] for c in CELLS},
                        'd_mean_per_run': {c: [float(r['v']['d'][s:e].mean()) for r in member[c]] for c in CELLS},
                        'pairwise': {}, 'four_cell': {}}
                for t in TARGETS:
                    arr = {c: (np.array([h[0][t][0] for h in hist[c]]), np.array([h[0][t][1] for h in hist[c]])) for c in CELLS}
                    # two cells on a single background: call the original standardize verbatim (first group TA, second group TOFF)
                    for bg, (toff, ta) in (('partners_A', ('OFF/A', 'A/A')), ('partners_OFF', ('OFF/OFF', 'A/OFF'))):
                        res = alg.standardize(arr[ta][0], arr[ta][1], arr[toff][0], arr[toff][1])
                        mine = standardize_cells({'TA': arr[ta][0], 'TOFF': arr[toff][0]}, {'TA': arr[ta][1], 'TOFF': arr[toff][1]})
                        need(res['common_cells'] == mine['common_cells'] and abs(res['overlap_mass_Z'] - mine['overlap_mass_Z']) <= 1e-15,
                             'generalization_support')
                        for g, orig in (('TA', 'KWW'), ('TOFF', 'WKW')):
                            need(all(abs(a - b) <= 1e-14 for a, b in zip(res['full_peptide_frame_mean'][orig]['per_run'], mine['full'][g])), 'gen_full')
                            if res['estimable']:
                                need(all(abs(a - b) <= 1e-14 for a, b in zip(res['standardized'][orig]['per_run'], mine['standardized'][g])), 'gen_std')
                                need(all(abs(a - b) <= 1e-14 for a, b in zip(res['same_support_unadjusted'][orig]['per_run'],
                                                                            mine['same_support_unadjusted'][g])), 'gen_una')
                                need(all(abs(a - b) <= 1e-14 for a, b in zip(res['retained_fraction_' + orig], mine['retained_fraction'][g])), 'gen_ret')
                        entry = relabel(res)
                        if res['estimable']:
                            entry['per_box_paired_difference'] = {
                                k: (np.array(res[k]['WKW']['per_run']) - np.array(res[k]['KWW']['per_run'])).tolist()
                                for k in ('full_peptide_frame_mean', 'same_support_unadjusted', 'standardized')}
                        cell['pairwise'].setdefault(bg, {})[t] = entry
                    # four-cell common standardization: same support, same q
                    four = standardize_cells({c: arr[c][0] for c in CELLS}, {c: arr[c][1] for c in CELLS})
                    resp = {}
                    for layer in ('full', 'same_support_unadjusted', 'standardized'):
                        if layer != 'full' and not four['estimable']:
                            continue
                        x = {c: np.array(four[layer][c]) for c in CELLS}
                        k_a = x['OFF/A'] - x['A/A']
                        k_off = x['OFF/OFF'] - x['A/OFF']
                        resp[layer] = {'target_OFF_minus_A_given_partners_A': stats(k_a),
                                       'target_OFF_minus_A_given_partners_OFF': stats(k_off),
                                       INTERACTION: stats(k_off - k_a)}
                    # full-record four-cell responses must equal the signed-off static replay box by box (zero partner is a readout new to this analysis; checked separately against the 1−O coverage)
                    if t not in ('zero_partner',):
                        for i, b in enumerate(boxes):
                            for kind in (*KINDS, INTERACTION):
                                need(close(resp['full'][kind]['per_box'][i], ref_pairs[b][kind][t], 1e-11), f'signed_box_response:{b}:{win}:{kind}:{t}')
                    else:
                        for c in CELLS:
                            for i, r in enumerate(member[c]):
                                need(close(four['full'][c][i], 1 - r['summary']['windows'][win]['target_run_mean']['O_coverage_fraction']), 'zero_partner_full')
                    four['responses'] = resp
                    cell['four_cell'][t] = four
                # set identity U = n1 + n2 − I_site on the same four-cell support
                f4 = cell['four_cell']
                if all(f4[k]['estimable'] for k in ('n1', 'n2', 'I_site', 'U')):
                    for c in CELLS:
                        for layer in ('standardized', 'same_support_unadjusted'):
                            u = np.array(f4['U'][layer][c])
                            need(np.allclose(u, np.array(f4['n1'][layer][c]) + np.array(f4['n2'][layer][c]) - np.array(f4['I_site'][layer][c]),
                                             rtol=0, atol=1e-10), 'standardized_set_identity')
                cells_out.append(cell)
    out = {
        'UTC': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'status': 'WFD_DISTANCE_CONDITIONAL_COMPUTED_PENDING_ROOT',
        'reading_note_sha256': sha(HERE / 'READING_NOTE.md'),
        'code_sha256': sha(__file__),
        'original_algorithm': {'path': rel(ALG_PATH), 'sha256': sha(ALG_PATH), 'functions_reused': ['standardize']},
        'frozen_bin_contract': {'path': rel(BIN_PATH), 'sha256': sha(BIN_PATH), 'column': 'd'},
        'original_kernel': {'path': rel(core.__file__), 'sha256': sha(core.__file__), 'functions_reused': ['queue_rows', 'load_run']},
        'signed_inputs': {n: sha(B12 / n) for n in ('ROOT_ACCEPTANCE.json', 'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json',
                                                    'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json', 'TARGET_MEMBER_RUNS.tsv')},
        'sources': {k: {'path': r['path'], **r['sha']} for k, r in sorted(runs.items())},
        'mapping': 'M3', 'cutoff_nm': '0.60', 'target_id_0based': 0, 'layer': 'd',
        'coverage': {'O': 'U>0 target frames', 'counts_and_zero_partner': 'all target frames'},
        'checks': checks, 'post_hoc': True, 'new_MD': False, 'trajectory_read': False,
        'sampling_status': 'NOT_ASSESSED', 'AA_CG_compatibility': 'UNKNOWN',
        'cells': cells_out,
    }
    with open(HERE / 'RESULTS.json', 'x') as fh:
        json.dump(out, fh, ensure_ascii=False, allow_nan=False)
    print(json.dumps({'cells': len(cells_out), 'checks': checks, 'sha256': sha(HERE / 'RESULTS.json')}))


if __name__ == '__main__':
    main()
