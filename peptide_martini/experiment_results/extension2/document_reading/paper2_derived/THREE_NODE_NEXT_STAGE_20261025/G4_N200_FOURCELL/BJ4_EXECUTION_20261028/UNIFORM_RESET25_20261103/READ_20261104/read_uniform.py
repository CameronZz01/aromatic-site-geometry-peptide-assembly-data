#!/usr/bin/env python3
"""G4 N200 uniform reset25 read of 36 runs (definitions in READING_NOTE.md, fixed in writing before computation).

Step 1: d overlap for KWW (frozen binner d column + original standardize + WFD standardize_cells, none with bytes changed);
Step 2: the original integration kernel integrate_n200.py is run as a whole (bytes unchanged);
Step 3: the 22 old-protocol runs and the KWW_A1 consistent-DP re-check are listed side by side as protocol sensitivity, not mixed into the primary means.
Reads only the small science files received on this machine; does not read trajectories, does not run MD. Usage: python3 -B read_uniform.py
"""
import csv
import datetime
import hashlib
import importlib.util
import json
import os
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
U = HERE.parent
EXE = U.parent
G4 = EXE.parent
D = G4.parents[1]
INTEGRATOR = EXE / 'integrate_n200.py'
INTEGRATOR_SHA = '292aa60e4313bdf415a49f7b01ea2ff91d5ef93d8d122826be756a9f427a6e7c'
READER_SHA = '25f71cfb0301ad1785231a530d0f787ec53bcd1a802934f72416f506f83ebd8d'
QUEUE = G4 / 'package/QUEUE.json'
PROTOCOL = 'double_steep_reset25_emstep1e-4_total30000_v1'
WFDC = D / 'BJ5_ORIGINAL_AAF4_20261029/WFD_EXECUTION_20261101/NUMERICAL_RECHECK_20261101/ATOMCOUNT_RECOVERY_20261101/DISTANCE_CONDITIONAL_20261103/wfd_distance_conditional.py'
OLD_MEMBERS = EXE / 'COLLECTED/SCIENTIFIC_INTEGRATION/MEMBER_RUNS.tsv'
DP_CAND = EXE / 'KWW_A1_MATCHED_DP_REVIEW_20261102/COLLECTED_MATCHED_DP/CANDIDATE.json'
DP_ROOT = EXE / 'KWW_A1_MATCHED_DP_REVIEW_20261102/ROOT_ACCEPTANCE_20261103/ROOT_ACCEPTANCE.json'
FIELDS13 = ['d', 'phi_a', 'phi_b', 'theta_BBB', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only', 'random_E_Jaccard']
FIELDS = ['d', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only']
CELLS = ('A/A', 'OFF/A', 'A/OFF', 'OFF/OFF')
WINS = (('primary', 0, 300), ('late', 300, 600))
KINDS = ('target_OFF_minus_A_given_partners_A', 'target_OFF_minus_A_given_partners_OFF',
         'partners_OFF_minus_A_given_target_A', 'partners_OFF_minus_A_given_target_OFF', 'linear_difference_interaction')
COMPLETE = 'COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED'


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def need(ok, why):
    if not bool(ok):
        raise AssertionError(why)


def mod(name, p):
    s = importlib.util.spec_from_file_location(name, p)
    v = importlib.util.module_from_spec(s)
    sys.modules[name] = v
    s.loader.exec_module(v)
    return v


def rel(p):
    return pathlib.Path(p).resolve().relative_to(D.resolve()).as_posix()


def merge(rows):
    """Merge the science directories of the two machines into one: link, do not copy, do not change."""
    m = HERE / 'MERGED_SCIENCE'
    m.mkdir(exist_ok=True)
    where = {}
    for node in ('bj4', 'bj5'):
        need((U / 'COLLECTED' / node / 'work/TERMINAL.json').is_file(), 'terminal:' + node)
        for r in (U / 'COLLECTED' / node / 'work/science').iterdir():
            if r.is_dir() and r.name.startswith('g4n200__'):
                need(r.name not in where, 'duplicate:' + r.name)
                where[r.name] = node
    need(sorted(where) == sorted(x['run_id'] for x in rows), 'merged_set_equals_queue36')
    for rid, node in where.items():
        src = U / 'COLLECTED' / node / 'work/science' / rid
        link = m / rid
        if not link.is_symlink():
            link.symlink_to(os.path.relpath(src, m))
        need(link.resolve() == src.resolve(), 'link:' + rid)
    return m, where


def receipts(where):
    out = {}
    for rid, node in sorted(where.items()):
        run = U / 'COLLECTED' / node / 'work/runs' / rid
        need(not (run / 'FAILED.json').exists(), 'failed:' + rid)
        rc = json.loads((run / 'SCIENTIFIC_RECEIPT.json').read_text())
        need(rc['status'] == 'FIXED_TERM_STATIC_AND_IDENTITY_COMPLETE_PENDING_ROOT_ACCEPTANCE' and rc['reader_sha256'] == READER_SHA
             and rc['actual_preparation_protocol'] == PROTOCOL and rc['sampling_PASS'] is False and rc['group_or_ROOT_acceptance'] is False, 'receipt:' + rid)
        out[rid] = dict(node=node, receipt_sha256=sha(run / 'SCIENTIFIC_RECEIPT.json'))
    return out


def frames(merged, rid):
    with np.load(merged / rid / 'TARGET_FRAMES.npz', allow_pickle=False) as f:
        need([str(x) for x in f['fields']] == FIELDS13 and f['values'].shape == (600, 13) and int(f['target_id']) == 0, 'schema:' + rid)
        v = np.array(f['values'])
    return {k: v[:, i] for i, k in enumerate(FIELDS13)}


def d_overlap(rows, merged, wfdc):
    kww = [r for r in rows if r['sequence'] == 'KWW']
    fr = {r['run_id']: frames(merged, r['run_id']) for r in kww}
    out = []
    for batch in 'AB':
        boxes = sorted({r['common_id'] for r in kww if r['batch'] == batch})
        need(len(boxes) == 3, 'three_boxes')
        member = {c: [next(r['run_id'] for r in kww if r['common_id'] == b and r['target_state'] + '/' + r['partner_state'] == c) for b in boxes]
                  for c in CELLS}
        for win, s, e in WINS:
            for grid in ('primary', 'sensitivity'):
                h = {}
                for c in CELLS:
                    h[c] = []
                    for rid in member[c]:
                        v = fr[rid]
                        enc = wfdc.bins.encode_seven_readouts(d_nm=v['d'][s:e].tolist(), phi_a_deg=v['phi_a'][s:e].tolist(),
                                                              phi_b_deg=v['phi_b'][s:e].tolist(), theta_bbb_deg=v['theta_BBB'][s:e].tolist(), grid=grid)
                        need(enc.columns[0] == 'd', 'd_column')
                        idx, nb, d = np.array([r[0] for r in enc.rows]), enc.n_bins[0], v['d'][s:e]
                        ok = np.isfinite(v['O'][s:e])
                        h[c].append({'all_frames': (np.bincount(idx, minlength=nb).astype(float), np.bincount(idx, weights=d, minlength=nb)),
                                     'O_defined_frames': (np.bincount(idx[ok], minlength=nb).astype(float), np.bincount(idx[ok], weights=d[ok], minlength=nb))})
                entry = dict(batch=batch, window=win, grid=grid, boxes=boxes, run_order=member,
                             d_mean_per_run={c: [float(fr[rid]['d'][s:e].mean()) for rid in member[c]] for c in CELLS},
                             O_coverage_per_run={c: [float(np.isfinite(fr[rid]['O'][s:e]).mean()) for rid in member[c]] for c in CELLS},
                             backgrounds={}, four_cell={})
                for support in ('all_frames', 'O_defined_frames'):
                    arr = {c: (np.array([x[support][0] for x in h[c]]), np.array([x[support][1] for x in h[c]])) for c in CELLS}
                    empty = {c: [int(i) for i in np.flatnonzero(arr[c][0].sum(1) == 0)] for c in CELLS}
                    for bg, (toff, ta) in (('partners_A', ('OFF/A', 'A/A')), ('partners_OFF', ('OFF/OFF', 'A/OFF'))):
                        if empty[ta] or empty[toff]:
                            entry['backgrounds'].setdefault(bg, {})[support] = dict(estimable=False, empty_run_coverage={ta: empty[ta], toff: empty[toff]})
                            continue
                        res = wfdc.alg.standardize(arr[ta][0], arr[ta][1], arr[toff][0], arr[toff][1])
                        mine = wfdc.standardize_cells({'TA': arr[ta][0], 'TOFF': arr[toff][0]}, {'TA': arr[ta][1], 'TOFF': arr[toff][1]})
                        need(res['common_cells'] == mine['common_cells'] and abs(res['overlap_mass_Z'] - mine['overlap_mass_Z']) <= 1e-15, 'generalization')
                        b = dict(common_cells=res['common_cells'], total_cells=mine['total_cells'], overlap_mass_Z=res['overlap_mass_Z'], estimable=res['estimable'])
                        if res['estimable']:
                            b.update(retained_fraction_TA=res['retained_fraction_KWW'], retained_fraction_TOFF=res['retained_fraction_WKW'],
                                     minimum_cell_count=mine['minimum_cell_count'])
                        entry['backgrounds'].setdefault(bg, {})[support] = b
                    if any(empty.values()):
                        entry['four_cell'][support] = dict(estimable=False, empty_run_coverage=empty)
                        continue
                    four = wfdc.standardize_cells({c: arr[c][0] for c in CELLS}, {c: arr[c][1] for c in CELLS})
                    entry['four_cell'][support] = {k: four[k] for k in ('common_cells', 'total_cells', 'overlap_mass_Z', 'estimable')} | (
                        {'retained_fraction': four['retained_fraction']} if four['estimable'] else {})
                out.append(entry)
    return out


def responses(y):
    """Four-corner target values y[cell][field] -> five paired responses (same formula as the original integration kernel)."""
    out = {}
    for f in FIELDS:
        a = y['OFF/A'][f] - y['A/A'][f]
        o = y['OFF/OFF'][f] - y['A/OFF'][f]
        out[f] = dict(zip(KINDS, (a, o, y['A/OFF'][f] - y['A/A'][f], y['OFF/OFF'][f] - y['OFF/A'][f], o - a)))
    return out


def protocol_sensitivity(new):
    old = {(r['run_id'], r['window']): r for r in csv.DictReader(OLD_MEMBERS.open(), delimiter='\t')}
    newm = {(r['run_id'], r['window']): r for r in csv.DictReader((HERE / 'INTEGRATION/MEMBER_RUNS.tsv').open(), delimiter='\t')}
    num = lambda x: None if x in ('', 'None') else float(x)
    per_run = []
    for (rid, win), o in sorted(old.items()):
        n = newm[(rid, win)]
        need(n['preparation_protocol'] == PROTOCOL, 'new_protocol:' + rid)
        per_run.append(dict(run_id=rid, window=win, old_protocol=o['preparation_protocol'],
                            new_minus_old={f: (None if num(n[f]) is None or num(o[f]) is None else num(n[f]) - num(o[f])) for f in FIELDS}))
    dp = json.loads(DP_CAND.read_text())
    need(sha(DP_CAND) in DP_ROOT.read_text(), 'dp_candidate_root_pinned')
    a1 = {}
    for label, key in (('historical_mixed_SP_DP', 'historical_mixed_SP_DP_fourcell'), ('matched_old_DP', 'matched_old_DP_fourcell')):
        a1[label] = {}
        for win, _, _ in WINS:
            mem = dp[key]['windows'][win]['members']
            a1[label][win] = dict(protocols={c: mem[c]['preparation_protocol'] for c in CELLS},
                                  responses=responses({c: mem[c]['target'] for c in CELLS}))
    a1['uniform_reset25'] = {}
    for win, _, _ in WINS:
        y = {}
        for c in CELLS:
            t, p = c.split('/')
            rid = f"g4n200__KWW__{'TA' if t == 'A' else 'TOFF'}__{'PA' if p == 'A' else 'POFF'}__A1"
            y[c] = {f: num(newm[(rid, win)][f]) for f in FIELDS}
        a1['uniform_reset25'][win] = dict(protocols={c: PROTOCOL for c in CELLS}, responses=responses(y))
    # the per-box responses of new-protocol A1 must be identical to the original integration kernel's results
    for win, _, _ in WINS:
        pair = next(p for p in new['groups']['KWW_A']['windows'][win]['paired_common_box_responses'] if p['common_id'] == 'KWW_A1')
        for f in FIELDS:
            for k in KINDS:
                need(abs(pair['responses'][k][f] - a1['uniform_reset25'][win]['responses'][f][k]) <= 1e-12, 'a1_uniform_matches_integrator')
    wkw_b1 = {}
    for win, _, _ in WINS:
        o_a, o_off = old.get(('g4n200__WKW__TA__PA__B1', win)), old.get(('g4n200__WKW__TOFF__POFF__B1', win))
        n_a, n_off = newm[('g4n200__WKW__TA__PA__B1', win)], newm[('g4n200__WKW__TOFF__POFF__B1', win)]
        wkw_b1[win] = dict(old_protocols=[o_a['preparation_protocol'], o_off['preparation_protocol']],
                           old={f: num(o_off[f]) - num(o_a[f]) for f in FIELDS}, uniform={f: num(n_off[f]) - num(n_a[f]) for f in FIELDS})
    return dict(per_run_new_minus_old=per_run, KWW_A1_fourcell=a1, WKW_B1_homogeneous_OFF_minus_A=wkw_b1)


def main():
    core = mod('original_n200_integrator', INTEGRATOR)
    need(sha(INTEGRATOR) == INTEGRATOR_SHA, 'integrator_unchanged')
    wfdc = mod('wfd_distance_conditional_reused', WFDC)
    rows = core.queue_rows(QUEUE)
    merged, where = merge(rows)
    rc = receipts(where)
    new = core.integrate(merged, QUEUE, HERE / 'INTEGRATION')
    need(new['status'] == COMPLETE and new['validated_complete_runs'] == 36, 'integration_complete')
    for name, g in new['groups'].items():
        need(g['status'] == COMPLETE and not g['mixed_preparation_protocols'] and set(g['preparation_protocols_by_run'].values()) == {PROTOCOL}, 'group:' + name)
    overlap = d_overlap(rows, merged, wfdc)
    sens = protocol_sensitivity(new)
    out = dict(
        UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='G4_N200_UNIFORM36_READ_COMPUTED_PENDING_ROOT',
        reading_note_sha256=sha(HERE / 'READING_NOTE.md'), code_sha256=sha(__file__),
        original_integrator=dict(path=rel(INTEGRATOR), sha256=INTEGRATOR_SHA, used='queue_rows, integrate (whole), unchanged'),
        reused_distance_functions=dict(path=rel(WFDC), sha256=sha(WFDC), functions=['alg.standardize', 'bins.encode_seven_readouts (d column)', 'standardize_cells'],
                                       original_algorithm_sha256=sha(wfdc.ALG_PATH), frozen_bin_contract_sha256=sha(wfdc.BIN_PATH)),
        reader_sha256=READER_SHA, preparation_protocol=PROTOCOL, queue_sha256=sha(QUEUE),
        receipts=rc, integration_receipt_sha256=sha(HERE / 'INTEGRATION/INTEGRATION_RECEIPT.json'),
        integration_outputs_sha256={p.name: sha(p) for p in sorted((HERE / 'INTEGRATION').iterdir()) if p.is_file()},
        d_overlap_KWW=overlap, protocol_sensitivity=sens,
        mapping='M3', cutoff_nm='0.60', target_id_0based=0, new_MD=False, trajectory_read=False,
        sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN')
    with open(HERE / 'RESULTS.json', 'x') as fh:
        json.dump(out, fh, ensure_ascii=False, allow_nan=False)
    print(json.dumps(dict(runs=len(rc), groups=sorted(new['groups']), overlap_cells=len(overlap), sha256=sha(HERE / 'RESULTS.json'))))


if __name__ == '__main__':
    main()
