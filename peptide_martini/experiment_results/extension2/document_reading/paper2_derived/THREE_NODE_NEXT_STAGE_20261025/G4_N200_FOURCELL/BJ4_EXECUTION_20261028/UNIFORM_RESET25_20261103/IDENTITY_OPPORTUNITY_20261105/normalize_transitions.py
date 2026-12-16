#!/usr/bin/env python3
"""G4 N200 KWW/WFD four cells: endpoint transitions normalized by the number of start opportunities (definitions in READING_NOTE.md, fixed before computation).

Reads only signed-off files on this machine: the identity-layer RESULTS.json (pinned by ROOT 1a39fa0c) gives the RUN_EVENTS / TARGET_EVENTS sha of each run;
the per-time-pair 4x4 matrices summed over each window must equal the signed-off state_transition_counts cell by cell; proportion = count within window / start opportunities within window.
Four-cell responses and summaries call the original WFD integration core five_responses / statistics (bytes unchanged, functions only called). No trajectories read, no MD run.
Usage: python3 -B normalize_transitions.py (outputs written exclusively)
"""
import csv
import datetime
import hashlib
import importlib.util
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
U = HERE.parent
TN = U.parents[2]
D = TN.parent
IDREAD = U / 'IDENTITY_READ_20261104'
WFDCORE = TN / 'WFD_N200_FOURCELL/BJ5_EXECUTION_20261029/integrate_n200.py'
PIN = dict(ID_ROOT='1a39fa0c7b82e716342cf5c8a2aee172b7adc5facb277e9120e386ab27f3bf27',
           ID_RESULTS='ab926383821de08872b35aac302658af726b8375d810439826d2486841a7b6a1',
           WFDCORE='67af167ca9d1919376d18a3b5bdc789d1145e8455a512322a1adb6db948efaaa')
STATES = ('none', 'site1_only', 'shared', 'site2_only')
STARTS = STATES + ('single',)
CELLS = ('A/A', 'OFF/A', 'A/OFF', 'OFF/OFF')
PAIRS = {'tau1000ps': 299, 'tau10000ps': 290}
WINS = ('primary', 'late')
checks = 0


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def need(ok, why):
    global checks
    checks += 1
    if not bool(ok):
        raise AssertionError(why)


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def run_values(ev, z):
    """One run: for each window and lag, the within-window count C, the number of start opportunities M, the proportion p=C/M (None when M=0) and the time coverage T."""
    vals, cover = {}, {}
    for lag, npairs in PAIRS.items():
        to, tn, tr_all = z[lag + '__time_old_ps'], z[lag + '__time_new_ps'], z[lag + '__state_transitions']
        need(tr_all.shape == (len(to), 4, 4) and (tr_all.sum(axis=(1, 2)) == 199).all(), 'pair_matrix_sums_199')
        for win in WINS:
            lo, hi = ev['windows_ps_inclusive'][win]
            sel = (to >= lo) & (tn <= hi)
            need(int(sel.sum()) == npairs, 'window_pairs')
            tr = tr_all[sel].astype(np.int64)
            C = tr.sum(axis=0)
            need(np.array_equal(C, np.asarray(ev['window_lag_reports'][lag]['union'][win]['state_transition_counts'], dtype=np.int64)),
                 'window_sum_equals_signed_counts')
            n_t = tr.sum(axis=2)
            rows = {s: (C[i], n_t[:, i]) for i, s in enumerate(STATES)}
            rows['single'] = (C[1] + C[3], n_t[:, 1] + n_t[:, 3])
            for s in STARTS:
                c, nt = rows[s]
                M = int(c.sum())
                need(M == int(nt.sum()), 'opportunity_identity')
                vals[f'{win}/{lag}/opportunity/{s}'] = M / npairs
                cover[f'{win}/{lag}/{s}'] = dict(time_pairs_with_opportunity=int((nt > 0).sum()), time_pairs=npairs, opportunity_records=M)
                for j, e in enumerate(STATES):
                    vals[f'{win}/{lag}/count/{s}->{e}'] = int(c[j]) / npairs
                    vals[f'{win}/{lag}/proportion/{s}->{e}'] = int(c[j]) / M if M > 0 else None
                if M > 0:
                    need(abs(sum(int(c[j]) / M for j in range(4)) - 1.0) <= 1e-12, 'row_proportions_sum_1')
    return vals, cover


def load_runs():
    root = read(IDREAD / 'ROOT_ACCEPTANCE.json')
    need(root['status'] == 'ROOT_ACCEPTED_G4_N200_UNIFORM36_IDENTITY_LAYER_READ' and root['files_sha256']['RESULTS.json'] == PIN['ID_RESULTS'], 'identity_root')
    res = read(IDREAD / 'RESULTS.json')
    runs = {}
    for rid, r in sorted(res['runs'].items()):
        ide = D / r['paths']['identity']
        for name in ('RUN_EVENTS.json', 'TARGET_EVENTS.npz'):
            need(sha(ide / name) == r['sha256'][name], 'n200_pin:' + rid + ':' + name)
        runs[rid] = dict(events=ide / 'RUN_EVENTS.json', npz=ide / 'TARGET_EVENTS.npz', sha256={k: r['sha256'][k] for k in ('RUN_EVENTS.json', 'TARGET_EVENTS.npz')})
    for rid, w in sorted(res['wfd_sources'].items()):
        p = D / w['path']
        need(sha(p) == w['RUN_EVENTS.json'], 'wfd_pin:' + rid)
        z = p.with_name('TARGET_EVENTS.npz')
        need(sha(z) == read(p)['target_events_sha256'], 'wfd_npz_pin:' + rid)
        runs[rid] = dict(events=p, npz=z, sha256={'RUN_EVENTS.json': w['RUN_EVENTS.json'], 'TARGET_EVENTS.npz': sha(z)})
    need(len(runs) == 60, 'sixty_runs')
    for rid, r in runs.items():
        ev = read(r['events'])
        need(ev['state_order'] == list(STATES) and ev['potential_partners'] == 199 and ev['lags_ps'] == [1000, 10000], 'schema:' + rid)
        need(ev['run_identity']['run_id'] == rid and ev['run_identity']['target_id_0based'] == 0, 'identity:' + rid)
        r['row'] = {k: ev['run_identity'][k] for k in ('run_id', 'sequence', 'common_id', 'batch', 'target_state', 'partner_state')}
        with np.load(r['npz'], allow_pickle=False) as z:
            need(int(z['target_id']) == 0 and int(z['n_peptides']) == 200, 'npz_target:' + rid)
            r['vals'], r['cover'] = run_values(ev, z)
    return runs


def response_keys(runs):
    return sorted(k for k in next(iter(runs.values()))['vals'] if '/coverage/' not in k)


def fourcell(rows, runs, label, wfd):
    keys = response_keys(runs)
    groups = {}
    for batch in ('A', 'B', 'ALL6'):
        sel = [r for r in rows if batch == 'ALL6' or r['batch'] == batch]
        commons = sorted({r['common_id'] for r in sel})
        need(len(commons) == (6 if batch == 'ALL6' else 3), 'box_count:' + label + batch)
        boxes = []
        for common in commons:
            corner = {r['target_state'] + '/' + r['partner_state']: r['run_id'] for r in sel if r['common_id'] == common}
            need(sorted(corner) == sorted(CELLS), 'four_corners:' + common)
            boxes.append(dict(common_id=common, member_run_ids=corner,
                              responses={k: wfd.five_responses({c: runs[corner[c]]['vals'][k] for c in CELLS}) for k in keys}))
        groups[f'{label}_{batch}'] = dict(common_ids=commons, paired_common_box_responses=boxes,
                                          summary={k: {kind: wfd.statistics([b['responses'][k][kind] for b in boxes]) for kind in wfd.KINDS} for k in keys})
    return groups


def homogeneous(rows, runs, label, wfd):
    keys = response_keys(runs)
    groups = {}
    for batch in ('A', 'B', 'ALL6'):
        sel = [r for r in rows if batch == 'ALL6' or r['batch'] == batch]
        boxes = []
        for common in sorted({r['common_id'] for r in sel}):
            corner = {r['target_state'] + '/' + r['partner_state']: r['run_id'] for r in sel if r['common_id'] == common}
            need(sorted(corner) == ['A/A', 'OFF/OFF'], 'two_corners:' + common)
            boxes.append(dict(common_id=common, member_run_ids=corner,
                              homogeneous_OFF_minus_A={k: wfd.subtract(runs[corner['OFF/OFF']]['vals'][k], runs[corner['A/A']]['vals'][k]) for k in keys}))
        groups[f'{label}_{batch}'] = dict(boxes=boxes, summary={k: wfd.statistics([b['homogeneous_OFF_minus_A'][k] for b in boxes]) for k in keys})
    return groups


def tsv(path, head, rows):
    with open(path, 'x', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


def fmt(x, d=3):
    return '—' if x is None else f'{x:+.{d}f}'


def signs(values):
    if any(v is None for v in values):
        return 'missing'
    p, n = sum(v > 0 for v in values), sum(v < 0 for v in values)
    return f'{p}+/{n}−' + (f'/{len(values) - p - n} zero' if len(values) - p - n else '')


SHOW = ('single->shared', 'site1_only->shared', 'site2_only->shared', 'shared->shared', 'shared->site1_only', 'shared->site2_only', 'shared->none', 'none->shared')
KIND_ZH = {'target_OFF_minus_A_given_partners_A': 'target OFF − A | partners A', 'target_OFF_minus_A_given_partners_OFF': 'target OFF − A | partners OFF',
           'partners_OFF_minus_A_given_target_A': 'partners OFF − A | target A', 'partners_OFF_minus_A_given_target_OFF': 'partners OFF − A | target OFF',
           'linear_difference_interaction': 'linear interaction difference'}
LAG_ZH = {'tau1000ps': '1 ns', 'tau10000ps': '10 ns'}
WIN_ZH = {'primary': 'primary window', 'late': 'late window'}


def render(out, groups, wkw, runs):
    L = ['# G4 N200: endpoint transitions normalized by the number of start opportunities — results tables', '',
         'Generated by `normalize_transitions.py` from the signed-off identity files (definitions in READING_NOTE.md). Proportion p(i→j) = count of i→j within window / number of partner–time-pair records within window whose start is i; '
         '"single-site" is the start pooling site 1 only and site 2 only. For KWW sites 1/2 are W2/W3, for WFD W1/F2.',
         'Each cell is written as "batch A mean / batch B mean (signs over six boxes)". Boxes are the independent replicate units; views share the same set of runs and are not independent tests. Ranges are not confidence intervals.', '']
    L += ['## 0. Conditional proportions at each corner (partner A background, primary window; three-box means, batch A / batch B)', '',
          '| Background | Lag | Corner | Single-site start population | Single-site→shared | Shared start population | Shared→shared | Shared→no contact | No contact→shared |', '|---|---|---|---|---|---|---|---|---|']
    for bg in ('KWW', 'WFD'):
        for lag in PAIRS:
            for cell in ('A/A', 'OFF/A'):
                vals = []
                for k in ('opportunity/single', 'proportion/single->shared', 'opportunity/shared', 'proportion/shared->shared', 'proportion/shared->none', 'proportion/none->shared'):
                    per = []
                    for batch in ('A', 'B'):
                        rids = [r['row']['run_id'] for r in runs.values() if r['row']['sequence'] == bg and r['row']['batch'] == batch
                                and r['row']['target_state'] + '/' + r['row']['partner_state'] == cell]
                        need(len(rids) == 3, 'cell_members')
                        xs = [runs[x]['vals'][f'primary/{lag}/{k}'] for x in rids]
                        per.append(None if any(v is None for v in xs) else sum(xs) / 3)
                    d = 4 if 'none->' in k else 3
                    vals.append(' / '.join('—' if v is None else f'{v:.{d}f}' for v in per))
                L.append(f'| {bg} | {LAG_ZH[lag]} | target {cell.split("/")[0]}, partners {cell.split("/")[1]} | ' + ' | '.join(vals) + ' |')
    L.append('')
    for kind in KIND_ZH:
        L += [f'## {list(KIND_ZH).index(kind) + 1}. {KIND_ZH[kind]}: response of the conditional proportions', '',
              '| Background | Window | Lag | ' + ' | '.join(SHOW) + ' |', '|---|---|---|' + '---|' * len(SHOW)]
        for bg in ('KWW', 'WFD'):
            for win in WINS:
                for lag in PAIRS:
                    cells = []
                    for s in SHOW:
                        k = f'{win}/{lag}/proportion/{s}'
                        a, b = groups[f'{bg}_A']['summary'][k][kind]['mean'], groups[f'{bg}_B']['summary'][k][kind]['mean']
                        cells.append(f'{fmt(a)} / {fmt(b)} ({signs(groups[bg + "_ALL6"]["summary"][k][kind]["values"])})')
                    L.append(f'| {bg} | {WIN_ZH[win]} | {LAG_ZH[lag]} | ' + ' | '.join(cells) + ' |')
        L.append('')
    L += ['## 6. Target OFF response of the start opportunities (start population per time pair), for comparison', '',
          '| Background | Window | Lag | Partner background | Single-site | Site 1 only | Shared | Site 2 only |', '|---|---|---|---|---|---|---|---|']
    for bg in ('KWW', 'WFD'):
        for win in WINS:
            for lag in PAIRS:
                for kind, zh in (('target_OFF_minus_A_given_partners_A', 'partners A'), ('target_OFF_minus_A_given_partners_OFF', 'partners OFF')):
                    cells = []
                    for s in ('single', 'site1_only', 'shared', 'site2_only'):
                        k = f'{win}/{lag}/opportunity/{s}'
                        a, b = groups[f'{bg}_A']['summary'][k][kind]['mean'], groups[f'{bg}_B']['summary'][k][kind]['mean']
                        cells.append(f'{fmt(a, 2)} / {fmt(b, 2)} ({signs(groups[bg + "_ALL6"]["summary"][k][kind]["values"])})')
                    L.append(f'| {bg} | {WIN_ZH[win]} | {LAG_ZH[lag]} | {zh} | ' + ' | '.join(cells) + ' |')
    L += ['', '## 7. Whether the two backgrounds go in the same direction (the two conditional responses of target OFF; counted only when all six boxes have the same sign)', '',
          '| Readout | Views | KWW and WFD both same sign over six boxes and same direction | Only KWW same sign over six boxes | Only WFD same sign over six boxes | Both same sign over six boxes but opposite directions |', '|---|---|---|---|---|---|']
    for s in SHOW:
        tally = [0, 0, 0, 0]
        n = 0
        for win in WINS:
            for lag in PAIRS:
                for kind in ('target_OFF_minus_A_given_partners_A', 'target_OFF_minus_A_given_partners_OFF'):
                    n += 1
                    sg = {}
                    for bg in ('KWW', 'WFD'):
                        v = groups[bg + '_ALL6']['summary'][f'{win}/{lag}/proportion/{s}'][kind]['values']
                        sg[bg] = 1 if all(x is not None and x > 0 for x in v) else -1 if all(x is not None and x < 0 for x in v) else 0
                    if sg['KWW'] and sg['WFD']:
                        tally[0 if sg['KWW'] == sg['WFD'] else 3] += 1
                    elif sg['KWW']:
                        tally[1] += 1
                    elif sg['WFD']:
                        tally[2] += 1
        L.append(f'| {s} | {n} | {tally[0]} | {tally[1]} | {tally[2]} | {tally[3]} |')
    L += ['', '## 8. WKW homogeneous (all OFF − all A, companion)', '',
          '| Window | Lag | ' + ' | '.join(SHOW) + ' |', '|---|---|' + '---|' * len(SHOW)]
    for win in WINS:
        for lag in PAIRS:
            cells = []
            for s in SHOW:
                k = f'{win}/{lag}/proportion/{s}'
                cells.append(f'{fmt(wkw["WKW_A"]["summary"][k]["mean"])} / {fmt(wkw["WKW_B"]["summary"][k]["mean"])} ({signs(wkw["WKW_ALL6"]["summary"][k]["values"])})')
            L.append(f'| {WIN_ZH[win]} | {LAG_ZH[lag]} | ' + ' | '.join(cells) + ' |')
    undefined = sorted({f'{rid}:{k}' for rid, r in runs.items() for k, v in r['vals'].items() if v is None})
    L += ['', f'Not estimable (start opportunities = 0) run × readout: {len(undefined)} items' + (': ' + '; '.join(undefined[:20]) if undefined else '') + '.', '',
          'Proportions are finite-lag endpoint conditional descriptions, not continuous-time rates, transition probabilities, residence lifetimes or energy barriers; no causal decomposition of changes in O or I_site is made. Sampling NOT_ASSESSED; AA–CG compatibility UNKNOWN.', '']
    with open(out, 'x') as fh:
        fh.write('\n'.join(L))


def main():
    need(sha(IDREAD / 'ROOT_ACCEPTANCE.json') == PIN['ID_ROOT'] and sha(IDREAD / 'RESULTS.json') == PIN['ID_RESULTS'] and sha(WFDCORE) == PIN['WFDCORE'], 'pins')
    spec = importlib.util.spec_from_file_location('original_wfd_n200_integrator_functions', WFDCORE)
    wfd = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = wfd
    spec.loader.exec_module(wfd)
    runs = load_runs()
    rows = [r['row'] for r in runs.values()]
    kww = [r for r in rows if r['sequence'] == 'KWW']
    wfd_rows = [r for r in rows if r['sequence'] == 'WFD']
    wkw_rows = [r for r in rows if r['sequence'] == 'WKW']
    need(len(kww) == 24 and len(wfd_rows) == 24 and len(wkw_rows) == 12, 'run_split')
    groups = {**fourcell(kww, runs, 'KWW', wfd), **fourcell(wfd_rows, runs, 'WFD', wfd)}
    wkw = homogeneous(wkw_rows, runs, 'WKW', wfd)
    tsv(HERE / 'MEMBER_VALUES.tsv', ['run_id', 'sequence', 'common_id', 'batch', 'target_state', 'partner_state', 'readout', 'value'],
        [[rid, r['row']['sequence'], r['row']['common_id'], r['row']['batch'], r['row']['target_state'], r['row']['partner_state'], k, v]
         for rid, r in sorted(runs.items()) for k, v in sorted(r['vals'].items())])
    tsv(HERE / 'COVERAGE.tsv', ['run_id', 'window/lag/start', 'time_pairs_with_opportunity', 'time_pairs', 'opportunity_records'],
        [[rid, k, c['time_pairs_with_opportunity'], c['time_pairs'], c['opportunity_records']] for rid, r in sorted(runs.items()) for k, c in sorted(r['cover'].items())])
    summ = [[g, k, kind, st['n_expected'], st['n_defined'], st['mean'], json.dumps(st['range']), json.dumps(st['values'])]
            for g, grp in sorted(groups.items()) for k, kinds in sorted(grp['summary'].items()) for kind, st in kinds.items()]
    summ += [[g, k, 'homogeneous_OFF_minus_A', st['n_expected'], st['n_defined'], st['mean'], json.dumps(st['range']), json.dumps(st['values'])]
             for g, grp in sorted(wkw.items()) for k, st in sorted(grp['summary'].items())]
    tsv(HERE / 'SUMMARY.tsv', ['group', 'readout', 'response', 'n_expected_boxes', 'n_defined_boxes', 'mean', 'range', 'values'], summ)
    render(HERE / 'RESULTS.md', groups, wkw, runs)
    out = dict(
        UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='G4_N200_OPPORTUNITY_NORMALISED_TRANSITIONS_COMPUTED_PENDING_ROOT',
        reading_note_sha256=sha(HERE / 'READING_NOTE.md'), code_sha256=sha(__file__),
        pinned_inputs={k: v for k, v in PIN.items()}, functions_reused=dict(wfd_integrator=['five_responses', 'statistics', 'subtract', 'KINDS']),
        runs={rid: dict(row=r['row'], sha256=r['sha256'], coverage=r['cover']) for rid, r in sorted(runs.items())},
        state_order=list(STATES), starts=list(STARTS),
        estimator='per run x window x lag: C_ij = window sum of per-pair counts; M_i = sum_j C_ij; p_ij = C_ij / M_i (None if M_i = 0); '
                  'single = site1_only + site2_only rows pooled; four-corner paired responses per common box, equal-box batch summaries',
        KWW_WFD_fourcell=groups, WKW_homogeneous=wkw,
        tables_sha256={n: sha(HERE / n) for n in ('MEMBER_VALUES.tsv', 'COVERAGE.tsv', 'SUMMARY.tsv', 'RESULTS.md')},
        checks=checks, post_hoc=True, new_MD=False, trajectory_read=False, sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN',
        continuous_rate=False, transition_probability_of_a_process=False, causal_decomposition=False)
    with open(HERE / 'RESULTS.json', 'x') as fh:
        json.dump(out, fh, ensure_ascii=False, allow_nan=False)
    print(json.dumps(dict(runs=len(runs), checks=checks, sha256=sha(HERE / 'RESULTS.json'))))


if __name__ == '__main__':
    main()
