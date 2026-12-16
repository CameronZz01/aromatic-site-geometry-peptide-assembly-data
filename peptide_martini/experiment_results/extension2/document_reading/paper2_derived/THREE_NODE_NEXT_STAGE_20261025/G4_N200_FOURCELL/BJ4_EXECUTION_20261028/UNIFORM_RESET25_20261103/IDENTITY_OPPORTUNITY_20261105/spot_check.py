#!/usr/bin/env python3
"""Independent spot check (does not import normalize_transitions.py, nor the original WFD integration core).

Rebuilds the four states from the per-frame site contacts site_partner_presence in TARGET_EVENTS.npz, counts per time pair with Counter by index_old/index_new,
recomputes all counts, opportunity counts, proportions and coverage of the 60 runs, then recomputes the four-corner paired responses and the within-batch three-box means with explicit formulas, and compares them with the results item by item.
Once everything agrees, writes SPOT_CHECK.json and ROOT_ACCEPTANCE.json (exclusive write). Usage: python3 -B spot_check.py
"""
import collections
import csv
import datetime
import hashlib
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
D = HERE.parents[4]
STATES = ('none', 'site1_only', 'shared', 'site2_only')
LAGS = {'tau1000ps': 299, 'tau10000ps': 290}
WIN = {'primary': (500.0, 299500.0), 'late': (300500.0, 599500.0)}
TOL = 1e-12


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def recompute(npz):
    z = np.load(npz, allow_pickle=False)
    pres, ids = z['site_partner_presence'], z['partner_ids']
    s1, s2 = pres[:, 0, ids], pres[:, 1, ids]
    states = np.where(s1, np.where(s2, 2, 1), np.where(s2, 3, 0))
    t = z['time_ps']
    vals, cover = {}, {}
    for lag, npairs in LAGS.items():
        io, inew = z[lag + '__index_old'], z[lag + '__index_new']
        for win, (lo, hi) in WIN.items():
            pairs = [(a, b) for a, b in zip(io.tolist(), inew.tolist()) if t[a] >= lo and t[b] <= hi]
            assert len(pairs) == npairs
            cnt = collections.Counter()
            per_pair_start = []
            for a, b in pairs:
                cnt.update(zip(states[a].tolist(), states[b].tolist()))
                per_pair_start.append(collections.Counter(states[a].tolist()))
            rows = {s: ({j: cnt[(i, j)] for j in range(4)}, [c[i] for c in per_pair_start]) for i, s in enumerate(STATES)}
            rows['single'] = ({j: cnt[(1, j)] + cnt[(3, j)] for j in range(4)}, [c[1] + c[3] for c in per_pair_start])
            for s, (c, nt) in rows.items():
                m = sum(c.values())
                vals[f'{win}/{lag}/opportunity/{s}'] = m / npairs
                cover[f'{win}/{lag}/{s}'] = (sum(1 for x in nt if x > 0), npairs, m)
                for j, e in enumerate(STATES):
                    vals[f'{win}/{lag}/count/{s}->{e}'] = c[j] / npairs
                    vals[f'{win}/{lag}/proportion/{s}->{e}'] = c[j] / m if m else None
    return vals, cover


def diff(a, b):
    if a is None or b is None:
        assert a is None and b is None
        return 0.0
    return abs(a - b)


def main():
    res = json.loads((HERE / 'RESULTS.json').read_text())
    assert res['tables_sha256']['MEMBER_VALUES.tsv'] == sha(HERE / 'MEMBER_VALUES.tsv')
    member = collections.defaultdict(dict)
    with open(HERE / 'MEMBER_VALUES.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            member[r['run_id']][r['readout']] = None if r['value'] == '' else float(r['value'])
    coverage = {}
    with open(HERE / 'COVERAGE.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            coverage[(r['run_id'], r['window/lag/start'])] = (int(r['time_pairs_with_opportunity']), int(r['time_pairs']), int(r['opportunity_records']))
    idres = json.loads((HERE.parent / 'IDENTITY_READ_20261104/RESULTS.json').read_text())
    mine, n_run_values, max_run = {}, 0, 0.0
    for rid, info in sorted(res['runs'].items()):
        if rid in idres['runs']:
            npz = D / idres['runs'][rid]['paths']['identity'] / 'TARGET_EVENTS.npz'
        else:
            npz = (D / idres['wfd_sources'][rid]['path']).with_name('TARGET_EVENTS.npz')
        assert sha(npz) == info['sha256']['TARGET_EVENTS.npz']
        vals, cover = recompute(npz)
        mine[rid] = vals
        assert set(vals) == set(member[rid])
        for k, v in vals.items():
            max_run = max(max_run, diff(v, member[rid][k]))
            n_run_values += 1
        for k, c in cover.items():
            assert c == coverage[(rid, k)] and list(c) == [info['coverage'][k][x] for x in ('time_pairs_with_opportunity', 'time_pairs', 'opportunity_records')]
    kinds = ('target_OFF_minus_A_given_partners_A', 'target_OFF_minus_A_given_partners_OFF', 'partners_OFF_minus_A_given_target_A',
             'partners_OFF_minus_A_given_target_OFF', 'linear_difference_interaction')

    def sub(a, b):
        return None if a is None or b is None else a - b

    n_box, max_box, n_mean, max_mean = 0, 0.0, 0, 0.0
    for g, grp in res['KWW_WFD_fourcell'].items():
        box_vals = collections.defaultdict(lambda: collections.defaultdict(list))
        for box in grp['paired_common_box_responses']:
            m = box['member_run_ids']
            for k, kd in box['responses'].items():
                aa, oa, ao, oo = (mine[m[c]][k] for c in ('A/A', 'OFF/A', 'A/OFF', 'OFF/OFF'))
                ta, to = sub(oa, aa), sub(oo, ao)
                mine_r = dict(zip(kinds, (ta, to, sub(ao, aa), sub(oo, oa), sub(to, ta))))
                for kind in kinds:
                    max_box = max(max_box, diff(mine_r[kind], kd[kind]))
                    n_box += 1
                    box_vals[k][kind].append(mine_r[kind])
        for k, kd in grp['summary'].items():
            for kind in kinds:
                xs = box_vals[k][kind]
                mean = None if any(x is None for x in xs) else sum(xs) / len(xs)
                max_mean = max(max_mean, diff(mean, kd[kind]['mean']))
                n_mean += 1
    for g, grp in res['WKW_homogeneous'].items():
        for k, st in grp['summary'].items():
            xs = [sub(mine[b['member_run_ids']['OFF/OFF']][k], mine[b['member_run_ids']['A/A']][k]) for b in grp['boxes']]
            mean = None if any(x is None for x in xs) else sum(xs) / len(xs)
            max_mean = max(max_mean, diff(mean, st['mean']))
            n_mean += 1
    ok = max(max_run, max_box, max_mean) <= TOL
    spot = dict(UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(), status='PASS' if ok else 'FAIL',
                method='states rebuilt from site_partner_presence + partner_ids; Counter over index_old/index_new pairs; explicit five-response formulas',
                runs=len(mine), run_values=n_run_values, max_abs_run_value_difference=max_run,
                box_responses=n_box, max_abs_box_response_difference=max_box, group_means=n_mean, max_abs_group_mean_difference=max_mean,
                coverage_checked=len(coverage), tolerance=TOL, imports_production_code=False)
    with open(HERE / 'SPOT_CHECK.json', 'x') as fh:
        json.dump(spot, fh, ensure_ascii=False, indent=1)
    print(json.dumps(spot, ensure_ascii=False))
    if not ok:
        raise SystemExit('spot check failed')
    files = ('READING_NOTE.md', 'normalize_transitions.py', 'RESULTS.json', 'MEMBER_VALUES.tsv', 'COVERAGE.tsv', 'SUMMARY.tsv', 'RESULTS.md', 'spot_check.py', 'SPOT_CHECK.json')
    assert res['reading_note_sha256'] == sha(HERE / 'READING_NOTE.md') and res['code_sha256'] == sha(HERE / 'normalize_transitions.py')
    root = dict(UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                status='ROOT_ACCEPTED_G4_N200_OPPORTUNITY_NORMALISED_TRANSITIONS', accepted_by='Claude (ROOT, per author 2026-11-03 delegation)',
                scope='KWW 24 + WFD 24 four-cell runs and WKW 12 homogeneous runs; union 4x4 endpoint transitions normalised by start-state opportunity; '
                      'two windows x two lags; paired by common box; post hoc descriptive derivation',
                basis='author 2026-11-05 pasted step-4 assessment (not a verbatim ruling) + methods 18.55.1 requirement; reading note written before computation',
                root_checks=dict(production_checks=res['checks'], spot_check=spot),
                files_sha256={n: sha(HERE / n) for n in files},
                upstream=dict(identity_root='1a39fa0c7b82e716342cf5c8a2aee172b7adc5facb277e9120e386ab27f3bf27'),
                sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN', new_MD=False, trajectory_read=False,
                transition_probability_of_a_process=False, continuous_rate=False, causal_decomposition=False)
    with open(HERE / 'ROOT_ACCEPTANCE.json', 'x') as fh:
        json.dump(root, fh, ensure_ascii=False, indent=1)
    print('ROOT_ACCEPTANCE.json', sha(HERE / 'ROOT_ACCEPTANCE.json'))


if __name__ == '__main__':
    main()
