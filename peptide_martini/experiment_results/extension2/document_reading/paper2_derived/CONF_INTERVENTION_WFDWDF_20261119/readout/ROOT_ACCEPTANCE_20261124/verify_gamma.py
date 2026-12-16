#!/usr/bin/env python3
"""Independent report-only Gamma arithmetic check; no arrays or registered imports.

  python -I -B verify_gamma.py --direction DIR --gamma DIR --out NEWDIR
  python -I -B verify_gamma.py --self-test [--out NEWDIR]

Uses formal VALUES.json, paired by the frozen contract, then compares GAMMA.json.
Checks primary, shifted and two half windows: tau, Gamma, Welch interval, batch
means and Gamma = G_near - G_far. Does not audit prediction/support or WDF-distance
companions, recompute geometry, change labels, or assess scientific significance.
"""
import argparse
import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import stats

sys.dont_write_bytecode = True
CONF = Path(__file__).resolve().parents[2]
CONTRACT = CONF / 'production/package/contract/RUNS.json'
CONTRACT_SHA = 'b19906540a3c3df33b25504fe6eb2224868ba2ac6a611b9fe434593e94cd2e41'
LOCKS = {'SCIENCE_LOCK.json': '5321f415f90b36066365876a942680af1963802abbe3eea05ff5612b1ddb7767',
         'READER_REGISTRATION.json': '9951531bb92902d40b888a65f5446722a613fad8d6a4f8adc96a607163cc74fa'}
CONFIGS, ARMS = ('AA-C', 'AA-F'), ('near', 'far')
STARTS = tuple((b, p) for b in 'AB' for p in (1, 2, 3))
WINDOWS = ('main', 'main_shift300', 'main_h1', 'main_h2')
TOL = 5e-12


class Rejected(Exception):
    pass


def req(ok, why):
    if not ok:
        raise Rejected(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def finite_six(values):
    req(isinstance(values, (list, tuple)) and len(values) == 6, 'exactly six run values required')
    req(all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in values), 'six finite scalar run values required')
    return [float(v) for v in values]


def welch(f, c):
    f, c = finite_six(f), finite_six(c)
    mf, mc = sum(f) / 6, sum(c) / 6
    vf = sum((v - mf) ** 2 for v in f) / 5 / 6
    vc = sum((v - mc) ** 2 for v in c) / 5 / 6
    delta = mf - mc
    if vf + vc == 0:
        return dict(value=delta, lo=None, hi=None, df=None, se=0., degenerate=True)
    df, se = (vf + vc) ** 2 / (vf ** 2 / 5 + vc ** 2 / 5), math.sqrt(vf + vc)
    width = float(stats.t.isf(.025, df)) * se
    return dict(value=delta, lo=delta - width, hi=delta + width, df=df, se=se, degenerate=False)


def arrange(contract, values):
    req(values.get('schema') == 'ci-values-v1', 'VALUES schema differs')
    rows = {r['run_id']: r for r in contract['runs']}
    req(len(rows) == len(contract['runs']) == 24, 'contract must list 24 unique runs')
    cells = {(r['configuration'], r['intervention'], r['batch'], r['packing_replica']): rid for rid, r in rows.items()}
    req(set(cells) == {(c, a, b, p) for c in CONFIGS for a in ARMS for b, p in STARTS}, 'contract start grid differs')
    for c in CONFIGS:
        for b, p in STARTS:
            req(rows[cells[(c, 'near', b, p)]]['parent_run_id'] == rows[cells[(c, 'far', b, p)]]['parent_run_id'], 'near/far parent pairing differs')
    found = {}
    for r in values['runs']:
        rid = r['run_id']
        req(rid in rows and rid not in found, 'foreign/duplicate VALUES run')
        row = rows[rid]
        req((r['configuration'], r['arm'], r['batch'], r['packing'], r['parent_run_id']) ==
            (row['configuration'], row['intervention'], row['batch'], row['packing_replica'], row['parent_run_id']), 'VALUES identity differs: ' + rid)
        found[rid] = r
    return cells, found


def independent_window(cells, found, window):
    cols, missing = {}, []
    for c in CONFIGS:
        for a in ARMS:
            vals = []
            for b, p in STARTS:
                rid = cells[(c, a, b, p)]
                w = found.get(rid, {}).get('windows', {}).get(window)
                if w is None or w.get('status') != 'REPORTABLE':
                    missing.append(rid)
                else:
                    v = w.get('delta_prime')
                    req(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v), 'nonfinite REPORTABLE delta: ' + rid)
                    vals.append(float(v))
            cols[(c, a)] = vals
    if missing:
        return {'status': 'PLAN_INCOMPLETE'}, sorted(set(missing)), None
    tau = {c: [n - f for n, f in zip(cols[(c, 'near')], cols[(c, 'far')])] for c in CONFIGS}
    gamma = welch(tau['AA-F'], tau['AA-C'])
    arms = {a: welch(cols[('AA-F', a)], cols[('AA-C', a)]) for a in ARMS}
    identity = arms['near']['value'] - arms['far']['value']
    req(abs(gamma['value'] - identity) <= TOL, 'Gamma/G-near-minus-G-far identity failed')
    result = dict(status='NOT_EVALUABLE_DEGENERATE_VARIANCE' if gamma['degenerate'] else 'REPORTED',
                  Gamma=gamma, tau=tau, tau_mean={c: sum(tau[c]) / 6 for c in CONFIGS},
                  by_batch={b: {'tau_mean': {c: sum(tau[c][s:s + 3]) / 3 for c in CONFIGS},
                                'Gamma': sum(tau['AA-F'][s:s + 3]) / 3 - sum(tau['AA-C'][s:s + 3]) / 3}
                            for b, s in (('A', 0), ('B', 3))})
    if window in ('main', 'main_shift300'):
        result['G_arm'] = arms
    return result, [], identity


def compare(actual, expected, path, differences, errors):
    if isinstance(expected, dict):
        if not isinstance(actual, dict):
            differences.append({'path': path, 'reason': 'not an object'})
            return
        for key, value in expected.items():
            if key not in actual:
                differences.append({'path': path + '/' + key, 'reason': 'missing field'})
            else:
                compare(actual[key], value, path + '/' + key, differences, errors)
    elif isinstance(expected, list):
        if not isinstance(actual, list) or len(actual) != len(expected):
            differences.append({'path': path, 'reason': 'list length differs'})
        else:
            for i, value in enumerate(expected):
                compare(actual[i], value, path + '/' + str(i), differences, errors)
    elif isinstance(expected, (float, int)) and not isinstance(expected, bool):
        valid = isinstance(actual, (float, int)) and not isinstance(actual, bool) and math.isfinite(actual)
        error = abs(actual - expected) if valid else math.inf
        errors.append(error)
        if error > TOL:
            differences.append({'path': path, 'reported': actual, 'independent': expected})
    elif actual != expected:
        differences.append({'path': path, 'reported': actual, 'independent': expected})


def verify(direction, gamma_dir):
    req(sha(CONTRACT) == CONTRACT_SHA, 'contract hash differs')
    paths = {name: direction / name for name in ('VALUES.json', 'RESULTS.json')}
    paths['GAMMA.json'] = gamma_dir / 'GAMMA.json'
    values, result, gamma = (load(paths[name]) for name in ('VALUES.json', 'RESULTS.json', 'GAMMA.json'))
    source = gamma['source']['sha256']
    req(gamma.get('status') == 'REPORT_ONLY_NO_LABEL', 'not formal report-only Gamma output')
    for name in ('VALUES.json', 'RESULTS.json'):
        req(source.get(name) == sha(paths[name]), 'Gamma source digest differs: ' + name)
    for name, digest in LOCKS.items():
        req(sha(CONF / 'production/locks' / name) == digest == source.get(name) == result['inputs']['locks'].get(name), 'formal frozen lock binding differs: ' + name)
    req(source.get('GEOMETRY_GATE.json') == result['inputs']['geometry_gate_sha256'], 'geometry source digest differs')
    req(gamma['source']['start_order'] == result['start_order'] == ['%s p%d' % s for s in STARTS], 'formal start order differs')
    cells, found = arrange(load(CONTRACT), values)
    diffs, errors, computed = [], [], {}
    for win in WINDOWS:
        expected, missing, identity = independent_window(cells, found, win)
        published = gamma['gamma']['primary' if win == 'main' else 'horizon_check'] if win in ('main', 'main_shift300') else gamma['gamma']['half_windows'][win]
        compare(published, expected, win, diffs, errors)
        compare(published.get('window'), win, win + '/window', diffs, errors)
        if missing and any(k in published for k in ('Gamma', 'tau', 'G_arm')):
            diffs.append({'path': win, 'reason': 'incomplete plan unexpectedly has numerical estimate'})
        computed[win] = dict(expected, missing_or_unreportable=missing, independently_computed_G_near_minus_G_far=identity)
    return dict(status='PASS_SCOPED' if not diffs else 'FAIL', UTC=datetime.now(timezone.utc).isoformat(),
                script_sha256=sha(__file__), source_sha256={name: sha(p) for name, p in paths.items()}, contract_sha256=CONTRACT_SHA,
                windows_checked=4, numerical_comparisons=len(errors), maximum_absolute_difference=max(errors, default=0.),
                differences=diffs, independent=computed, arrays_opened=0,
                not_checked=['VALUES raw-count reconstruction (separate recount_ci.py)', 'geometry verdict correctness',
                             'conditional-prediction/WDF companions', 'scientific interpretation or statistical adequacy'])


def self_test():
    tests = []
    def ok(name, cond):
        req(bool(cond), 'self-test: ' + name)
        tests.append(name)
    def rejects(fn):
        try:
            fn()
            return False
        except Rejected:
            return True
    rows, vrows = [], []
    for c in CONFIGS:
        for a in ARMS:
            for k, (b, p) in enumerate(STARTS):
                rid = '%s_%s_%s_%s' % (c, a, b, p)
                parent = '%s_%s_%s' % (c, b, p)
                rows.append(dict(run_id=rid, configuration=c, intervention=a, batch=b, packing_replica=p, parent_run_id=parent))
                d = .01 * (k + 1) + (.005 * k * k if c == 'AA-F' else 0) + (-.1 if a == 'near' else .1) * (1 + .03 * k)
                if c == 'AA-F' and a == 'near':
                    d -= .02 * (k + 1)
                vrows.append(dict(run_id=rid, configuration=c, arm=a, batch=b, packing=p, parent_run_id=parent,
                                  windows={w: dict(status='REPORTABLE', delta_prime=d + wi * .001 * k) for wi, w in enumerate(WINDOWS)}))
    contract, values = {'runs': rows}, {'schema': 'ci-values-v1', 'runs': vrows}
    order, found = arrange(contract, values)
    r, missing, identity = independent_window(order, found, 'main')
    f, c = r['tau']['AA-F'], r['tau']['AA-C']
    test = stats.ttest_ind(f, c, equal_var=False)
    interval = test.confidence_interval(.95)
    ok('Welch interval independently agrees with SciPy ttest_ind', abs(interval.low - r['Gamma']['lo']) < TOL and abs(interval.high - r['Gamma']['hi']) < TOL and abs(test.df - r['Gamma']['df']) < TOL)
    ok('Gamma equals G-near minus G-far', not missing and abs(r['Gamma']['value'] - identity) < TOL)
    ok('batch means average to all-six Gamma', abs((r['by_batch']['A']['Gamma'] + r['by_batch']['B']['Gamma']) / 2 - r['Gamma']['value']) < TOL)
    order2, found2 = arrange(contract, dict(values, runs=list(reversed(vrows))))
    ok('file order does not change pairing', independent_window(order2, found2, 'main')[0] == r)
    changed = json.loads(json.dumps(values))
    for row in changed['runs']:
        shift = .03 * row['packing'] * (1 if row['batch'] == 'A' else -1)
        for w in row['windows'].values():
            w['delta_prime'] += shift
    order2, found2 = arrange(contract, changed)
    rr = independent_window(order2, found2, 'main')[0]
    ok('within-start common arm shifts cancel', abs(rr['Gamma']['value'] - r['Gamma']['value']) < TOL and abs(rr['Gamma']['lo'] - r['Gamma']['lo']) < TOL)
    ok('swapping configurations reverses estimate and bounds', abs(welch(c, f)['value'] + r['Gamma']['value']) < TOL and abs(welch(c, f)['lo'] + r['Gamma']['hi']) < TOL)
    ok('constant groups retain undefined interval exit', welch([.125] * 6, [-.125] * 6)['degenerate'] and welch([.125] * 6, [-.125] * 6)['lo'] is None)
    ok('one missing run gives no reduced-n Gamma', independent_window(order, {k: v for k, v in found.items() if k != vrows[0]['run_id']}, 'main')[0] == {'status': 'PLAN_INCOMPLETE'})
    changed = json.loads(json.dumps(values)); changed['runs'][0]['windows']['main']['status'] = 'LOW_CONTACT_OPPORTUNITY'
    o, f2 = arrange(contract, changed)
    ok('low-opportunity run makes that window incomplete', independent_window(o, f2, 'main')[0] == {'status': 'PLAN_INCOMPLETE'})
    ok('other windows not invalidated by low main support', independent_window(o, f2, 'main_h1')[0]['status'] == 'REPORTED')
    changed = json.loads(json.dumps(values)); changed['runs'][0]['windows'].pop('main_h2')
    o, f2 = arrange(contract, changed)
    ok('missing half-window has explicit no-estimate exit', independent_window(o, f2, 'main_h2')[0] == {'status': 'PLAN_INCOMPLETE'})
    ok('nonfinite or wrong-length vectors refused', rejects(lambda: welch([0., 1., 2., 3., 4., math.nan], c)) and rejects(lambda: welch(f[:5], c)))
    changed = json.loads(json.dumps(values)); changed['runs'][0]['parent_run_id'] = 'foreign'
    ok('wrong parent identity refused', rejects(lambda: arrange(contract, changed)))
    ok('duplicate run refused', rejects(lambda: arrange(contract, dict(values, runs=vrows + [vrows[0]]))))
    diffs, errors = [], []
    compare(dict(r, Gamma=dict(r['Gamma'], value=r['Gamma']['value'] + .01)), r, 'test', diffs, errors)
    ok('changed Gamma is detected', len(diffs) == 1 and diffs[0]['path'] == 'test/Gamma/value')
    ok('four-window outputs computed independently', all(independent_window(order, found, w)[0]['status'] == 'REPORTED' for w in WINDOWS))
    return dict(status='PASS_SYNTHETIC_ONLY', passed=len(tests), tests=tests, arrays_opened=0, real_direction_files_opened=0, script_sha256=sha(__file__))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('direction', 'gamma', 'out'):
        p.add_argument('--' + name, type=Path)
    p.add_argument('--self-test', action='store_true')
    a = p.parse_args(argv)
    try:
        if a.out:
            req(not a.out.exists(), 'output exists; no overwrite')
        if a.self_test:
            result, filename = self_test(), 'SELF_TEST_GAMMA.json'
        else:
            req(a.direction is not None and a.gamma is not None and a.out is not None, 'direction/gamma/out required')
            result, filename = verify(a.direction, a.gamma), 'GAMMA_RECOUNT.json'
        if a.out:
            a.out.mkdir(parents=True, exist_ok=False)
            (a.out / filename).write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
        print(json.dumps({k: v for k, v in result.items() if k not in ('independent',)}, ensure_ascii=False, indent=2, allow_nan=False))
        return 0 if result['status'].startswith('PASS') else 1
    except (Rejected, KeyError, OSError, ValueError) as exc:
        print(json.dumps({'status': 'REFUSED', 'reason': str(exc)}, ensure_ascii=False))
        return 3


if __name__ == '__main__':
    raise SystemExit(main())
