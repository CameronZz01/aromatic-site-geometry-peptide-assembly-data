#!/usr/bin/env python3
"""Independently audit stored geometry statistics, not trajectories or NPZ arrays.

No registered geometry function is imported or called. Recomputes the four-window
arm gates, shared-support weights and conditional predictions from saved per-run
statistics. --self-test uses synthetic arithmetic and optionally an OLD C stand-in.
Formal usage: --gate DIR --collected DIR [--out NEW_JSON]. Without --out print JSON.
"""
import argparse
import copy
import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
READOUT = HERE.parent
CI = READOUT.parent
CONFIGS = ('AA-C', 'AA-F')
ARMS = ('near', 'far')
POPS = ('all_WFD_molecule_frames', 'hetero_contact_records')
WINDOWS = {'main': [10000.0, 299000.0], 'main_h1': [10000.0, 154400.0],
           'main_h2': [154500.0, 299000.0], 'main_shift300': [310000.0, 599000.0]}
FULL_WINDOWS = ('main', 'main_shift300')
EDGES = [round(0.30 + i * 0.05, 2) for i in range(25)]
N = 26
EPS = 1e-12
PINS = {
    'SCIENCE_LOCK.json': '5321f415f90b36066365876a942680af1963802abbe3eea05ff5612b1ddb7767',
    'READER_REGISTRATION.json': '9951531bb92902d40b888a65f5446722a613fad8d6a4f8adc96a607163cc74fa',
    'read_intervention.py': '41da22e57bf53b3e76c31515a0a24e13fc50e222000f888e55ab1bcc424fe5c6',
    'C_REFERENCE_CELLS.json': '7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7',
    'MANIFEST.sha256': 'ac8af01004ccc61b6aace7546c265abc6692f49803d1f62020772ce63df9e796',
    'RUNS.json': 'b19906540a3c3df33b25504fe6eb2224868ba2ac6a611b9fe434593e94cd2e41',
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def avg(values):
    return math.fsum(values) / len(values)


def compare_populations(groups):
    means = {c: avg([r['mean_nm'] for r in groups[c]]) for c in CONFIGS}
    hist = {c: [avg([r['histogram'][i] for r in groups[c]]) for i in range(N)] for c in CONFIGS}
    severe = {c: [r['severe_share'] for r in groups[c]] for c in CONFIGS}
    overlap = math.fsum(min(hist['AA-C'][i], hist['AA-F'][i]) for i in range(N))
    difference = means['AA-F'] - means['AA-C']
    maximum = max(x for c in CONFIGS for x in severe[c])
    return dict(mean_nm=means, mean_difference_nm=difference, overlap_coefficient=overlap,
                six_run_histogram=hist, severe_share_by_run=severe, largest_severe_share=maximum,
                criteria=dict(mean_difference=abs(difference) <= 0.02,
                              overlap=overlap >= 0.85, severe_every_run=maximum <= 0.01))


def support(cells_by_run):
    ids = sorted(cells_by_run)
    keep = [i for i in range(N) if all(cells_by_run[r][i] >= 200 for r in ids)]
    if not keep or any(sum(cells_by_run[r]) == 0 for r in ids):
        return dict(status='NOT_ESTIMABLE', cells=keep)
    totals = {r: sum(cells_by_run[r][i] for i in keep) for r in ids}
    labels = ['below 0.30' if i == 0 else '1.50 and above' if i == 25
              else '%.2f-%.2f' % (EDGES[i - 1], EDGES[i - 1] + 0.05) for i in keep]
    return dict(status='FIXED', cells=keep, cell_labels_nm=labels,
                weights=[avg([cells_by_run[r][i] / totals[r] for r in ids]) for i in keep],
                coverage={r: totals[r] / sum(cells_by_run[r]) for r in ids}, runs=len(ids))


def predict(counts, ref):
    keep = ref['supported_cells']
    denominator = sum(counts[i] for i in keep)
    if not sum(counts) or not denominator:
        return dict(status='NOT_ESTIMABLE')
    return dict(predicted_delta=math.fsum(counts[i] * ref['response'][i] for i in keep) / denominator,
                coverage=denominator / sum(counts))


class Audit:
    def __init__(self):
        self.count = 0
        self.failed = []
        self.max_abs_difference = 0.0

    def truth(self, label, condition):
        self.count += 1
        if not condition:
            self.failed.append(dict(item=label, reason='condition false'))

    def same(self, actual, expected, label):
        if isinstance(expected, dict):
            self.truth(label + '.keys', isinstance(actual, dict) and set(actual) == set(expected))
            if isinstance(actual, dict):
                for key, value in expected.items():
                    if key in actual:
                        self.same(actual[key], value, label + '.' + str(key))
        elif isinstance(expected, list):
            self.truth(label + '.length', isinstance(actual, list) and len(actual) == len(expected))
            if isinstance(actual, list):
                for i, (x, y) in enumerate(zip(actual, expected)):
                    self.same(x, y, label + '[' + str(i) + ']')
        elif isinstance(expected, float):
            finite = isinstance(actual, (int, float)) and not isinstance(actual, bool) and math.isfinite(actual) and math.isfinite(expected)
            gap = abs(actual - expected) if finite else math.inf
            self.max_abs_difference = max(self.max_abs_difference, gap)
            self.truth(label, finite and gap <= EPS * max(1.0, abs(expected)))
        else:
            self.truth(label, type(actual) is type(expected) and actual == expected)


def inspect(gate_dir, collected, contract, locks, standin=False):
    audit = Audit()
    gate_path, fixed_path = gate_dir / 'GEOMETRY_GATE.json', gate_dir / 'GEOMETRY_FIXED.json'
    g, fixed = read(gate_path), read(fixed_path)
    rows = read(contract)['runs']
    byid = {r['run_id']: r for r in rows}
    manifest = contract.parent.parent / 'MANIFEST.sha256'
    reference_path = READOUT / 'reference/C_REFERENCE_CELLS.json'
    reference = read(reference_path)
    science, registration = read(locks / 'SCIENCE_LOCK.json'), read(locks / 'READER_REGISTRATION.json')
    actual_hashes = {'GEOMETRY_GATE.json': sha(gate_path), 'GEOMETRY_FIXED.json': sha(fixed_path),
                     'SCIENCE_LOCK.json': sha(locks / 'SCIENCE_LOCK.json'),
                     'READER_REGISTRATION.json': sha(locks / 'READER_REGISTRATION.json'),
                     'read_intervention.py': sha(READOUT / 'read_intervention.py'),
                     'C_REFERENCE_CELLS.json': sha(reference_path),
                     'MANIFEST.sha256': sha(manifest), 'RUNS.json': sha(contract)}
    for key, pin in PINS.items():
        if not (standin and key in ('SCIENCE_LOCK.json', 'READER_REGISTRATION.json')):
            audit.same(actual_hashes[key], pin, 'pinned.' + key)
    audit.same(fixed['geometry_gate_sha256'], actual_hashes['GEOMETRY_GATE.json'], 'fixed.gate_digest')
    audit.same(g['program_sha256'], PINS['read_intervention.py'], 'gate.reader')
    audit.same(fixed['program_sha256'], PINS['read_intervention.py'], 'fixed.reader')
    lock_tuple = {'SCIENCE_LOCK.json': actual_hashes['SCIENCE_LOCK.json'],
                  'READER_REGISTRATION.json': actual_hashes['READER_REGISTRATION.json'],
                  'design_sha256': science['design_sha256'], 'package_manifest_sha256': actual_hashes['MANIFEST.sha256']}
    audit.same(g['locks'], lock_tuple, 'gate.locks')
    audit.same(fixed['locks'], lock_tuple, 'fixed.locks')
    audit.truth('locks.status_binding', science['status'] == 'FROZEN' and registration['status'] == 'FINAL'
                and registration['science_lock_sha256'] == actual_hashes['SCIENCE_LOCK.json']
                and registration['contract_sha256'] == actual_hashes['RUNS.json']
                and registration['package_manifest_sha256'] == actual_hashes['MANIFEST.sha256']
                and registration['design_sha256'] == science['design_sha256'])
    audit.truth('contract.in_manifest', [actual_hashes['RUNS.json'], 'contract/RUNS.json'] in [line.split() for line in manifest.read_text().splitlines()])
    audit.same(g['schema'], 'ci-geometry-gate-v1', 'schema')
    audit.same(g['direction_quantities_read'], False, 'no_direction')
    audit.same(g['windows_ps'], WINDOWS, 'windows')
    audit.same(g['histogram_edges_nm'], EDGES, 'edges')
    audit.same(g['target_nm'], {'near': [None, 0.60], 'far': [0.70, 0.95]}, 'targets')
    audit.same(g['thresholds'], dict(mean_difference_nm=0.02, overlap_coefficient=0.85, severe_share=0.01, beyond_target_by_nm=0.02), 'thresholds')
    audit.truth('exact_24_contract', len(rows) == len(byid) == 24 and
                sorted((r['configuration'], r['intervention'], r['batch'], r['packing_replica']) for r in rows)
                == sorted((c, a, b, p) for c in CONFIGS for a in ARMS for b in 'AB' for p in (1, 2, 3)))
    audit.same(g['planned_runs'], sorted(byid), 'planned_runs')
    audit.same(fixed['runs'], len(g['runs']), 'fixed.run_count')
    audit.same(fixed['not_read'], sorted(g['not_read']), 'fixed.absent')
    audit.truth('partition_runs', set(g['runs']).isdisjoint(g['not_read']) and set(g['runs']) | set(g['not_read']) == set(byid))
    receipt_hashes = {}
    for rid, rec in sorted(g['runs'].items()):
        row = byid[rid]
        for key, source in [('configuration', 'configuration'), ('arm', 'intervention'), ('parent_run_id', 'parent_run_id'), ('batch', 'batch'), ('packing', 'packing_replica')]:
            audit.same(rec[key], row[source], rid + '.identity.' + key)
        folder = collected / rid
        receipt_path, ident_path = folder / 'READ_TECHNICAL.json', folder / 'SCIENCE/IDENTITY.json'
        receipt, ident = read(receipt_path), read(ident_path)
        receipt_hashes[rid] = dict(technical_sha256=sha(receipt_path), identity_sha256=sha(ident_path), sites_sha256_recorded=rec['sites_sha256'])
        audit.truth(rid + '.receipt_identity', receipt['run_id'] == ident['run_id'] == rid
                    and receipt['status'] == 'PASS' and receipt['mode'] == 'full' and receipt['exit_code'] == 0
                    and ident['role'] == 'production' and ident['engineering_partial_window'] is False
                    and ident['species'] == row['species'] == ['WFD'] * 24 + ['WDF'] * 8)
        audit.truth(rid + '.array_digest_record_binding', rec['sites_sha256'] == receipt['outputs_sha256']['SCIENCE/SITE_FRAMES_100PS.npz']
                    == ident['arrays_sha256']['SITE_FRAMES_100PS.npz']
                    and receipt['outputs_sha256']['SCIENCE/IDENTITY.json'] == sha(ident_path))
        audit.truth(rid + '.registered_raw_reader', all(ident['reader_sha256'].get(k) == registration['reader_sha256'].get(k)
                    for k in ('read_hetaa.py', 'hetero_adapter.py', 'SOURCE_LOCK.json')))
        for win, bounds in WINDOWS.items():
            q = rec['windows'][win]
            times = round((bounds[1] - bounds[0]) / 100) + 1
            audit.same(q['time_points'], times, rid + '.' + win + '.time_points')
            cells = q['support']['records_by_WFD_distance_cell']
            audit.truth(rid + '.' + win + '.cell_counts', len(cells) == N and all(type(v) is int and v >= 0 for v in cells))
            audit.same(sum(cells), q['support']['hetero_contact_records'], rid + '.' + win + '.records')
            audit.same(q['support']['possible_pairs_times'], times * 24 * 8, rid + '.' + win + '.possible')
            audit.same(q['support']['contact_frequency'], sum(cells) / (times * 24 * 8), rid + '.' + win + '.frequency')
            for pop in POPS:
                p = q[pop]
                if p is None:
                    audit.truth(rid + '.' + win + '.' + pop + '.empty', pop == 'hetero_contact_records' and sum(cells) == 0)
                    continue
                expected_n = times * 24 if pop == 'all_WFD_molecule_frames' else sum(cells)
                audit.same(p['n'], expected_n, rid + '.' + win + '.' + pop + '.n')
                audit.truth(rid + '.' + win + '.' + pop + '.finite', len(p['histogram']) == N
                            and all(math.isfinite(v) and 0 <= v <= 1 for v in p['histogram'])
                            and math.isfinite(p['mean_nm']) and math.isfinite(p['sd_nm']) and p['sd_nm'] >= 0
                            and 0 <= p['severe_share'] <= 1 and 0 <= p['inside_share'] <= 1)
                audit.same(math.fsum(p['histogram']), 1.0, rid + '.' + win + '.' + pop + '.hist_sum')
                if pop == 'hetero_contact_records':
                    audit.same(p['histogram'], [x / expected_n for x in cells], rid + '.' + win + '.contact_hist')
    recalculated_arms = {}
    for arm in ARMS:
        ordered = {c: sorted([r for r in rows if r['configuration'] == c and r['intervention'] == arm], key=lambda r: (r['batch'], r['packing_replica'])) for c in CONFIGS}
        ids = [r['run_id'] for c in CONFIGS for r in ordered[c]]
        missing = [r for r in ids if r not in g['runs']]
        recalculated_arms[arm] = {}
        for win in WINDOWS:
            if missing:
                block = dict(verdict='PLAN_INCOMPLETE', missing_runs=missing)
            else:
                block = dict(run_order={c: [r['run_id'] for r in ordered[c]] for c in CONFIGS})
                for pop in POPS:
                    groups = {c: [g['runs'][r['run_id']]['windows'][win][pop] for r in ordered[c]] for c in CONFIGS}
                    empty = [r['run_id'] for c in CONFIGS for r, p in zip(ordered[c], groups[c]) if p is None]
                    block[pop] = dict(status='NOT_ESTIMABLE', runs_without_a_record=empty) if empty else compare_populations(groups)
                not_held = sorted(r for r in ids if g['runs'][r]['windows'][win]['all_WFD_molecule_frames']['severe_share'] > 0.01)
                block.update(target_held_every_run=not not_held, runs_not_holding_target=not_held)
                block['verdict'] = ('NOT_ESTIMABLE' if any('status' in block[p] for p in POPS) else
                                    'COMPARABLE' if all(all(block[p]['criteria'].values()) for p in POPS) else 'NOT_COMPARABLE')
            recalculated_arms[arm][win] = block
            audit.same(g['arms'][arm][win], block, 'arms.' + arm + '.' + win)
    dr = g['distance_resolved']
    audit.same(dr['reference_sha256'], actual_hashes['C_REFERENCE_CELLS.json'], 'reference_digest')
    audit.same(dr['min_cell_records'], 200, 'support_threshold')
    for arm in ARMS:
        ids = [r['run_id'] for c in CONFIGS for r in sorted(rows, key=lambda r: (r['batch'], r['packing_replica']))
               if r['configuration'] == c and r['intervention'] == arm]
        absent = [r for r in ids if r not in g['runs']]
        for win in FULL_WINDOWS:
            expected = dict(status='PLAN_INCOMPLETE', missing_runs=absent) if absent else support({r: g['runs'][r]['windows'][win]['support']['records_by_WFD_distance_cell'] for r in ids})
            audit.same(dr['plan'][arm][win], expected, 'support.' + arm + '.' + win)
    prediction_count = 0
    for rid, rec in sorted(g['runs'].items()):
        for win in FULL_WINDOWS:
            expected = predict(rec['windows'][win]['support']['records_by_WFD_distance_cell'], reference['configurations'][rec['configuration']][win])
            audit.same(dr['conditional_prediction'][rid][win], expected, 'prediction.' + rid + '.' + win)
            prediction_count += 1
    # Independently reproduce the old-parent leave-one-out numerical yardstick.
    for win in FULL_WINDOWS:
        for config in CONFIGS:
            parents = sorted(r for r, v in reference['runs'].items() if v['configuration'] == config)
            keep = reference['configurations'][config][win]['supported_cells']
            values = {r: reference['runs'][r]['windows'][win] for r in parents}
            residuals = []
            for rid in parents:
                q = values[rid]
                den = sum(q['n'][i] for i in keep)
                expected = math.fsum(q['n'][i] * avg([(values[o]['y_dual'][i] - values[o]['x_dual'][i]) / values[o]['n'][i]
                                    for o in parents if o != rid]) for i in keep) / den
                observed = sum(q['y_dual'][i] - q['x_dual'][i] for i in keep) / den
                residuals.append(observed - expected)
            target = dict(parents=parents, observed_minus_predicted=residuals, mean=avg(residuals), min=min(residuals), max=max(residuals))
            audit.same(dr['unrestrained_yardstick'][win][config], target, 'yardstick.' + win + '.' + config)
    return dict(schema='independent-stored-geometry-output-audit-v1',
                status=('TEST_ONLY_PASS' if standin else 'PASS_STORED_STATISTICS_TO_GATE') if not audit.failed else 'FAIL',
                checked_UTC=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
                scope='Stored per-run statistics to aggregate gates, shared-support weights, conditional predictions and receipt digest bindings; no trajectory/NPZ opened and no registered geometry function called.',
                sources=actual_hashes, raw_receipt_bindings=receipt_hashes, checker_sha256=sha(__file__),
                checks=audit.count, failed=audit.failed, maximum_numeric_difference=audit.max_abs_difference,
                recomputed_arm_windows=len(ARMS) * len(WINDOWS), recomputed_population_comparisons=16,
                conditional_predictions=prediction_count, reference_leave_one_out_values=24,
                verdicts={a: {w: b['verdict'] for w, b in blocks.items()} for a, blocks in recalculated_arms.items()},
                limitations=['Input per-run means, severe shares and molecular histograms are not independently reconstructed from arrays.',
                             'NPZ content hashes are compared as receipt strings, not recomputed from binary arrays.',
                             'Operational distance comparability is not conformational equivalence, scientific direction acceptance or causal mediation.'])


def self_test(standin):
    passed = []
    def ok(name, value):
        passed.append(bool(value)); print(('PASS ' if value else 'FAIL ') + name)
    p = dict(mean_nm=0.5, histogram=[1.0] + [0.0] * 25, severe_share=0.0)
    groups = {c: [copy.deepcopy(p) for _ in range(6)] for c in CONFIGS}
    groups['AA-F'][0]['mean_nm'] = 0.56
    z = compare_populations(groups)
    ok('equal-run means and exact overlap', abs(z['mean_difference_nm'] - 0.01) < 1e-12 and z['overlap_coefficient'] == 1.0)
    groups['AA-F'][3]['severe_share'] = 0.02
    ok('one bad run is not averaged away', compare_populations(groups)['criteria']['severe_every_run'] is False)
    for q in groups['AA-F']:
        q['histogram'] = [0.8, 0.2] + [0.0] * 24
    ok('histogram minimum overlap', abs(compare_populations(groups)['overlap_coefficient'] - 0.8) < 1e-12)
    cell = {'a': [600, 200, 100] + [0] * 23, 'b': [200, 800, 50] + [0] * 23}
    z = support(cell)
    ok('support uses minimum counts in each run', z['cells'] == [0, 1])
    ok('weights are average within-support run shares', abs(z['weights'][0] - 0.475) < 1e-12)
    ok('coverage differs from reference weight', abs(z['coverage']['a'] - 800/900) < 1e-12)
    ref = dict(supported_cells=[0, 1], response=[-0.2, 0.4] + [None] * 24)
    ok('conditional prediction weights realised records', abs(predict(cell['a'], ref)['predicted_delta'] + 0.05) < 1e-12)
    ok('zero opportunities have an explicit exit', predict([0] * N, ref) == {'status': 'NOT_ESTIMABLE'})
    audit = Audit(); audit.same(0.1, 0.2, 'deliberate mutation')
    ok('numeric mismatch detected', len(audit.failed) == 1)
    if standin:
        result = inspect(standin / 'geometry', standin / 'collected_TEST', CI / 'production/package/contract/RUNS.json', standin / 'locks_TEST', True)
        ok('OLD C stand-in full saved-statistics replay', not result['failed'])
        print(json.dumps({k: result[k] for k in ('status', 'checks', 'maximum_numeric_difference', 'conditional_predictions')}))
        for f in result['failed'][:12]: print(json.dumps(f))
    print('%d/%d' % (sum(passed), len(passed)))
    return all(passed)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gate', type=Path); p.add_argument('--collected', type=Path)
    p.add_argument('--contract', type=Path, default=CI / 'production/package/contract/RUNS.json')
    p.add_argument('--locks', type=Path, default=CI / 'production/locks')
    p.add_argument('--out', type=Path); p.add_argument('--self-test', action='store_true')
    p.add_argument('--standin', type=Path)
    a = p.parse_args()
    if a.self_test:
        return 0 if self_test(a.standin) else 1
    if a.standin or not a.gate or not a.collected:
        p.error('--gate and --collected required; --standin is only for --self-test')
    if a.out and a.out.exists():
        p.error('output exists; no overwrite')
    result = inspect(a.gate, a.collected, a.contract, a.locks)
    text = json.dumps(result, ensure_ascii=False, indent=2) + '\n'
    if a.out:
        with a.out.open('x', encoding='utf-8') as f: f.write(text)
        print(json.dumps({k: result[k] for k in ('status', 'checks', 'maximum_numeric_difference', 'conditional_predictions')}))
    else:
        print(text)
    return 0 if not result['failed'] else 1


if __name__ == '__main__':
    sys.exit(main())
