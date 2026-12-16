#!/usr/bin/env python3
"""Independent D1 recount from accepted JSON counts only; stdout is the audit JSON.

Does not import the production D1 program, planning scripts, trajectories or NPZ.
All reported scientific numbers are already part of the frozen D1 output.
Run: python3 ROOT_REVIEW_D1_20261124/verify_d1.py
"""
import hashlib
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
TASK = HERE.parent
CI = TASK.parent / 'CONF_INTERVENTION_WFDWDF_20261119'
FILES = {
    'resolved': CI / 'readout/READ_20261124/direction/DISTANCE_RESOLVED.json',
    'reference': CI / 'readout/reference/C_REFERENCE_CELLS.json',
    'output': TASK / 'RUN_D1_20261124/PREDICTOR_TABLE.json',
    'markdown': TASK / 'RUN_D1_20261124/PREDICTOR_TABLE.md',
    'fixed': TASK / 'ROOT_FIXED_D1_20261124.json',
    'program': TASK / 'd1_predictor_table_v0.2.py',
    'definition': TASK / 'DEFINITION_ROOT_v0.2_2026-11-24.md',
    'candidate': TASK / 'DEFINITION_candidate_v0.1_2026-11-24.md',
}
PINS = {
    'resolved': '1aa0d6c73cc0e36839e8ea7ce3954fde3a8853d1a6f74abb3056e1eb5b0770c8',
    'reference': '7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7',
}
STARTS = [f'{batch}__p{p}' for batch in ('A', 'B') for p in (1, 2, 3)]
WINDOWS = ['main', 'main_shift300']
CONFIGS = ['AA-C', 'AA-F']
ARMS = ['near', 'far']
METHODS = ['parent_value', 'six_parent_mean', 'layer_mean', 'registered']
TARGETS = ['on_support', 'all_records']
LAYERS = {'near': list(range(7)), 'far': list(range(9, 14))}
TOL = 2e-12


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def average(v):
    return math.fsum(v) / len(v)


def delta(counts, indices):
    denominator = sum(counts['n'][i] for i in indices)
    assert denominator > 0
    numerator = sum(counts['y_dual'][i] - counts['x_dual'][i] for i in indices)
    return numerator / denominator


def describe(v, root_mean_square=True):
    result = {'values': list(v), 'mean': average(v), 'min': min(v), 'max': max(v)}
    if root_mean_square:
        result['rmse'] = math.sqrt(average([x ** 2 for x in v]))
    return result


def verify():
    audit = {'schema': 'root-independent-d1-recount-v1', 'status': 'RUNNING',
             'scope': 'all D1 numerical fields, source identity, Markdown numbers and context links; no raw arrays',
             'independence': 'separate code; no import or execution of D1/planning scripts; predictions rederived from parent cell counts',
             'tolerance_absolute': TOL, 'numeric_comparisons': 0, 'structural_checks': 0,
             'max_absolute_difference': 0.0, 'failures': [],
             'sha256': {name: digest(path) for name, path in FILES.items()},
             'verifier_sha256': digest(Path(__file__)), 'summary': []}

    def check(condition, label):
        audit['structural_checks'] += 1
        if not condition:
            audit['failures'].append(label)

    def compare(actual, expected, label):
        if isinstance(expected, dict):
            check(isinstance(actual, dict) and set(actual) == set(expected), label + ': keys')
            if isinstance(actual, dict):
                for k, v in expected.items():
                    if k in actual:
                        compare(actual[k], v, label + '.' + str(k))
        elif isinstance(expected, list):
            check(isinstance(actual, list) and len(actual) == len(expected), label + ': length')
            if isinstance(actual, list):
                for i, (a, e) in enumerate(zip(actual, expected)):
                    compare(a, e, label + '[' + str(i) + ']')
        elif isinstance(expected, (int, float)) and not isinstance(expected, bool):
            audit['numeric_comparisons'] += 1
            valid = isinstance(actual, (int, float)) and not isinstance(actual, bool) and math.isfinite(actual)
            error = abs(actual - expected) if valid else math.inf
            audit['max_absolute_difference'] = max(audit['max_absolute_difference'], error)
            if not valid or error > TOL:
                audit['failures'].append({'field': label, 'actual': actual, 'expected': expected})
        else:
            check(actual == expected, label)

    source = {k: json.loads(FILES[k].read_text()) for k in ('resolved', 'reference', 'output', 'fixed')}
    d, ref, actual, fixed = (source[k] for k in ('resolved', 'reference', 'output', 'fixed'))
    for name, pin in PINS.items():
        check(audit['sha256'][name] == pin, name + ': accepted SHA-256')
    compare(actual['inputs_sha256'], PINS, 'inputs_sha256')
    check(d['reference_sha256'] == PINS['reference'], 'resolved reference identity')
    for key, filekey in [('program_sha256', 'program'), ('definition_sha256', 'definition'),
                         ('candidate_definition_sha256', 'candidate')]:
        check(actual[key] == audit['sha256'][filekey] == fixed[key], key + ': output/fixed/file identity')
    check(actual['fixed_record_sha256'] == audit['sha256']['fixed'], 'fixed record identity')
    for key, value in {'schema': 'root-fixed-state-transfer-v1', 'status': 'FIXED',
                       'fixed_by': 'ROOT', 'deliverable': 'D1'}.items():
        check(fixed.get(key) == value, 'fixed.' + key)
    compare(actual['starts'], STARTS, 'starts')
    compare(actual['designed_window_cells'], LAYERS, 'designed_window_cells')
    compare(ref['edges_nm'], [0.30 + i / 20 for i in range(25)], 'reference edges')
    check(ref['min_cell_records'] == 200, 'reference support threshold')
    check(actual['error_convention'] == 'observed minus predicted', 'error convention')
    expected_windows = {}
    for window in WINDOWS:
        groups = {}
        for configuration in CONFIGS:
            tag = configuration.replace('-', '_')
            parents = [ref['runs'][f'hetaa__X24Y08__{tag}__N32__HIGH__{s}']['windows'][window] for s in STARTS]
            support = [cell for cell in range(26) if all(parent['n'][cell] >= 200 for parent in parents)]
            frozen = ref['configurations'][configuration][window]
            compare(frozen['supported_cells'], support, f'{window}.{configuration}.reference_support')
            responses = {cell: average([delta(p, [cell]) for p in parents]) for cell in support}
            for cell, value in responses.items():
                compare(frozen['response'][cell], value, f'{window}.{configuration}.reference_response[{cell}]')
            parent_values = [delta(p, range(26)) for p in parents]
            compare([p['delta_prime'] for p in parents], parent_values, f'{window}.{configuration}.parent_delta')
            groups[configuration] = {}
            for arm in ARMS:
                ids = [f'ciaa__X24Y08__{tag}__{arm.upper()}__{s}' for s in STARTS]
                counts = [d['by_run'][rid][window] for rid in ids]
                total = [sum(row['n']) for row in counts]
                supported = [sum(row['n'][cell] for cell in support) for row in counts]
                observed = {'on_support': [delta(row, support) for row in counts],
                            'all_records': [delta(row, range(26)) for row in counts]}
                predicted = {'parent_value': parent_values,
                             'six_parent_mean': [average(parent_values)] * 6,
                             'layer_mean': [average([delta(p, LAYERS[arm]) for p in parents])] * 6,
                             'registered': [math.fsum(row['n'][cell] * responses[cell] for cell in support) / n
                                            for row, n in zip(counts, supported)]}
                coverage = [n / nall for n, nall in zip(supported, total)]
                for i, rid in enumerate(ids):
                    frozen_pred = d['conditional_prediction'][window]['by_run'][rid]
                    compare(frozen_pred['reference_support_cells'], support, f'{window}.{rid}.source_support')
                    for key, value in [('predicted', predicted['registered'][i]),
                                       ('observed_on_the_same_cells', observed['on_support'][i]),
                                       ('observed_all_records', observed['all_records'][i]),
                                       ('coverage', coverage[i])]:
                        compare(frozen_pred[key], value, f'{window}.{rid}.source_{key}')
                group = {'run_ids': ids, 'reference_support_cells': support, 'coverage': coverage,
                         'record_counts': {'on_support': describe(supported, False), 'all_records': describe(total, False)},
                         'target': {k: describe(v) for k, v in observed.items()},
                         'predictors': {k: describe(v) for k, v in predicted.items()},
                         'errors': {target: {method: describe([obs - pred for obs, pred in zip(observed[target], predicted[method])])
                                             for method in METHODS} for target in TARGETS}}
                groups[configuration][arm] = group
                audit['summary'].append({'window': window, 'configuration': configuration, 'arm': arm,
                                         'target_mean': {k: group['target'][k]['mean'] for k in TARGETS},
                                         'predicted_mean': {k: group['predictors'][k]['mean'] for k in METHODS},
                                         'error_rmse': {t: {k: group['errors'][t][k]['rmse'] for k in METHODS} for t in TARGETS},
                                         'coverage_range': [min(coverage), max(coverage)]})
        contrasts = {}
        for configuration in CONFIGS:
            near, far = (groups[configuration][arm] for arm in ARMS)
            contrasts[configuration] = {t: describe([a - b for a, b in zip(near['target'][t]['values'], far['target'][t]['values'])]) for t in TARGETS}
            contrasts[configuration]['predictors'] = {k: describe([a - b for a, b in zip(near['predictors'][k]['values'], far['predictors'][k]['values'])]) for k in METHODS}
        gaps = {arm: {'target': {t: groups['AA-F'][arm]['target'][t]['mean'] - groups['AA-C'][arm]['target'][t]['mean'] for t in TARGETS},
                      'predictors': {k: groups['AA-F'][arm]['predictors'][k]['mean'] - groups['AA-C'][arm]['predictors'][k]['mean'] for k in METHODS}} for arm in ARMS}
        expected_windows[window] = {'groups': groups, 'near_minus_far': contrasts, 'configuration_difference': gaps}
    compare(actual['windows'], expected_windows, 'windows')

    markdown = FILES['markdown'].read_text()
    table_rows = [line for line in markdown.splitlines() if line.startswith('| AA-')]
    expected_rows = []
    for window in WINDOWS:
        for target in TARGETS:
            for configuration in CONFIGS:
                for arm in ARMS:
                    g = expected_windows[window]['groups'][configuration][arm]
                    values = [configuration, arm, f"{g['target'][target]['mean']:+.4f}"]
                    for method in METHODS:
                        values.append(f"{g['predictors'][method]['mean']:+.4f}/{g['errors'][target][method]['mean']:+.4f}/{g['errors'][target][method]['rmse']:.4f}")
                    values.append(f"{min(g['coverage']):.3f}–{max(g['coverage']):.3f}")
                    a, b = g['record_counts']['on_support'], g['record_counts']['all_records']
                    values.append(f"{a['min']}–{a['max']}/{b['min']}–{b['max']}")
                    expected_rows.append('| ' + ' | '.join(values) + ' |')
    compare(table_rows, expected_rows, 'Markdown table rows')
    contrast_lines = [line for line in markdown.splitlines() if line.startswith('- ')]
    expected_contrast_values = []
    for window in WINDOWS:
        for configuration in CONFIGS:
            row = expected_windows[window]['near_minus_far'][configuration]
            expected_contrast_values.append([f"{row[t]['mean']:+.4f}" for t in TARGETS] + [f"{row['predictors'][k]['mean']:+.4f}" for k in METHODS])
        for arm in ARMS:
            row = expected_windows[window]['configuration_difference'][arm]
            expected_contrast_values.append([f"{row['target'][t]:+.4f}" for t in TARGETS] + [f"{row['predictors'][k]:+.4f}" for k in METHODS])
    compare([re.findall(r'[+-]\d+\.\d{4}', line) for line in contrast_lines], expected_contrast_values, 'Markdown contrast numbers')
    for link in re.findall(r'\]\(([^)]+)\)', markdown):
        check((FILES['markdown'].parent / link).is_file(), 'Markdown link: ' + link)
    check('not a common-support comparison' in markdown and 'not a confirmatory test of a frozen design' in markdown, 'Markdown scope boundaries')
    audit['status'] = 'PASS' if not audit['failures'] else 'FAIL'
    return audit


if __name__ == '__main__':
    result = verify()
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    raise SystemExit(0 if result['status'] == 'PASS' else 1)
