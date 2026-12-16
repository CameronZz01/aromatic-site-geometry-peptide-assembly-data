#!/usr/bin/env python3
"""Thin E9 integration: existing run readouts -> method 18.30 arithmetic.

No trajectory reading, scheduling, new statistical qualification or ROOT acceptance.
Incomplete collection prints WAIT and does not write scientific output.
"""
import argparse
import ast
import copy
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOW = HERE.parents[1] / 'SMALLBOX_CG32_20261017/SCIENCE_READ_20261018'
LOW_PINS = {
    'audit_and_tables.py': '54c92113adccff31680d1ae2fea5f6ad94192c5a959494e95c5b6f71b8433f0a',
    'SCIENCE_TABLES.json': 'e4914120e6a1230a28497784b61fa602ea3757f850cc6f9fc7e268dd3a32f224',
    'ROOT_COMPLETE36_SCIENCE_ACCEPTANCE.json': 'd575fa3162410ce11703a9df76fb56d34457740f046c00b9fcf1f0a7a34fb7b5',
}
CONFIGS = ('M3-A', 'M3-OFF')
SEQUENCES = ('KWW', 'WKW')
BATCHES = ('A', 'B')
WINDOWS = ('primary', 'late')
EXPECTED = {f'{c}_{s}_{b}{i}' for c in CONFIGS for s in SEQUENCES for b in BATCHES for i in (1, 2, 3)}
SCOPES = {'low': 'G4_N32_LOW', 'high': 'E9'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    return json.loads(path.read_text())


def accepted_arithmetic(low=LOW):
    """Load only original avg/separation/KEYS, without running its array audit."""
    for name, expected in LOW_PINS.items():
        require(digest(low / name) == expected, 'accepted_low_source_changed:' + name)
    tree = ast.parse((low / 'audit_and_tables.py').read_text())
    selected = [n for n in tree.body if
                (isinstance(n, ast.FunctionDef) and n.name in ('avg', 'separation')) or
                (isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'KEYS' for t in n.targets))]
    require(len(selected) == 3, 'accepted_arithmetic_definition_missing')
    namespace = {'math': math}
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(low / 'audit_and_tables.py'), 'exec'), namespace)
    return namespace['avg'], namespace['separation'], namespace['KEYS']


def stat(values, avg):
    # Preserve the three-run denominator: undefined O is not zero or silently dropped.
    require(len(values) == 3, 'exact_three_run_values')
    defined = all(x is not None and math.isfinite(x) for x in values)
    return {'values': values, 'mean': avg(values) if defined else None,
            'min': min(values) if defined else None, 'max': max(values) if defined else None}


def difference(a, b, separation=None):
    defined = a['mean'] is not None and b['mean'] is not None
    out = {'difference': a['mean'] - b['mean'] if defined else None,
           'arithmetic_envelope': [a['min'] - b['max'], a['max'] - b['min']] if defined else None}
    if separation is not None:
        out['descriptive_state'] = separation(a['values'], b['values']) if defined else 'UNDEFINED_READOUT'
    return out


def subtract(a, b):
    defined = a['difference'] is not None and b['difference'] is not None
    return {'difference': a['difference'] - b['difference'] if defined else None,
            'arithmetic_envelope': [a['arithmetic_envelope'][0] - b['arithmetic_envelope'][1],
                                    a['arithmetic_envelope'][1] - b['arithmetic_envelope'][0]] if defined else None}


def qualified(condition, rid):
    return SCOPES[condition] + '::' + rid


def collect_high(here, keys, avg):
    root = here / 'COLLECTED/remote'
    paths = {p.parent.name: p for p in (root / 'science').glob('*/RESULT.json')}
    require(not (set(paths) - EXPECTED), 'unexpected_high_identity')
    if set(paths) != EXPECTED:
        return {'status': 'WAIT', 'scope': 'E9', 'present': len(paths),
                'missing_global_run_ids': [qualified('high', r) for r in sorted(EXPECTED - set(paths))]}, None
    local = read(here / 'COLLECTED/LOCAL_STATUS.json')
    transport = {x['global_run_id']: x for x in local.get('transport_checks', [])}
    if set(transport) != {qualified('high', r) for r in EXPECTED}:
        return {'status': 'WAIT', 'reason': 'complete24_transport_receipt_pending'}, None
    ledger = read(here / 'package/SEED_LEDGER.json')['runs']
    require(len(ledger) == 24 and {r['run_id'] for r in ledger} == EXPECTED, 'exact_high_ledger24')
    ledger = {r['run_id']: r for r in ledger}
    candidate = digest(here / 'package/science/CANDIDATE.json')  # actual final version, not hard-coded
    runs = []
    for rid in sorted(EXPECTED):
        p = paths[rid]; r = read(p); source_path = root / 'science_sources' / (rid + '.json'); source = read(source_path)
        t = transport[qualified('high', rid)]
        require(digest(p) == t['RESULT_sha256'], rid + ':result_transport_hash')
        require(digest(p.parent / 'PEPTIDE_FRAMES.npz') == r['NPZ_sha256'] == t['NPZ_sha256'], rid + ':array_hash')
        require(r['candidate_sha256'] == candidate, rid + ':actual_candidate_identity')
        require(r['source_row_sha256'] == hashlib.sha256(json.dumps(source, sort_keys=True).encode()).hexdigest(), rid + ':source_row_hash')
        require((source['scope'], source['condition'], source['global_run_id']) == ('E9', 'high_N32', qualified('high', rid)), rid + ':scope')
        require(r['run_id'] == source['run_id'] == rid, rid + ':identity')
        for field in ('configuration', 'sequence', 'batch', 'replicate'):
            require(r[field] == ledger[rid][field], rid + ':identity_' + field)
        md = root / 'production' / rid / 'MD_PASS.json'
        require(digest(md) == source['md_pass']['sha256'], rid + ':MD_receipt_identity')
        native = read(md)['native_sha256']
        require(native['md.tpr'] == r['tpr_sha256'] == source['tpr_sha256'] and native['md.xtc'] == r['XTC_sha256'], rid + ':native_binding')
        require(r['status'] == 'N32_RUN_SCIENTIFIC_READ_COMPLETE_NOT_SAMPLING_CERTIFICATION' and
                r['frame_count'] == 600 and r['peptide_frame_count'] == 19200 and r['no_R_or_association_graph'], rid + ':readout_contract')
        frames = r['frame_summaries']; require(len(frames) == 600, rid + ':frames600')
        for w, start in (('primary', 0), ('late', 300)):
            require(r['windows'][w]['run_mean']['frames'] == 300, rid + ':window300')
            for field in keys.values():
                xs = [f[field] for f in frames[start:start + 300] if f[field] is not None]
                expected = avg(xs) if xs else None; got = r['windows'][w]['run_mean'][field]
                require((expected is None and got is None) or (expected is not None and got is not None and abs(expected - got) < 1e-12), rid + ':window_mean_' + w + ':' + field)
        runs.append({**r, 'global_run_id': qualified('high', rid), 'RESULT_sha256': digest(p),
                     'source_path': str(p.relative_to(here)), 'source_sha256': digest(source_path)})
    for seq in SEQUENCES:
        for b in BATCHES:
            for i in (1, 2, 3):
                a, off = ledger[f'M3-A_{seq}_{b}{i}'], ledger[f'M3-OFF_{seq}_{b}{i}']
                require(a['common_id'] == off['common_id'] and a['seeds'] == off['seeds'], 'A_OFF_common_origin:' + seq + b + str(i))
    return None, runs


def integrate(low_groups, high_runs, avg, separation, keys):
    groups = []
    for g in low_groups:
        if g['configuration'] in CONFIGS:
            expected = [f"{g['configuration']}_{g['sequence']}_{g['batch']}{i}" for i in (1, 2, 3)]
            require(g['run_ids'] == expected, 'accepted_low_group_identity')
            groups.append({**copy.deepcopy(g), 'condition': 'low', 'global_run_ids': [qualified('low', r) for r in g['run_ids']]})
    for c in CONFIGS:
        for s in SEQUENCES:
            for b in BATCHES:
                sub = sorted([r for r in high_runs if (r['configuration'], r['sequence'], r['batch']) == (c, s, b)], key=lambda r: r['replicate'])
                require([r['replicate'] for r in sub] == [1, 2, 3], 'high_three_independent_packings')
                for w in WINDOWS:
                    groups.append({'condition': 'high', 'configuration': c, 'sequence': s, 'batch': b, 'window': w,
                                   'run_ids': [r['run_id'] for r in sub], 'global_run_ids': [qualified('high', r['run_id']) for r in sub],
                                   'stats': {q: stat([r['windows'][w]['run_mean'][f] for r in sub], avg) for q, f in keys.items()}})
    require(len(groups) == 32, 'exact32_member_batch_window_groups')
    index = {(g['condition'], g['configuration'], g['sequence'], g['batch'], g['window']): g for g in groups}
    require(len(index) == 32, 'scope_qualified_group_uniqueness')
    for g in groups:
        salt = 19 if g['condition'] == 'high' else 39
        g['ions'] = {'N_peptides': 32, 'Na': salt, 'Cl': salt + 32, 'NaCl_pairs': salt}
        c = g['stats']['concentration_mM']['values']
        for label, number in (('Na_mM', salt), ('Cl_mM', salt + 32), ('added_salt_pairs_mM', salt)):
            g['stats'][label] = stat([x * number / 32 for x in c], avg)
    C = []; D = []; J = []; K = []; member_D = []; member_J = []
    for b in BATCHES:
        for w in WINDOWS:
            for q in keys:
                contrasts = {}; responses = {}
                for condition in ('low', 'high'):
                    for config in CONFIGS:
                        a = index[condition, config, 'WKW', b, w]['stats'][q]
                        z = index[condition, config, 'KWW', b, w]['stats'][q]
                        contrasts[condition, config] = difference(a, z, separation)
                        C.append({'condition': condition, 'configuration': config, 'batch': b, 'window': w, 'quantity': q,
                                  **contrasts[condition, config], 'WKW_values': a['values'], 'KWW_values': z['values']})
                    responses[condition] = subtract(contrasts[condition, 'M3-OFF'], contrasts[condition, 'M3-A'])
                    J.append({'condition': condition, 'batch': b, 'window': w, 'quantity': q, **responses[condition]})
                    for seq in SEQUENCES:
                        a = index[condition, 'M3-A', seq, b, w]['stats'][q]
                        off = index[condition, 'M3-OFF', seq, b, w]['stats'][q]
                        member_J.append({'condition': condition, 'sequence': seq, 'batch': b, 'window': w, 'quantity': q,
                                         **difference(off, a, separation),
                                         'common_start_differences': [y - x if x is not None and y is not None else None for x, y in zip(a['values'], off['values'])]})
                for config in CONFIGS:
                    D.append({'configuration': config, 'batch': b, 'window': w, 'quantity': q,
                              **subtract(contrasts['high', config], contrasts['low', config])})
                    for seq in SEQUENCES:
                        high = index['high', config, seq, b, w]['stats'][q]; low = index['low', config, seq, b, w]['stats'][q]
                        member_D.append({'configuration': config, 'sequence': seq, 'batch': b, 'window': w, 'quantity': q,
                                         **difference(high, low), 'high_values': high['values'], 'low_values': low['values']})
                K.append({'batch': b, 'window': w, 'quantity': q, **subtract(responses['high'], responses['low'])})
    return {'groups': groups, 'C_WKW_minus_KWW': C, 'D_high_minus_low_C': D,
            'J_OFF_minus_A_C': J, 'K_high_minus_low_J': K,
            'member_high_minus_low': member_D, 'member_OFF_minus_A': member_J}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='optional JSON file, written only when all 24 are complete')
    args = parser.parse_args()
    avg, separation, keys = accepted_arithmetic()
    waiting, high = collect_high(HERE, keys, avg)
    if waiting:
        print(json.dumps(waiting, sort_keys=True)); return
    table = read(LOW / 'SCIENCE_TABLES.json')
    result = integrate(table['groups'], high, avg, separation, keys)
    result.update(status='ARITHMETIC_INTEGRATED_NOT_ROOT_SCIENTIFIC_ACCEPTANCE', method='18.30',
                  n_low_runs=24, n_high_runs=24, low_source_sha256=LOW_PINS,
                  high_candidate_sha256=sorted({r['candidate_sha256'] for r in high}),
                  run_sources=[{k: r[k] for k in ('global_run_id', 'source_path', 'RESULT_sha256', 'source_sha256')} for r in high],
                  notes=['Primary 0.5–299.5 ns; late 300.5–599.5 ns; 300 frames/window; three independent runs equally weighted.',
                         'C uses each condition and arm own WKW minus KWW; no fixed WKW-A reference.',
                         'Arithmetic envelopes are extrema of combinations, not confidence intervals or nine independent replicates.',
                         'Cross-concentration and cross-sequence comparisons are unpaired; A/OFF common-start differences are descriptive.',
                         'O and random E[Jaccard] use U>0 coverage; site counts include zero-partner peptide-frames. Random expectation is not subtracted.',
                         'Ion concentrations are calculated for each run from its actual peptide concentration and integer ion counts before equal-run averaging.',
                         'Seven empirical distributions and six blocks per window remain in the source RESULT files, not replaced by these mean tables.',
                         'No graph, R, sampling PASS, size equivalence, hit rate or ROOT scientific acceptance is produced.'])
    raw = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + '\n'
    if args.output:
        if args.output.exists():
            require(args.output.read_text() == raw, 'existing_integration_differs_preserve_for_review')
        else:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open('x') as f: f.write(raw)
        print(json.dumps({'status': result['status'], 'output': str(args.output), 'sha256': digest(args.output)}))
    else:
        print(raw, end='')


if __name__ == '__main__':
    main()
