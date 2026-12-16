#!/usr/bin/env python3
"""Independent, scoped CI recount. Does not import any registered counting/statistics code.

Run only AFTER ROOT has opened the registered direction stage:
  python -I -B recount_ci.py --collected DIR --direction DIR --gate DIR --out NEWDIR
  python -I -B recount_ci.py --self-test

Coverage: all 24 bound arrays; four static windows; X=WFD/Y=WDF hetero denominators,
16 masks, seven classes, two strict duals, landing split, delta; VALUES; tau and
H/J/G, their planned t/Welch intervals and primary labels. No geometry-gate
recalculation, successors, contact chemistry, conditional-prediction or Gamma audit.
Self-test uses synthetic keys/numbers only; it never calls the real-data entry.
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
OLD_C = CONF.parent / 'PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json'
PINS = {
    'production/locks/SCIENCE_LOCK.json': '5321f415f90b36066365876a942680af1963802abbe3eea05ff5612b1ddb7767',
    'production/locks/READER_REGISTRATION.json': '9951531bb92902d40b888a65f5446722a613fad8d6a4f8adc96a607163cc74fa',
    'production/package/MANIFEST.sha256': 'ac8af01004ccc61b6aace7546c265abc6692f49803d1f62020772ce63df9e796',
    'production/package/contract/RUNS.json': 'b19906540a3c3df33b25504fe6eb2224868ba2ac6a611b9fe434593e94cd2e41',
    'parents/PARENT_BINDING.json': 'f1b004486ff82b44227dacd5f9964ea8c9208e0c4f21025f2259326c8d479717',
    'readout/read_intervention.py': '41da22e57bf53b3e76c31515a0a24e13fc50e222000f888e55ab1bcc424fe5c6',
    'readout/intervention_entry.py': '54c40ca4cf01d7d057ad6b782fdd3a5795c11b53f6fa1f59a201c2a4ff4f0122',
}
OLD_C_SHA = 'da173bb015b3faa5e61cd8459e73a4fd1d837b22bf58ae154b542f13d01aacc1'
WINDOWS = {'main': (10000, 299000, 2891), 'main_h1': (10000, 154400, 1445),
           'main_h2': (154500, 299000, 1446), 'main_shift300': (310000, 599000, 2891)}
CLASSES = {'E1': (1, 2, 4, 8), 'FOCAL2': (5, 10), 'PARTNER2': (3, 12),
           'SAME': (9,), 'CROSS': (6,), 'E3': (7, 11, 13, 14), 'E4': (15,)}
CONFIGS, ARMS = ('AA-C', 'AA-F'), ('near', 'far')
STARTS = tuple((b, p) for b in 'AB' for p in (1, 2, 3))
TOL = 5e-12


class Rejected(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Rejected(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


class Checks:
    def __init__(self):
        self.comparisons = 0
        self.max_abs_error = 0.0
        self.differences = []

    def same(self, actual, expected, name):
        if isinstance(expected, dict):
            if not isinstance(actual, dict):
                self.differences.append({'field': name, 'reason': 'not an object'})
                return
            for key, value in expected.items():
                if key not in actual:
                    self.differences.append({'field': name + '/' + key, 'reason': 'missing'})
                else:
                    self.same(actual[key], value, name + '/' + key)
            return
        if isinstance(expected, list):
            if not isinstance(actual, list) or len(actual) != len(expected):
                self.differences.append({'field': name, 'reason': 'list length differs'})
                return
            for i, value in enumerate(expected):
                self.same(actual[i], value, name + '/' + str(i))
            return
        self.comparisons += 1
        if isinstance(expected, (float, int)) and not isinstance(expected, bool):
            good = isinstance(actual, (float, int)) and not isinstance(actual, bool) and math.isfinite(actual)
            error = abs(actual - expected) if good else None
            if error is not None:
                self.max_abs_error = max(self.max_abs_error, error)
            good = good and (error == 0 if isinstance(expected, int) else error <= TOL)
        else:
            good = actual == expected
        if not good:
            self.differences.append({'field': name, 'registered': actual, 'recount': expected})


def decode_frame_histograms(keys, offsets, frames):
    """Independent method: unique site keys -> per-pair sums of distinct bit values.

    WFD precedes WDF in the contract, so hetero keys have left peptide <24 and
    right peptide >=24. No N*N directed mask tensor or registered LUT is used.
    """
    keys, offsets = np.asarray(keys), np.asarray(offsets)
    require(keys.ndim == offsets.ndim == 1 and keys.dtype.kind in 'iu' and offsets.dtype.kind in 'iu', 'keys/offsets must be integer vectors')
    require(len(offsets) == frames + 1 and offsets[0] == 0 and offsets[-1] == len(keys)
            and (np.diff(offsets) >= 0).all(), 'invalid key offsets')
    left, right = keys // 64, keys % 64
    require(((keys >= 0) & (keys < 4096) & (left < right) & (left // 2 != right // 2)).all(), 'invalid site key')
    hist = np.zeros((frames, 16), dtype=np.int64)
    duplicates = 0
    for f in range(frames):
        raw = keys[int(offsets[f]):int(offsets[f + 1])]
        unique = np.unique(raw)
        duplicates += len(raw) - len(unique)
        a, b = unique // 64, unique % 64
        hetero = (a < 48) & (b >= 48)
        a, b = a[hetero], b[hetero]
        pair = (a // 2) * 8 + b // 2 - 24
        bits = 2 ** (2 * (a % 2) + b % 2)
        masks = np.bincount(pair.astype(np.int64), weights=bits, minlength=192).astype(np.int64)
        require(masks.shape == (192,) and (masks <= 15).all(), 'hetero mask outside 0..15')
        hist[f] = np.bincount(masks, minlength=16)
    return hist, int(duplicates)


def readings(mask_counts, n_times):
    m = np.asarray(mask_counts, dtype=np.int64)
    require(m.shape == (16,) and (m >= 0).all() and m.sum() == n_times * 192, 'static histogram total')
    d = int(m[1:].sum())
    counts = {k: int(sum(m[j] for j in indices)) for k, indices in CLASSES.items()}
    q = {k: value / d if d else None for k, value in counts.items()}
    delta = (counts['PARTNER2'] - counts['FOCAL2']) / d if d else None
    status = 'NOT_ESTIMABLE' if not d else 'LOW_CONTACT_OPPORTUNITY' if d < n_times else 'REPORTABLE'
    landing = None if not d else {
        'Y_dual_on_X_Trp_mask3': m[3] / d, 'Y_dual_on_X_Phe_mask12': m[12] / d,
        'X_dual_on_Y_Trp_mask5': m[5] / d, 'X_dual_on_Y_Phe_mask10': m[10] / d,
        'delta_on_Trp': (m[3] - m[5]) / d, 'delta_on_Phe': (m[12] - m[10]) / d}
    return {'time_points': n_times, 'mask_counts': m.tolist(), 'D': d, 'class_counts': counts,
            'q': q, 'delta_prime': delta, 'status': status, 'landing': landing,
            'g': sum(counts[k] for k in ('SAME', 'CROSS', 'E3', 'E4')) / d if d else None,
            'two_on_two': (counts['SAME'] + counts['CROSS']) / d if d else None}


def recount_array(path, expected_species):
    with np.load(path, allow_pickle=False) as z:
        time = z['time_ps']
        require(int(z['n_peptides']) == 32 and [str(s) for s in z['species']] == expected_species, 'NPZ molecule/species identity')
        require(np.array_equal(time, np.arange(10000, 600001, 100)), 'NPZ full 100-ps grid')
        hist, duplicate_keys = decode_frame_histograms(z['residue_keys'], z['residue_key_offsets'], len(time))
    result = {}
    for name, (start, end, size) in WINDOWS.items():
        take = (time >= start) & (time <= end)
        require(int(take.sum()) == size, 'window size: ' + name)
        result[name] = readings(hist[take].sum(axis=0), size)
    require(np.array_equal(np.asarray(result['main']['mask_counts']), np.asarray(result['main_h1']['mask_counts']) + np.asarray(result['main_h2']['mask_counts'])), 'halves do not sum to primary')
    return result, duplicate_keys


def six(data):
    a = np.asarray(data, dtype=float)
    require(a.shape == (6,) and np.isfinite(a).all(), 'six finite starts required')
    return a


def mean_ci(data):
    a = six(data)
    avg, sd = float(np.mean(a)), float(np.std(a, ddof=1))
    if sd == 0:
        low, high = None, None
    else:
        low, high = (float(x) for x in stats.t.interval(.95, df=5, loc=avg, scale=stats.sem(a)))
    return dict(mean=avg, sd=sd, lo=low, hi=high, n=6, df=5, degenerate=sd == 0)


def welch_ci(f, c):
    f, c = six(f), six(c)
    value = float(np.mean(f) - np.mean(c))
    sf2, sc2 = float(stats.sem(f) ** 2), float(stats.sem(c) ** 2)
    if sf2 + sc2 == 0:
        return dict(value=value, lo=None, hi=None, df=None, se=0.0, degenerate=True)
    se = math.sqrt(sf2 + sc2)
    df = (sf2 + sc2) ** 2 / (sf2 ** 2 / 5 + sc2 ** 2 / 5)
    low, high = stats.t.interval(.95, df=df, loc=value, scale=se)
    return dict(value=value, lo=float(low), hi=float(high), df=df, se=se, degenerate=False)


def q1(near, far, labelled):
    tau = six(near) - six(far)
    out = dict(tau=tau.tolist(), negative=int(sum(tau < 0)), positive=int(sum(tau > 0)), zero=int(sum(tau == 0)), **mean_ci(tau))
    if out['degenerate']:
        label = 'NOT_EVALUABLE_DEGENERATE_VARIANCE'
    elif out['lo'] <= 0 <= out['hi']:
        label = 'UNRESOLVED'
    elif out['hi'] < 0 and out['negative'] >= 5:
        label = 'SUPPORTED'
    elif out['lo'] > 0 and out['positive'] >= 5:
        label = 'REVERSED'
    else:
        label = 'MEAN_WITHOUT_START_CONSISTENCY'
    out['label'] = label if labelled else None
    return out


def q2(f, c, uf, uc, labelled, geometry):
    f, c, uf, uc = [six(v) for v in (f, c, uf, uc)]
    gu, ga = welch_ci(uf, uc), welch_ci(f, c)
    require(gu['value'] > 0, 'fixed positive reference orientation not reproduced')
    h, j = welch_ci(f - uf, c - uc), welch_ci(f + uf, c + uc)
    mf, mc = mean_ci(f), mean_ci(c)
    gap = 'NOT_EVALUABLE_DEGENERATE_VARIANCE' if h['degenerate'] or j['degenerate'] else 'ABSOLUTE_GAP_REDUCED' if h['hi'] < 0 < j['lo'] else 'NOT_SHOWN_REDUCED'
    sign = 'NOT_EVALUABLE_DEGENERATE_VARIANCE' if mf['degenerate'] or mc['degenerate'] else 'SIGN_AGREEMENT' if (mf['lo'] > 0 and mc['lo'] > 0) or (mf['hi'] < 0 and mc['hi'] < 0) else 'NO_SIGN_AGREEMENT_SHOWN'
    out = dict(G_arm=ga, G_U=gu, H=h, J=j, absolute_gap=gap if labelled else None,
               arm_mean_AA_F=mf, arm_mean_AA_C=mc, sign_agreement=sign if labelled else None)
    if labelled:
        out['geometry_gate'] = geometry
        out['interpretation'] = 'NOT_EVALUABLE' if gap == 'NOT_EVALUABLE_DEGENERATE_VARIANCE' else 'NOT_SHOWN_REDUCED' if gap != 'ABSOLUTE_GAP_REDUCED' else 'GAP_REDUCED_WITH_COMPARABLE_WFD_DISTANCE' if geometry == 'COMPARABLE' else 'GAP_REDUCED_UNDER_ACTUAL_BIAS_ONLY'
    return out


def metadata(collected, direction, gate_dir):
    """All metadata and all array hashes checked before any NPZ is decoded."""
    for rel, digest in PINS.items():
        require(sha(CONF / rel) == digest, 'frozen source changed: ' + rel)
    require(sha(OLD_C) == OLD_C_SHA, 'old C reference changed')
    docs = {name: read_json(direction / name) for name in ('RESULTS.json', 'VALUES.json', 'PER_RUN.json')}
    gate, fixed = read_json(gate_dir / 'GEOMETRY_GATE.json'), read_json(gate_dir / 'GEOMETRY_FIXED.json')
    gate_sha = sha(gate_dir / 'GEOMETRY_GATE.json')
    require(fixed['geometry_gate_sha256'] == gate_sha == docs['RESULTS.json']['inputs']['geometry_gate_sha256'], 'formal geometry digest not bound')
    require(gate.get('direction_quantities_read') is False, 'not the geometry-before-direction gate')
    reg = read_json(CONF / 'production/locks/READER_REGISTRATION.json')
    lock_fields = {'SCIENCE_LOCK.json': PINS['production/locks/SCIENCE_LOCK.json'], 'READER_REGISTRATION.json': PINS['production/locks/READER_REGISTRATION.json'],
                   'design_sha256': reg['design_sha256'], 'package_manifest_sha256': reg['package_manifest_sha256']}
    require(gate['locks'] == docs['RESULTS.json']['inputs']['locks'] == lock_fields and gate['program_sha256'] == PINS['readout/read_intervention.py'], 'formal lock/reader binding differs')
    require(docs['RESULTS.json']['pinned']['entry_sha256'] == PINS['readout/intervention_entry.py'], 'formal statistics version differs')
    require(docs['RESULTS.json']['start_order'] == ['%s p%d' % s for s in STARTS], 'formal start order differs')
    rows = {r['run_id']: r for r in read_json(CONF / 'production/package/contract/RUNS.json')['runs']}
    values = {r['run_id']: r for r in docs['VALUES.json']['runs']}
    per = docs['PER_RUN.json']['runs']
    require(len(values) == len(docs['VALUES.json']['runs']) == 24 and set(rows) == set(values) == set(per) == set(gate['runs']), 'recount requires all 24 formal runs (no reduced-sample audit)')
    binding = read_json(CONF / 'parents/PARENT_BINDING.json')['runs']
    arrays, receipts = {}, {}
    for rid, row in rows.items():
        p = collected / rid / 'SCIENCE/SITE_FRAMES_100PS.npz'
        receipt_path, identity_path = collected / rid / 'READ_TECHNICAL.json', p.parent / 'IDENTITY.json'
        rec, identity = read_json(receipt_path), read_json(identity_path)
        digest = sha(p)
        require(row['parent_run_id'] in binding and row['species'] == ['WFD'] * 24 + ['WDF'] * 8, 'contract parent/species')
        parent_parts = row['parent_run_id'].split('__')
        require((parent_parts[2].replace('_', '-'), parent_parts[5], int(parent_parts[6][1:])) == (row['configuration'], row['batch'], row['packing_replica']), 'parent pairing differs')
        for d in (values[rid], per[rid], gate['runs'][rid]):
            require(d['sites_sha256'] == digest and d['parent_run_id'] == row['parent_run_id']
                    and d['configuration'] == row['configuration'] and d['arm'] == row['intervention']
                    and d['batch'] == row['batch'] and d['packing'] == row['packing_replica'], 'formal run binding: ' + rid)
        require(rec['run_id'] == identity['run_id'] == rid and rec['mode'] == 'full' and rec['status'] == 'PASS'
                and rec['exit_code'] == 0 and rec['validate']['window_ps'] == [10000., 600000.]
                and rec['frames']['sampled_frames_100ps'] == 5901, 'full raw receipt: ' + rid)
        require(rec['outputs_sha256']['SCIENCE/SITE_FRAMES_100PS.npz'] == identity['arrays_sha256']['SITE_FRAMES_100PS.npz'] == digest
                and rec['outputs_sha256']['SCIENCE/IDENTITY.json'] == sha(identity_path), 'raw output binding: ' + rid)
        require(identity['species'] == row['species'] and identity['role'] == 'production' and identity['engineering_partial_window'] is False
                and identity['reader_sha256'] == {k: reg['reader_sha256'][k] for k in ('read_hetaa.py', 'hetero_adapter.py', 'SOURCE_LOCK.json')}, 'raw reader identity: ' + rid)
        arrays[rid], receipts[rid] = p, {'sites_sha256': digest, 'receipt_sha256': sha(receipt_path), 'identity_sha256': sha(identity_path)}
    return rows, docs, gate, arrays, receipts


def audit(collected, direction, gate_dir):
    rows, docs, gate, arrays, receipts = metadata(collected, direction, gate_dir)
    check, all_counts = Checks(), {}
    values = {r['run_id']: r for r in docs['VALUES.json']['runs']}
    for rid, row in sorted(rows.items()):
        counts, duplicates = recount_array(arrays[rid], row['species'])
        all_counts[rid] = {'windows': counts, 'duplicate_raw_keys': duplicates, **receipts[rid]}
        for win, mine in counts.items():
            published = docs['PER_RUN.json']['runs'][rid]['windows'][win]
            subset = {'D': {'X>Y': mine['D'], 'Y>X': mine['D']}, 'q': {'X>Y': mine['q']},
                      'g': {'X>Y': mine['g']}, 'two_on_two': {'X>Y': mine['two_on_two']},
                      'delta_prime': mine['delta_prime'], 'status': mine['status'], 'landing': mine['landing']}
            check.same(published, subset, 'PER_RUN/' + rid + '/' + win)
            check.same(values[rid]['windows'][win], {k: mine[k] for k in ('delta_prime', 'status')}, 'VALUES/' + rid + '/' + win)
            check.same(gate['runs'][rid]['windows'][win]['support']['hetero_contact_records'], mine['D'], 'GEOMETRY/D/' + rid + '/' + win)
    references = {r['run_id']: r for r in read_json(OLD_C)['runs']}
    lookup = {(r['configuration'], r['intervention'], r['batch'], r['packing_replica']): rid for rid, r in rows.items()}
    reconstructed = {}
    for win in WINDOWS:
        block = {'question1': {}, 'question2': {}}
        cols = {}
        for c in CONFIGS:
            for a in ARMS:
                group = [all_counts[lookup[(c, a, b, p)]]['windows'][win] for b, p in STARTS]
                cols[(c, a)] = None if any(g['status'] != 'REPORTABLE' for g in group) else [g['delta_prime'] for g in group]
            if any(cols[(c, a)] is None for a in ARMS):
                key, label = ('status', 'NOT_AVAILABLE') if win in ('main_h1', 'main_h2') else ('label', 'PLAN_INCOMPLETE')
                q = {key: label}
            else:
                q = q1(cols[(c, 'near')], cols[(c, 'far')], win == 'main')
            block['question1'][c] = q
            target = docs['RESULTS.json']['half_windows'][win][c] if win in ('main_h1', 'main_h2') else docs['RESULTS.json']['primary' if win == 'main' else 'horizon_check']['question1'][c]
            check.same(target, q, 'RESULTS/' + win + '/Q1/' + c)
        if win not in ('main_h1', 'main_h2'):
            u = {c: [references[rows[lookup[(c, 'near', b, p)]]['parent_run_id']]['windows'][win]['delta_prime'] for b, p in STARTS] for c in CONFIGS}
            for a in ARMS:
                q = {'absolute_gap': 'PLAN_INCOMPLETE', 'sign_agreement': 'PLAN_INCOMPLETE'} if any(cols[(c, a)] is None for c in CONFIGS) else q2(cols[('AA-F', a)], cols[('AA-C', a)], u['AA-F'], u['AA-C'], win == 'main', gate['arms'][a]['main']['verdict'])
                block['question2'][a] = q
                target = docs['RESULTS.json']['primary' if win == 'main' else 'horizon_check']['question2'][a]
                check.same(target, q, 'RESULTS/' + win + '/Q2/' + a)
        reconstructed[win] = block
    return {'status': 'PASS_SCOPED' if not check.differences else 'FAIL', 'schema': 'ci-independent-recount-v1',
            'UTC': datetime.now(timezone.utc).isoformat(), 'script_sha256': sha(__file__),
            'sources': {name: sha(direction / name) for name in docs} | {'GEOMETRY_GATE.json': sha(gate_dir / 'GEOMETRY_GATE.json'), 'OLD_C_RESULTS.json': OLD_C_SHA},
            'arrays_decoded': len(all_counts), 'run_windows': len(all_counts) * len(WINDOWS), 'comparisons': check.comparisons,
            'max_abs_error': check.max_abs_error, 'differences': check.differences,
            'runs': all_counts, 'statistics': reconstructed,
            'not_checked': ['geometry gate numerical reconstruction', 'same-species composition', 'successor tables', 'O', 'geometry/conditional-prediction tables', 'Gamma', 'statistical adequacy or chemical validity']}


def self_test():
    tests = []
    def ok(name, condition):
        require(bool(condition), 'SELF_TEST: ' + name)
        tests.append(name)
    def rejects(call):
        try:
            call()
            return False
        except Rejected:
            return True
    # Each of sixteen frames contains exactly one prescribed hetero-pair mask.
    keys, offsets = [], [0]
    for mask in range(16):
        for bit in range(4):
            if mask & (1 << bit):
                keys.append((bit // 2) * 64 + 48 + bit % 2)
        offsets.append(len(keys))
    hist, duplicates = decode_frame_histograms(np.array(keys, dtype=int), np.array(offsets), 16)
    ok('all sixteen masks reconstructed from site keys', all(hist[m, m] == 1 if m else hist[m, m] == 192 for m in range(16)))
    ok('192 unordered species-labelled pairs per frame', (hist.sum(axis=1) == 192).all() and duplicates == 0)
    r = readings(hist.sum(axis=0), 16)
    ok('seven disjoint classes exhaust contact records', r['D'] == 15 and r['class_counts'] == {'E1': 4, 'FOCAL2': 2, 'PARTNER2': 2, 'SAME': 1, 'CROSS': 1, 'E3': 4, 'E4': 1})
    ok('strict double distinction and landing identity', r['delta_prime'] == 0 and r['landing']['delta_on_Trp'] + r['landing']['delta_on_Phe'] == 0)
    k = np.array([48, 49, 48, 49], int)
    h, du = decode_frame_histograms(k, np.array([0, 4]), 1)
    ok('repeated raw keys do not create extra edges', du == 2 and h[0, 3] == 1)
    ok('Y dual is mask3 and positive, not transposed', readings(h[0], 1)['delta_prime'] == 1)
    h, _ = decode_frame_histograms(np.array([48, 112]), np.array([0, 2]), 1)
    ok('X dual is mask5 and negative', readings(h[0], 1)['delta_prime'] == -1)
    ok('invalid intramolecular keys rejected', rejects(lambda: decode_frame_histograms(np.array([1]), np.array([0, 1]), 1)))
    ok('nonmonotone/incorrect offsets rejected', rejects(lambda: decode_frame_histograms(np.array([48]), np.array([0, 0]), 1)))
    z = np.zeros(16, int); z[0] = 384
    ok('zero-contact exit has no invented delta', readings(z, 2)['status'] == 'NOT_ESTIMABLE' and readings(z, 2)['delta_prime'] is None)
    z[0] -= 1; z[3] = 1
    ok('low-opportunity status retains defined numerical value', readings(z, 2)['status'] == 'LOW_CONTACT_OPPORTUNITY' and readings(z, 2)['delta_prime'] == 1)
    time = np.arange(10000, 600001, 100)
    ok('four exact windows including retained endpoint exclusion', all(np.count_nonzero((time >= lo) & (time <= hi)) == n for lo, hi, n in WINDOWS.values()))
    near, far = np.array([-.1, -.11, -.09, -.12, -.08, -.105]), np.array([.1, .09, .12, .08, .11, .095])
    q = q1(near, far, True)
    ci = stats.ttest_rel(near, far).confidence_interval(.95)
    ok('paired tau interval agrees with independent SciPy paired test', abs(q['lo'] - ci.low) < TOL and abs(q['hi'] - ci.high) < TOL and q['label'] == 'SUPPORTED')
    ok('positive tau uses reversal label', q1(far, near, True)['label'] == 'REVERSED')
    ok('horizon/half has no primary label', q1(near, far, False)['label'] is None)
    ok('constant tau has degenerate exit', q1(np.ones(6), np.zeros(6), True)['label'] == 'NOT_EVALUABLE_DEGENERATE_VARIANCE')
    wc = welch_ci(far, near); sc = stats.ttest_ind(far, near, equal_var=False).confidence_interval(.95)
    ok('Welch interval agrees with SciPy two-sample test', abs(wc['lo'] - sc.low) < TOL and abs(wc['hi'] - sc.high) < TOL)
    ok('missing start refused', rejects(lambda: q1(near[:5], far[:5], True)))
    ok('nonfinite input refused', rejects(lambda: welch_ci([0, 1, 2, 3, 4, np.nan], near)))
    uf, uc = far, near
    af, ac = far * .25 + near * .05, near * .25 + far * .05
    g = q2(af, ac, uf, uc, True, 'COMPARABLE')
    ok('H/J compute paired arm minus/plus own parent', abs(g['H']['value'] - ((af - uf).mean() - (ac - uc).mean())) < TOL and abs(g['J']['value'] - ((af + uf).mean() - (ac + uc).mean())) < TOL)
    ok('absolute-gap shrink label requires H<0 and J>0', g['absolute_gap'] == 'ABSOLUTE_GAP_REDUCED')
    ok('geometry verdict affects wording, not numeric contrast', q2(af, ac, uf, uc, True, 'NOT_COMPARABLE')['interpretation'] == 'GAP_REDUCED_UNDER_ACTUAL_BIAS_ONLY')
    g2 = q2(-far * 2, -near * 2, uf, uc, True, 'COMPARABLE')
    ok('signed gap decrease is not absolute shrink', g2['H']['value'] < 0 and g2['J']['value'] < 0 and g2['absolute_gap'] == 'NOT_SHOWN_REDUCED')
    ok('negative reference is not automatically reoriented', rejects(lambda: q2(af, ac, uc, uf, True, 'COMPARABLE')))
    checks = Checks(); checks.same({'x': [1., 2.], 'label': 'bad'}, {'x': [1., 2.], 'label': 'good'}, 'test')
    ok('comparison records mismatched label', len(checks.differences) == 1 and checks.comparisons == 3)
    return {'status': 'PASS_SYNTHETIC_ONLY', 'passed': len(tests), 'tests': tests, 'real_arrays_opened': 0, 'script_sha256': sha(__file__)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('collected', 'direction', 'gate', 'out'):
        parser.add_argument('--' + name, type=Path)
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args(argv)
    try:
        if args.self_test:
            result = self_test()
            if args.out:
                args.out.mkdir(parents=True, exist_ok=False)
                (args.out / 'SELF_TEST.json').write_text(json.dumps(result, indent=2) + '\n')
            print(json.dumps(result, ensure_ascii=False, indent=2))
            return 0
        require(all(getattr(args, k) is not None for k in ('collected', 'direction', 'gate', 'out')), 'collected/direction/gate/out are required')
        require(not args.out.exists(), 'output directory exists; no overwrite')
        result = audit(args.collected, args.direction, args.gate)
        args.out.mkdir(parents=True, exist_ok=False)
        (args.out / 'RECOUNT.json').write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
        lines = ['# Independent CI recount', '', 'Status: ' + result['status'],
                 'Arrays: %d; run-windows: %d; comparisons: %d; maximum absolute numeric difference: %.17g.' % (result['arrays_decoded'], result['run_windows'], result['comparisons'], result['max_abs_error']),
                 '', 'Detailed counts, source digests, statistics and mismatches: RECOUNT.json.', '', 'Not checked: ' + '; '.join(result['not_checked'])]
        (args.out / 'RECOUNT.md').write_text('\n'.join(lines) + '\n')
        print(json.dumps({k: result[k] for k in ('status', 'arrays_decoded', 'run_windows', 'comparisons', 'max_abs_error')}, ensure_ascii=False))
        return 0 if result['status'] == 'PASS_SCOPED' else 1
    except (Rejected, KeyError, OSError, ValueError) as exc:
        print(json.dumps({'status': 'REFUSED', 'reason': str(exc)}, ensure_ascii=False))
        return 3


if __name__ == '__main__':
    raise SystemExit(main())
