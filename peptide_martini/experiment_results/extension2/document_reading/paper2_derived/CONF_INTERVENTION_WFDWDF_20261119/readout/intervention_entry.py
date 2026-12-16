#!/usr/bin/env python3
"""Formal statistics entry of the conformational intervention (r1, 2026-11-20). No trajectory, no array, no contact table is opened here.

The mathematics is that of ROOT_DESIGN_DECISIONS.md section 3 and of the reviewed numeric core intervention_stats.py (841f2c28):
tau for question 1, H and J for question 2. This file adds what ROOT_REVIEW/STATS_ENTRY_REVIEW.md asked for (ST1 to ST5) and the
outputs of design section 7 that the core did not print. The reviewed core is kept unchanged next to this file.

  intervention_entry.py --values VALUES.json --gate GEOMETRY_GATE.json --out DIR
  intervention_entry.py --self-test

Input VALUES.json (written by read_intervention.py; one row per restrained run, identified, never positional):
  {"schema": "ci-values-v1",
   "runs": [{"run_id", "parent_run_id", "configuration": "AA-C"|"AA-F", "arm": "near"|"far", "batch": "A"|"B", "packing": 1..3,
             "sites_sha256", "windows": {"main": {"delta_prime": float, "status": "REPORTABLE"|...}, "main_shift300": {...},
                                         "main_h1": {...}, "main_h2": {...}}}, ...]}
The unrestrained values U are NOT an input: they are taken, per parent run and per window, from the registered C reading
(sha256 pinned below) and paired by parent identity through parents/PARENT_BINDING.json (sha256 pinned below).

Refused (exit 3, nothing written): a value that is not a finite real number; a row that is repeated, that names a parent outside
the twelve bound parents, or whose configuration, batch or packing differs from its parent; a caller-supplied U; a registered
reference that is not the pinned file or does not reproduce the recorded G(U) > 0; a gate file that does not describe these runs.
Reported as PLAN_INCOMPLETE (no label from fewer than six starts): a planned run that is absent or not REPORTABLE in the window.
Reported as NOT_EVALUABLE_DEGENERATE_VARIANCE: an interval that cannot be formed because a group of six has zero variance.

Sample unit: the six common starts of one configuration (A p1-p3, B p1-p3). Frames add no degrees of freedom.
Question 1 (per configuration, primary window): tau_i = Delta_near(i) - Delta_far(i); mean, sd, two-sided 95 % t interval (df 5).
  SUPPORTED  interval below 0 and at least 5 of 6 tau negative;  REVERSED  interval above 0 and at least 5 of 6 positive;
  UNRESOLVED  interval contains 0;  MEAN_WITHOUT_START_CONSISTENCY  interval excludes 0 with fewer than 5 of 6 on its side.
Question 2 (per arm a, primary window): G(a) = mean Delta_a(AA-F) - mean Delta_a(AA-C); G(U) the same on the parents.
  z_minus = Delta_a - Delta_U and z_plus = Delta_a + Delta_U per start (pairing with the parent kept);
  H = G(a) - G(U) and J = G(a) + G(U), each with a Welch 95 % interval over the two groups of six z.
  ABSOLUTE_GAP_REDUCED only if the upper bound of H is below 0 and the lower bound of J is above 0; otherwise NOT_SHOWN_REDUCED
  (values and intervals are given; this is not an equivalence statement and not evidence that the gap is unchanged).
  The orientation is fixed by the recorded reference G(U) > 0; no automatic flip.
  SIGN_AGREEMENT is a separate item. The comparability verdict of the geometry gate is carried next to every arm; a reduced gap
  is described as "under comparable WFD distance populations" only when the gate of that arm says COMPARABLE.
Report only, no label: the paired contrasts near - U and far - U, both batches listed separately, the shifted window with its own
U (horizon check), and tau in the two halves of the primary window (no U exists for half windows, so no contrast with U there).
"""
import argparse
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SCHEMA = 'ci-entry-v1'
BINDING = HERE.parent / 'parents' / 'PARENT_BINDING.json'
BINDING_SHA = 'f1b004486ff82b44227dacd5f9964ea8c9208e0c4f21025f2259326c8d479717'
C_RESULTS = HERE.parents[1] / 'PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json'
C_RESULTS_SHA = 'da173bb015b3faa5e61cd8459e73a4fd1d837b22bf58ae154b542f13d01aacc1'
G_U_RECORDED = dict(value=0.1211, lo=0.0656, hi=0.1766)          # design v0.2 section 7, primary window
CONFIGS, ARMS, STARTS = ('AA-C', 'AA-F'), ('near', 'far'), tuple((b, p) for b in 'AB' for p in (1, 2, 3))
PRIMARY, HORIZON, HALVES = 'main', 'main_shift300', ('main_h1', 'main_h2')
GATE_VERDICTS = ('COMPARABLE', 'NOT_COMPARABLE', 'PLAN_INCOMPLETE', 'NOT_ESTIMABLE')


class Rejected(Exception):
    pass


def refuse(ok, why):
    if not ok:
        raise Rejected(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def real(x, what):
    refuse(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x), 'not a finite real number: ' + what)
    return float(x)


def six(values, what):
    """Exactly six finite reals in a flat list or one-dimensional array. Nothing is broadcast."""
    refuse(isinstance(values, (list, tuple, np.ndarray)), 'not a sequence: ' + what)
    refuse(np.ndim(values) == 1 and len(values) == 6, 'needs exactly six values, got shape %s: %s' % (np.shape(values), what))
    return np.array([real(v.item() if isinstance(v, np.generic) else v, what) for v in values], float)


# ---------------------------------------------------------------- numeric core

def t_interval(v, what='sample'):
    v = six(v, what)
    m, s = float(v.mean()), float(v.std(ddof=1))
    if s == 0.0:
        return dict(mean=m, sd=0.0, lo=None, hi=None, n=6, df=5, degenerate=True)
    h = float(stats.t.ppf(0.975, 5)) * s / math.sqrt(6)
    return dict(mean=m, sd=s, lo=m - h, hi=m + h, n=6, df=5, degenerate=False)


def welch(a, b, what='groups'):
    a, b = six(a, what), six(b, what)
    va, vb = float(a.var(ddof=1)) / 6, float(b.var(ddof=1)) / 6
    d = float(a.mean() - b.mean())
    if va + vb == 0.0:
        return dict(value=d, lo=None, hi=None, df=None, se=0.0, degenerate=True)
    df = (va + vb) ** 2 / (va ** 2 / 5 + vb ** 2 / 5)
    h = float(stats.t.ppf(0.975, df)) * math.sqrt(va + vb)
    return dict(value=d, lo=d - h, hi=d + h, df=float(df), se=math.sqrt(va + vb), degenerate=False)


def signs(v):
    return dict(negative=int((v < 0).sum()), positive=int((v > 0).sum()), zero=int((v == 0).sum()))


def question1(near, far):
    near, far = six(near, 'near arm'), six(far, 'far arm')
    tau = near - far
    r = t_interval(tau, 'tau')
    c = signs(tau)
    if r['degenerate']:
        label = 'NOT_EVALUABLE_DEGENERATE_VARIANCE'
    else:
        label = ('SUPPORTED' if r['hi'] < 0 and c['negative'] >= 5 else 'REVERSED' if r['lo'] > 0 and c['positive'] >= 5 else
                 'UNRESOLVED' if r['lo'] <= 0 <= r['hi'] else 'MEAN_WITHOUT_START_CONSISTENCY')
    return dict(tau=[float(x) for x in tau], **c, **r, label=label)


def question2(arm_f, arm_c, u_f, u_c):
    arm_f, arm_c, u_f, u_c = six(arm_f, 'arm AA-F'), six(arm_c, 'arm AA-C'), six(u_f, 'U AA-F'), six(u_c, 'U AA-C')
    g_u, g_a = welch(u_f, u_c, 'G(U)'), welch(arm_f, arm_c, 'G(arm)')
    refuse(g_u['value'] > 0, 'reference orientation: G(U) is not positive; the decision rule of this study is written for G(U) > 0 and is not flipped')
    h, j = welch(arm_f - u_f, arm_c - u_c, 'H'), welch(arm_f + u_f, arm_c + u_c, 'J')
    mf, mc = t_interval(arm_f, 'arm mean AA-F'), t_interval(arm_c, 'arm mean AA-C')
    if h['degenerate'] or j['degenerate']:
        gap = 'NOT_EVALUABLE_DEGENERATE_VARIANCE'
    else:
        gap = 'ABSOLUTE_GAP_REDUCED' if h['hi'] < 0 and j['lo'] > 0 else 'NOT_SHOWN_REDUCED'
    if mf['degenerate'] or mc['degenerate']:
        sign = 'NOT_EVALUABLE_DEGENERATE_VARIANCE'
    else:
        sign = 'SIGN_AGREEMENT' if (mf['lo'] > 0 and mc['lo'] > 0) or (mf['hi'] < 0 and mc['hi'] < 0) else 'NO_SIGN_AGREEMENT_SHOWN'
    return dict(G_arm=g_a, G_U=g_u, H=h, J=j, absolute_gap=gap, arm_mean_AA_F=mf, arm_mean_AA_C=mc, sign_agreement=sign)


def paired(arm, u, what):
    d = six(arm, what) - six(u, what)
    return dict(values=[float(x) for x in d], **signs(d), **t_interval(d, what))


# ---------------------------------------------------------------- identity: parents and the registered reference

def parents(binding=BINDING, pin=BINDING_SHA):
    refuse(Path(binding).is_file() and sha(binding) == pin, 'parent binding file is not the pinned one')
    doc = json.loads(Path(binding).read_text())
    refuse(doc.get('status') == 'PASS' and len(doc.get('runs', {})) == 12, 'parent binding is not a 12-run PASS record')
    out = {}
    for rid in doc['runs']:
        kind, comp, cfg, n, cond, batch, pk = rid.split('__')
        refuse((kind, comp, n, cond) == ('hetaa', 'X24Y08', 'N32', 'HIGH') and cfg in ('AA_C', 'AA_F') and batch in 'AB' and pk in ('p1', 'p2', 'p3'),
               'unexpected parent run id ' + rid)
        out[rid] = (cfg.replace('_', '-'), batch, int(pk[1]))
    refuse(sorted(out.values()) == sorted((c, b, p) for c in CONFIGS for b, p in STARTS), 'the bound parents are not the twelve planned starts')
    return out


def reference(window, results=C_RESULTS, pin=C_RESULTS_SHA):
    """Delta' of the twelve unrestrained parents in one registered window, by parent run id."""
    refuse(Path(results).is_file() and sha(results) == pin, 'registered C reading is not the pinned file')
    doc = json.loads(Path(results).read_text())
    refuse(window in doc.get('windows', []), 'the registered C reading has no window ' + str(window))
    out = {}
    for run in doc['runs']:
        if run['run_id'] in out:
            raise Rejected('registered C reading lists a run twice')
        w = run['windows'][window]
        if run['identity']['composition'] == 'X24Y08':
            refuse(w['status'] == 'REPORTABLE', 'registered parent reading is not REPORTABLE: ' + run['run_id'])
            out[run['run_id']] = real(w['delta_prime'], 'registered Delta of ' + run['run_id'])
    return out


def reference_table(window, table, results=C_RESULTS, pin=C_RESULTS_SHA):
    ref = reference(window, results, pin)
    refuse(set(ref) == set(table), 'the registered C reading does not hold exactly the twelve bound parents')
    by = {v: ref[k] for k, v in table.items()}
    return {c: [by[(c, b, p)] for b, p in STARTS] for c in CONFIGS}


def check_recorded_reference(u):
    g = welch(u['AA-F'], u['AA-C'], 'G(U)')
    refuse(not g['degenerate'] and all(abs(g[k] - G_U_RECORDED[k]) < 5e-5 for k in G_U_RECORDED) and g['lo'] > 0,
           'the registered primary-window reference does not reproduce the recorded G(U) = +0.1211 [+0.0656, +0.1766]')
    return g


# ---------------------------------------------------------------- assembling the 24 planned rows

def assemble(doc, table):
    """rows[(configuration, arm)][(batch, packing)] = row, after identity checks. Returns (rows, problems of the plan)."""
    refuse(isinstance(doc, dict) and doc.get('schema') == 'ci-values-v1' and isinstance(doc.get('runs'), list), 'VALUES.json: schema ci-values-v1 with a list of runs is required')
    refuse(not any(k in doc for k in ('U', 'reference', 'unrestrained')), 'VALUES.json must not carry unrestrained values; they come from the registered reading')
    by_parent = {v: k for k, v in table.items()}
    rows, seen = {}, set()
    for i, row in enumerate(doc['runs']):
        refuse(isinstance(row, dict), 'row %d is not an object' % i)
        rid, parent, cfg, arm = row.get('run_id'), row.get('parent_run_id'), row.get('configuration'), row.get('arm')
        refuse(isinstance(rid, str) and rid and rid not in seen, 'run id missing or repeated: %r' % (rid,))
        seen.add(rid)
        refuse(parent in table, 'row %s names a parent outside the twelve bound parents: %r' % (rid, parent))
        refuse(arm in ARMS and cfg in CONFIGS, 'row %s: configuration or arm not recognised' % rid)
        refuse(table[parent] == (cfg, row.get('batch'), row.get('packing')), 'row %s: configuration, batch or packing differs from its parent %s' % (rid, parent))
        refuse(not any(k in row for k in ('U', 'unrestrained')), 'row %s carries an unrestrained value' % rid)
        refuse(isinstance(row.get('sites_sha256'), str) and len(row['sites_sha256']) == 64, 'row %s has no array digest' % rid)
        key = (cfg, arm)
        refuse(table[parent][1:] not in rows.get(key, {}), 'two rows for the same configuration, arm and parent: ' + rid)
        refuse(isinstance(row.get('windows'), dict), 'row %s has no windows' % rid)
        for win, w in row['windows'].items():
            refuse(isinstance(w, dict) and isinstance(w.get('status'), str), 'row %s window %s: status missing' % (rid, win))
            if w['status'] == 'REPORTABLE':
                real(w.get('delta_prime'), 'row %s window %s' % (rid, win))
            else:
                refuse(w.get('delta_prime') is None or (isinstance(w['delta_prime'], (int, float)) and not isinstance(w['delta_prime'], bool) and math.isfinite(w['delta_prime'])),
                       'row %s window %s: value is not finite' % (rid, win))
        rows.setdefault(key, {})[table[parent][1:]] = row
    missing = [dict(configuration=c, arm=a, batch=b, packing=p, parent_run_id=by_parent[(c, b, p)])
               for c in CONFIGS for a in ARMS for b, p in STARTS if (b, p) not in rows.get((c, a), {})]
    return rows, missing


def column(rows, cfg, arm, win):
    """Six values in start order, or the reasons why the six are not all available."""
    out, why = [], []
    for b, p in STARTS:
        row = rows.get((cfg, arm), {}).get((b, p))
        w = None if row is None else row['windows'].get(win)
        if row is None:
            why.append('%s %s %s p%d: run absent' % (cfg, arm, b, p))
        elif w is None:
            why.append('%s: window %s absent' % (row['run_id'], win))
        elif w['status'] != 'REPORTABLE':
            why.append('%s: %s in %s' % (row['run_id'], w['status'], win))
        else:
            out.append(w['delta_prime'])
    return (out, []) if not why else (None, why)


def batches(values):
    return {'A': dict(values=[float(x) for x in values[:3]], mean=float(np.mean(values[:3]))), 'B': dict(values=[float(x) for x in values[3:]], mean=float(np.mean(values[3:])))}


def gate_verdicts(gate, rows):
    refuse(isinstance(gate, dict) and gate.get('schema') == 'ci-geometry-gate-v1' and isinstance(gate.get('arms'), dict) and isinstance(gate.get('runs'), dict),
           'the geometry gate file (schema ci-geometry-gate-v1) is required before any direction label')
    for key, group in rows.items():
        for row in group.values():
            g = gate['runs'].get(row['run_id'])
            refuse(isinstance(g, dict) and g.get('sites_sha256') == row['sites_sha256'], 'the gate file does not describe the array of ' + row['run_id'])
    out = {}
    for arm in ARMS:
        v = gate['arms'].get(arm, {}).get(PRIMARY, {}).get('verdict')
        refuse(v in GATE_VERDICTS, 'the gate file has no primary-window verdict for the %s arm' % arm)
        out[arm] = v
    return out


def window_block(rows, u, win, labelled, verdicts):
    """Questions 1 and 2 and the paired contrasts in one window. Labels only when `labelled`."""
    out = dict(window=win, role='decision' if labelled else 'horizon check, values and intervals only', question1={}, question2={}, paired_with_parent={},
               reference=dict(source='registered C reading, window ' + win, values={c: [float(x) for x in u[c]] for c in CONFIGS}, G_U=welch(u['AA-F'], u['AA-C'], 'G(U)')))
    cols, reasons = {}, {}
    for c in CONFIGS:
        for a in ARMS:
            cols[(c, a)], reasons[(c, a)] = column(rows, c, a, win)
    for c in CONFIGS:
        why = reasons[(c, 'near')] + reasons[(c, 'far')]
        if why:
            out['question1'][c] = dict(label='PLAN_INCOMPLETE', reasons=why)
        else:
            q = question1(cols[(c, 'near')], cols[(c, 'far')])
            q['by_batch'] = batches(q['tau'])
            q['arm_means'] = {a: t_interval(cols[(c, a)], 'arm mean') for a in ARMS}
            if not labelled:
                q['label'] = None
            out['question1'][c] = q
        out['paired_with_parent'][c] = {}
        for a in ARMS:
            if reasons[(c, a)]:
                out['paired_with_parent'][c][a] = dict(status='PLAN_INCOMPLETE', reasons=reasons[(c, a)])
            else:
                d = paired(cols[(c, a)], u[c], '%s %s minus U' % (c, a))
                d['by_batch'] = batches(d['values'])
                out['paired_with_parent'][c][a] = d
    for a in ARMS:
        why = reasons[('AA-C', a)] + reasons[('AA-F', a)]
        if why:
            out['question2'][a] = dict(absolute_gap='PLAN_INCOMPLETE', sign_agreement='PLAN_INCOMPLETE', reasons=why)
            continue
        q = question2(cols[('AA-F', a)], cols[('AA-C', a)], u['AA-F'], u['AA-C'])
        f, c = np.array(cols[('AA-F', a)]), np.array(cols[('AA-C', a)])
        uf, uc = np.array(u['AA-F']), np.array(u['AA-C'])
        q['by_batch'] = {b: dict(G_arm=float(f[s].mean() - c[s].mean()), G_U=float(uf[s].mean() - uc[s].mean()),
                                 H=float((f[s] - uf[s]).mean() - (c[s] - uc[s]).mean()), J=float((f[s] + uf[s]).mean() - (c[s] + uc[s]).mean()))
                         for b, s in (('A', slice(0, 3)), ('B', slice(3, 6)))}
        if labelled:
            q['geometry_gate'] = verdicts[a]
            q['interpretation'] = ('NOT_EVALUABLE' if q['absolute_gap'] == 'NOT_EVALUABLE_DEGENERATE_VARIANCE' else
                                   'NOT_SHOWN_REDUCED' if q['absolute_gap'] != 'ABSOLUTE_GAP_REDUCED' else
                                   'GAP_REDUCED_WITH_COMPARABLE_WFD_DISTANCE' if verdicts[a] == 'COMPARABLE' else 'GAP_REDUCED_UNDER_ACTUAL_BIAS_ONLY')
        else:
            q['absolute_gap'] = q['sign_agreement'] = None
        out['question2'][a] = q
    return out


def evaluate(values, gate, binding=BINDING, binding_pin=BINDING_SHA, results=C_RESULTS, results_pin=C_RESULTS_SHA, check_recorded=True):
    table = parents(binding, binding_pin)
    rows, missing = assemble(values, table)
    verdicts = gate_verdicts(gate, rows)
    u_main = reference_table(PRIMARY, table, results, results_pin)
    g_u = check_recorded_reference(u_main) if check_recorded else welch(u_main['AA-F'], u_main['AA-C'], 'G(U)')
    refuse(g_u['value'] > 0, 'reference orientation: G(U) is not positive')
    result = dict(schema=SCHEMA, sample_unit='six common starts per configuration (A p1-p3, B p1-p3); frames add no degrees of freedom',
                  start_order=['%s p%d' % s for s in STARTS], planned_runs=24, rows_given=len(values['runs']), missing_runs=missing,
                  pinned=dict(parent_binding_sha256=binding_pin, registered_C_reading_sha256=results_pin, entry_sha256=sha(__file__)),
                  geometry_gate=verdicts, primary=window_block(rows, u_main, PRIMARY, True, verdicts),
                  horizon_check=window_block(rows, reference_table(HORIZON, table, results, results_pin), HORIZON, False, verdicts), half_windows={},
                  notes=['intervals are the planned single inferences; no simultaneous confidence over the study is claimed',
                         'NOT_SHOWN_REDUCED is not equivalence and not evidence of an unchanged gap; UNRESOLVED gives no bound on the effect',
                         'the shifted window is a horizon check with its own registered U; half windows have no U of their own and give tau only',
                         'a reduced gap under the intervention does not identify the natural population difference as a mediator'])
    for win in HALVES:
        block = {}
        for c in CONFIGS:
            near, why_n = column(rows, c, 'near', win)
            far, why_f = column(rows, c, 'far', win)
            if why_n or why_f:
                block[c] = dict(status='NOT_AVAILABLE', reasons=why_n + why_f)
            else:
                q = question1(near, far)
                q['label'] = None
                block[c] = q
        result['half_windows'][win] = block
    return result


# ---------------------------------------------------------------- output

def fmt(x, d=4):
    return '—' if x is None else ('%+.' + str(d) + 'f') % x


def interval(r, key='value'):
    return '%s [%s, %s]' % (fmt(r[key]), fmt(r['lo']), fmt(r['hi']))


def markdown(r):
    L = ['# Conformational intervention: statistical readout', '', 'The sample unit is the six shared starts of each configuration (A p1–p3, B p1–p3); the number of frames adds no degrees of freedom. Intervals are prespecified single-comparison inferences; no study-wide simultaneous confidence is claimed.', '']
    if r['missing_runs']:
        L += ['**Plan incomplete**: %d missing: ' % len(r['missing_runs']) + '; '.join('%s %s %s p%d' % (m['configuration'], m['arm'], m['batch'], m['packing']) for m in r['missing_runs']), '']
    for block, title in ((r['primary'], 'original primary window (used for judgment)'), (r['horizon_check'], 'shifted window (horizon check, values and intervals only)')):
        L += ['## ' + title, '', 'unrestrained reference G(U) = ' + interval(block['reference']['G_U']) + ' (registered readout, same window).', '',
              '### Question 1: τ = Δ′(near) − Δ′(separated)', '', '| configuration | six τ | mean [95% interval] | SD | neg/pos | batch A mean | batch B mean | conclusion |', '|---|---|---|---|---|---|---|---|']
        for c in CONFIGS:
            q = block['question1'][c]
            if q.get('label') == 'PLAN_INCOMPLETE':
                L.append('| %s | — | — | — | — | — | — | PLAN_INCOMPLETE: %s |' % (c, '; '.join(q['reasons'])))
            else:
                L.append('| %s | %s | %s | %.4f | %d/%d | %s | %s | %s |' % (c, ' '.join(fmt(x, 3) for x in q['tau']), interval(q, 'mean'), q['sd'], q['negative'], q['positive'],
                                                                         fmt(q['by_batch']['A']['mean']), fmt(q['by_batch']['B']['mean']), q['label'] or '(not labelled)'))
        L += ['', '### Paired differences with the parent run (report only)', '', '| configuration | arm | six differences | mean [95% interval] | neg/pos |', '|---|---|---|---|---|']
        for c in CONFIGS:
            for a in ARMS:
                d = block['paired_with_parent'][c][a]
                L.append('| %s | %s − U | — | PLAN_INCOMPLETE | — |' % (c, a) if 'status' in d else
                         '| %s | %s − U | %s | %s | %d/%d |' % (c, a, ' '.join(fmt(x, 3) for x in d['values']), interval(d, 'mean'), d['negative'], d['positive']))
        L += ['', '### Question 2: configuration difference G = mean[AA-F] − mean[AA-C]', '', '| arm | G(arm) | H = G(arm) − G(U) | J = G(arm) + G(U) | absolute gap | sign | geometry gate | usable scope of interpretation |', '|---|---|---|---|---|---|---|---|']
        for a in ARMS:
            q = block['question2'][a]
            if q.get('absolute_gap') == 'PLAN_INCOMPLETE':
                L.append('| %s | — | — | — | PLAN_INCOMPLETE | — | — | %s |' % (a, '; '.join(q['reasons'])))
            else:
                L.append('| %s | %s | %s | %s | %s | %s | %s | %s |' % (a, interval(q['G_arm']), interval(q['H']), interval(q['J']), q['absolute_gap'] or '(not labelled)',
                                                                       q['sign_agreement'] or '(not labelled)', q.get('geometry_gate', '—'), q.get('interpretation', '—')))
        L.append('')
    L += ['## τ in the first and second halves of the original primary window (stability check only)', '']
    for win, block in r['half_windows'].items():
        for c in CONFIGS:
            q = block[c]
            L.append('- %s %s: %s' % (win, c, 'not available' if 'status' in q else 'mean %s, six τ: %s' % (interval(q, 'mean'), ' '.join(fmt(x, 3) for x in q['tau']))))
    L += ['', 'Note: intervals are prespecified single-comparison inferences; no study-wide simultaneous confidence is claimed; NOT_SHOWN_REDUCED is not equivalence, nor evidence that the difference is unchanged; UNRESOLVED gives no bound on the effect; '
          'the shifted window uses its own registered reference and serves only as a horizon check; the half windows have no same-window reference and give τ only; a smaller configuration difference under intervention does not amount to identifying a mediating role of the natural conformational populations.', '']
    return '\n'.join(L)


# ---------------------------------------------------------------- self-test

def fixture(table, near_shift, far_shift, u, extra=None):
    """Synthetic rows: near = U + near_shift[configuration], far = U + far_shift[configuration], per start."""
    by = {v: k for k, v in table.items()}
    runs = []
    for c in CONFIGS:
        for a, shift in (('near', near_shift), ('far', far_shift)):
            for i, (b, p) in enumerate(STARTS):
                val = u[c][i] + shift[c][i]
                runs.append(dict(run_id='ciaa__X24Y08__%s__%s__%s__p%d' % (c.replace('-', '_'), a.upper(), b, p), parent_run_id=by[(c, b, p)], configuration=c, arm=a, batch=b, packing=p,
                                 sites_sha256=hashlib.sha256(('%s%s%s%d' % (c, a, b, p)).encode()).hexdigest(),
                                 windows={w: dict(delta_prime=val, status='REPORTABLE') for w in (PRIMARY, HORIZON) + HALVES}))
    doc = dict(schema='ci-values-v1', runs=runs)
    if extra:
        extra(doc)
    return doc


def gate_for(doc, near='COMPARABLE', far='COMPARABLE'):
    return dict(schema='ci-geometry-gate-v1', runs={r['run_id']: dict(sites_sha256=r['sites_sha256']) for r in doc['runs']},
                arms={'near': {PRIMARY: dict(verdict=near)}, 'far': {PRIMARY: dict(verdict=far)}})


def self_test():
    import copy
    import warnings
    table = parents()
    u = reference_table(PRIMARY, table)
    checks = []

    def ok(name, cond):
        checks.append((name, bool(cond)))

    def rejected(fn, reason=None):
        """True only when the call is refused, and (when given) refused for the stated reason."""
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                fn()
        except Rejected as r:
            return reason is None or reason in str(r)
        except Exception:
            return False
        return False

    def no_nan(obj):
        try:
            json.dumps(obj, allow_nan=False)
            return True
        except ValueError:
            return False

    rng = np.random.default_rng(20261120)
    noise = lambda s: {c: rng.normal(0, s, 6) for c in CONFIGS}
    add = lambda a, b: {c: np.asarray(a[c]) + np.asarray(b[c]) for c in CONFIGS}
    const = lambda xc, xf: {'AA-C': np.full(6, xc), 'AA-F': np.full(6, xf)}

    # 1. the reviewed numeric core gives the same numbers on ordinary input
    spec = importlib.util.spec_from_file_location('reviewed_core', HERE / 'intervention_stats.py')
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    ok('reviewed core unchanged', sha(HERE / 'intervention_stats.py').startswith('841f2c28'))
    a_f, a_c = np.asarray(u['AA-F']) + rng.normal(-0.05, 0.03, 6), np.asarray(u['AA-C']) + rng.normal(0.02, 0.03, 6)
    q_new, q_old = question2(a_f, a_c, u['AA-F'], u['AA-C']), old.question2(a_f, a_c, u['AA-F'], u['AA-C'])
    ok('question 2 equals the reviewed core', all(abs(q_new[k][f] - q_old[k][f]) < 1e-12 for k in ('G_arm', 'G_U', 'H', 'J') for f in ('value', 'lo', 'hi', 'df'))
       and q_new['absolute_gap'] == q_old['absolute_gap'])
    n1, n2 = rng.normal(-0.1, 0.05, 6), rng.normal(0.1, 0.05, 6)
    q1n, q1o = question1(n1, n2), old.question1(n1, n2)
    ok('question 1 equals the reviewed core', all(abs(q1n[k] - q1o[k]) < 1e-12 for k in ('mean', 'sd', 'lo', 'hi')) and q1n['label'] == q1o['label'])
    # 2. intervals against a second code path (scipy's own confidence intervals)
    ci = stats.ttest_1samp(n1 - n2, 0).confidence_interval(0.95)
    ok('t interval equals scipy', abs(q1n['lo'] - ci.low) < 1e-12 and abs(q1n['hi'] - ci.high) < 1e-12)
    ci = stats.ttest_ind(a_f - np.asarray(u['AA-F']), a_c - np.asarray(u['AA-C']), equal_var=False).confidence_interval(0.95)
    ok('Welch interval of H equals scipy', abs(q_new['H']['lo'] - ci.low) < 1e-12 and abs(q_new['H']['hi'] - ci.high) < 1e-12)
    ok('H and J identities', abs(q_new['H']['value'] - (q_new['G_arm']['value'] - q_new['G_U']['value'])) < 1e-12
       and abs(q_new['J']['value'] - (q_new['G_arm']['value'] + q_new['G_U']['value'])) < 1e-12)
    # 3. ST1 shape and missing runs
    ok('ST1 six against one is refused', rejected(lambda: question1(np.arange(6) / 100, [0])))
    ok('ST1 five values refused in the core', rejected(lambda: question2([.04] * 5, [.01] * 5, [.1] * 5, [-.1] * 5)))
    ok('ST1 two-dimensional input refused', rejected(lambda: question1(np.zeros((6, 1)), np.zeros(6))))
    ok('ST1 scalar refused', rejected(lambda: question1(0.1, np.zeros(6))))
    # 4. ST2 non-finite and non-numeric
    for bad in (float('nan'), float('inf'), None, True, '0.1'):
        ok('ST2 %r refused in the core' % (bad,), rejected(lambda bad=bad: question1([bad, 0, 0, 0, 0, 0], [0.1, 0.2, 0.1, 0.3, 0.2, 0.1])))
    # 5. ST3 degenerate variance has its own exit and writes no NaN
    q = question2([.0625] * 6, [.03125] * 6, [.25] * 6, [-.25] * 6)
    ok('ST3 zero variance has an explicit exit', q['absolute_gap'] == 'NOT_EVALUABLE_DEGENERATE_VARIANCE' and q['sign_agreement'] == 'NOT_EVALUABLE_DEGENERATE_VARIANCE' and no_nan(q))
    q = question1([0.1] * 6, [0.3] * 6)
    ok('ST3 identical tau has an explicit exit', q['label'] == 'NOT_EVALUABLE_DEGENERATE_VARIANCE' and no_nan(q))
    # 6. ST5 no automatic flip
    ok('ST5 negative reference refused', rejected(lambda: question2([-.05, -.06, -.04, -.08, -.03, -.07], [.01, .03, .02, .04, .02, .05],
                                                                   [-.10, -.12, -.08, -.13, -.09, -.11], [.03, .04, .02, .06, .01, .05]), 'reference orientation'))
    # 7. a legal fixed input with known verdicts, through the whole entry
    shrink = fixture(table, add(const(0.0, -0.10), noise(0.01)), add(const(0.10, 0.02), noise(0.01)), u)   # near: AA-F moves down 0.10; far: AA-C up 0.10
    r = evaluate(shrink, gate_for(shrink, far='NOT_COMPARABLE'))
    ok('fixed input: question 1 supported in both configurations', all(r['primary']['question1'][c]['label'] == 'SUPPORTED' for c in CONFIGS))
    ok('fixed input: both arms reduced', all(r['primary']['question2'][a]['absolute_gap'] == 'ABSOLUTE_GAP_REDUCED' for a in ARMS))
    ok('gate carried: comparable arm', r['primary']['question2']['near']['interpretation'] == 'GAP_REDUCED_WITH_COMPARABLE_WFD_DISTANCE')
    ok('gate carried: non-comparable arm', r['primary']['question2']['far']['interpretation'] == 'GAP_REDUCED_UNDER_ACTUAL_BIAS_ONLY')
    ok('horizon window carries no label', all(r['horizon_check']['question1'][c]['label'] is None for c in CONFIGS)
       and all(r['horizon_check']['question2'][a]['absolute_gap'] is None for a in ARMS))
    ok('horizon window uses its own U', r['horizon_check']['reference']['values'] != r['primary']['reference']['values'])
    ok('paired contrasts reported', abs(r['primary']['paired_with_parent']['AA-F']['near']['mean'] + 0.10) < 0.02 and len(r['primary']['paired_with_parent']['AA-C']['far']['by_batch']['B']['values']) == 3)
    ok('output has no NaN', no_nan(r) and isinstance(markdown(r), str))
    ok('recorded reference reproduced', abs(r['primary']['reference']['G_U']['value'] - 0.1211) < 5e-5)
    grow = fixture(table, add(const(0.0, 0.10), noise(0.01)), add(const(-0.10, 0.10), noise(0.01)), u)
    r2 = evaluate(grow, gate_for(grow))
    ok('fixed input: a larger gap is not labelled reduced', all(r2['primary']['question2'][a]['absolute_gap'] == 'NOT_SHOWN_REDUCED' for a in ARMS))
    over = fixture(table, add(const(0.0, -0.40), noise(0.01)), add(const(0.0, 0.0), noise(0.01)), u)
    ok('fixed input: an overshoot past zero is not labelled reduced', evaluate(over, gate_for(over))['primary']['question2']['near']['absolute_gap'] == 'NOT_SHOWN_REDUCED')
    # 8. ST4 identity: order does not matter, pairing errors are refused
    shuffled = copy.deepcopy(shrink)
    rng.shuffle(shuffled['runs'])
    rs = evaluate(shuffled, gate_for(shuffled, far='NOT_COMPARABLE'))
    ok('ST4 row order does not change the result', json.dumps(rs['primary'], sort_keys=True) == json.dumps(r['primary'], sort_keys=True))

    def tamper(fn, reason):
        doc = copy.deepcopy(shrink)
        fn(doc)
        return rejected(lambda: evaluate(doc, gate_for(doc)), reason)

    def swap_parents(d):
        d['runs'][0]['parent_run_id'], d['runs'][1]['parent_run_id'] = d['runs'][1]['parent_run_id'], d['runs'][0]['parent_run_id']
    ok('ST4 swapped parents refused', tamper(swap_parents, 'differs from its parent'))
    ok('ST4 repeated run id refused', tamper(lambda d: d['runs'].__setitem__(1, dict(d['runs'][1], run_id=d['runs'][0]['run_id'])), 'repeated'))
    ok('ST4 repeated row for one start refused', tamper(lambda d: d['runs'].append(dict(d['runs'][0], run_id='copy')), 'two rows for the same'))
    ok('ST4 foreign parent refused', tamper(lambda d: d['runs'][0].__setitem__('parent_run_id', 'hetaa__X08Y24__AA_C__N32__HIGH__A__p1'), 'outside the twelve bound parents'))
    ok('ST4 parent of the other configuration refused', tamper(lambda d: d['runs'][0].__setitem__('parent_run_id', d['runs'][-1]['parent_run_id']), 'differs from its parent'))
    ok('ST4 caller-supplied U refused', tamper(lambda d: d.__setitem__('U', {'AA-C': [0] * 6}), 'must not carry unrestrained values'))
    ok('ST2 NaN in a row refused', tamper(lambda d: d['runs'][3]['windows'][PRIMARY].__setitem__('delta_prime', float('nan')), 'not a finite real number'))
    ok('ST2 missing value in a row refused', tamper(lambda d: d['runs'][3]['windows'][PRIMARY].__setitem__('delta_prime', None), 'not a finite real number'))
    ok('ST4 gate of other arrays refused', rejected(lambda: evaluate(shrink, gate_for(fixture(table, const(0, 0), const(0, 0), u, lambda d: d['runs'][0].__setitem__('sites_sha256', '0' * 64)))), 'does not describe the array'))
    ok('gate file required', rejected(lambda: evaluate(shrink, None), 'geometry gate file'))
    ok('ST4 another reference file refused', rejected(lambda: evaluate(shrink, gate_for(shrink), results=BINDING), 'not the pinned file'))
    # 9. plan incomplete: no label from fewer than six starts, other questions unaffected
    five = copy.deepcopy(shrink)
    gone = five['runs'].pop(0)
    r5 = evaluate(five, gate_for(five))
    ok('missing run gives PLAN_INCOMPLETE where it matters', r5['primary']['question1'][gone['configuration']]['label'] == 'PLAN_INCOMPLETE'
       and r5['primary']['question2'][gone['arm']]['absolute_gap'] == 'PLAN_INCOMPLETE' and len(r5['missing_runs']) == 1)
    other_c, other_a = [c for c in CONFIGS if c != gone['configuration']][0], [a for a in ARMS if a != gone['arm']][0]
    ok('missing run leaves the other questions as they were', r5['primary']['question1'][other_c]['label'] == 'SUPPORTED' and r5['primary']['question2'][other_a]['absolute_gap'] == 'ABSOLUTE_GAP_REDUCED')
    low = copy.deepcopy(shrink)
    low['runs'][5]['windows'][PRIMARY] = dict(delta_prime=None, status='LOW_CONTACT_OPPORTUNITY')
    rl = evaluate(low, gate_for(low))
    ok('non-reportable run gives PLAN_INCOMPLETE', rl['primary']['question1'][low['runs'][5]['configuration']]['label'] == 'PLAN_INCOMPLETE' and no_nan(rl))
    failed = [n for n, c in checks if not c]
    print('self-test %d of %d' % (len(checks) - len(failed), len(checks)) + ('' if not failed else '; FAILED: ' + '; '.join(failed)))
    return not failed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--values', type=Path)
    ap.add_argument('--gate', type=Path)
    ap.add_argument('--out', type=Path)
    ap.add_argument('--self-test', action='store_true')
    a = ap.parse_args(argv)
    if a.self_test:
        return 0 if self_test() else 1
    if not (a.values and a.gate and a.out):
        ap.error('--values, --gate and --out are required')
    try:
        refuse(a.gate.is_file(), 'the geometry gate file does not exist: ' + str(a.gate))
        result = evaluate(json.loads(a.values.read_text()), json.loads(a.gate.read_text()))
        result['inputs'] = dict(values_sha256=sha(a.values), gate_sha256=sha(a.gate))
    except Rejected as r:
        print(json.dumps({'status': 'REFUSED', 'reason': str(r)}, ensure_ascii=False))
        return 3
    a.out.mkdir(parents=True, exist_ok=False)
    with (a.out / 'RESULTS.json').open('x') as fh:
        json.dump(result, fh, ensure_ascii=False, indent=1, allow_nan=False)
        fh.write('\n')
    (a.out / 'RESULTS.md').write_text(markdown(result), encoding='utf-8')
    print(json.dumps({'status': 'WRITTEN', 'missing_runs': len(result['missing_runs'])}))
    return 0


if __name__ == '__main__':
    sys.exit(main())
