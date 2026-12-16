#!/usr/bin/env python3
"""Readings and labels for the hetero WFD/WDF boxes (design C v0.3, sections 3 to 5).

  hetero_readout.py --arm (AA|CG) --tables DIR [DIR ...] --out DIR --locks DIR --collected DIR [--row3 RESULTS.json]

Input: one TABLES.npz + TABLES.json per run (hetero_tables.py of this folder). Output: DIR/RESULTS.json and DIR/RESULTS.md.
Every table is first passed through hetero_tables.gate_tables(), before any table is opened. The readout takes every
planned run of the arm that was read and no other. The AA arm needs --row3, the pure-system read that gives the
numerical reference B' (sha256 pinned in KNOWN_INPUTS.json).

X = WFD (the two aromatic residues adjacent), Y = WDF (one residue apart). Site 1 of both is Trp, site 2 is Phe.
Hetero record pool: X focal, Y partner. Unit of analysis: the packing (run). Nothing here is a significance test.

  The only reading with a direction label is Delta' = q(Y dual) - q(X dual) in the hetero pool (design 3.2).
  unit (5.1)            configuration x composition x window x batch, three packings: ALL_POSITIVE, ALL_NEGATIVE, UNRESOLVED,
                        or LOW_CONTACT_OPPORTUNITY / NOT_ESTIMABLE / PLAN_INCOMPLETE
  configuration (5.2)   AA arm, per composition and window, from the two batches: POSITIVE (both units all positive), NEGATIVE,
                        BATCHES_DISAGREE, otherwise the reason codes of the batches are kept (no single "unresolved")
  joint table (5.3)     AA arm, primary window, one table per composition: which of the three extrapolation rules is
                        compatible with both force fields. The two compositions are neither merged nor chosen between.
  matched CG arm (4)    the unit label is set against the registered expectation Delta' > 0; no joint table.
Everything else (landing-site split, partner-type differences, g, two-on-two, three-edge share, successors, O, contact
opportunities, ring geometry, six-run summaries) is reported with values and raw signs only.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SCHEMA = 'hetero-c-readout-v1'
X, Y = 'WFD', 'WDF'
HET = 'X>Y'
PLANNED = 3
PACKINGS = ('p1', 'p2', 'p3')
PRIMARY = 'main'
DIRECTIONAL = ('POSITIVE', 'NEGATIVE')
# Sign of Delta' each extrapolation rule gives, per force field (design C section 4; locked 2026-11-10/11).
RULES = {1: 'arrangement class', 2: 'pure-system inter-site distance', 3: 'pure-system two-site use'}
RULE_SIGN = {'AA_C': {1: +1, 2: -1, 3: -1}, 'AA_F': {1: +1, 2: -1, 3: +1}}
CG_EXPECTATION = +1                      # newly registered analogy, not a replication (design C section 4)
ZH = {'ALL_POSITIVE': 'all positive', 'ALL_NEGATIVE': 'all negative', 'UNRESOLVED': 'unresolved', 'LOW_CONTACT_OPPORTUNITY': 'low contact opportunity', 'NOT_ESTIMABLE': 'not estimable',
      'PLAN_INCOMPLETE': 'plan incomplete', 'POSITIVE': 'positive', 'NEGATIVE': 'negative', 'BATCHES_DISAGREE': 'batch directions disagree', 'NOT_DIRECTIONAL': 'cannot be determined'}


def load_tables_module():
    spec = importlib.util.spec_from_file_location('hetero_tables', HERE / 'hetero_tables.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def need(ok, why):
    if not bool(ok):
        raise AssertionError(why)


def status(D, n_t):
    return 'NOT_ESTIMABLE' if D == 0 else 'LOW_CONTACT_OPPORTUNITY' if D < n_t else 'REPORTABLE'


def diff(a, b):
    return None if a is None or b is None else a - b


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


def window_readings(H, static, n_t):
    """Shares of the contact records of every pair type, Delta' with its landing-site split, and the report-only readings."""
    D, q, by_mask = {}, {}, {}
    for i, ty in enumerate(H.TYPES):
        D[ty] = int(static[i][1:].sum())
        q[ty] = {c: (None if D[ty] == 0 else float(static[i][list(m)].sum() / D[ty])) for c, m in H.CLASSES.items()}
        by_mask[ty] = None if D[ty] == 0 else [float(static[i][m] / D[ty]) for m in range(16)]
    need(D['X>Y'] == D['Y>X'], 'hetero_pool_counted_from_both_sides')
    g = {ty: None if D[ty] == 0 else q[ty]['SAME'] + q[ty]['CROSS'] + q[ty]['E3'] + q[ty]['E4'] for ty in H.TYPES}
    two = {ty: None if D[ty] == 0 else q[ty]['SAME'] + q[ty]['CROSS'] for ty in H.TYPES}
    het, m = q[HET], by_mask[HET]
    delta = diff(het['PARTNER2'], het['FOCAL2'])
    landing = None if m is None else {'Y_dual_on_X_Trp_mask3': m[3], 'Y_dual_on_X_Phe_mask12': m[12], 'X_dual_on_Y_Trp_mask5': m[5], 'X_dual_on_Y_Phe_mask10': m[10],
                                      'delta_on_Trp': m[3] - m[5], 'delta_on_Phe': m[12] - m[10]}
    if delta is not None:
        need(abs(delta - (landing['delta_on_Trp'] + landing['delta_on_Phe'])) < 1e-12 and abs(q['Y>X']['FOCAL2'] - het['PARTNER2']) < 1e-12, 'delta_identity')
    report = {'partner_type_Y': diff(q['Y>X']['FOCAL2'], q['Y>Y']['FOCAL2']),        # q_dual(Y on X partners) - q_dual(Y on Y partners)
              'partner_type_X': diff(het['FOCAL2'], q['X>X']['FOCAL2']),             # q_dual(X on Y partners) - q_dual(X on X partners)
              'three_edge_share_hetero': het['E3'], 'g_hetero_minus_g_YY': diff(g[HET], g['Y>Y']), 'g_hetero_minus_g_XX': diff(g[HET], g['X>X']),
              'two_on_two_X_on_Y_minus_on_X': diff(two[HET], two['X>X']), 'two_on_two_Y_on_X_minus_on_Y': diff(two['Y>X'], two['Y>Y'])}
    return {'D': D, 'q': q, 'g': g, 'two_on_two': two, 'delta_prime': delta, 'landing': landing, 'report_only': report,
            'status': status(D[HET], n_t), 'denominator_status': {ty: status(D[ty], n_t) for ty in H.TYPES}}


def successor(H, np, T):
    """Specified end-point successors in the hetero pool (X>Y orientation: Y dual = partner double, X dual = focal double)."""
    c = H.CLASSES

    def frac(rows, cols):
        starts, hits = int(T[list(rows)].sum()), int(T[np.ix_(list(rows), list(cols))].sum())
        return {'starts': starts, 'hits': hits, 'share': None if starts == 0 else hits / starts}
    return {'one_edge_to_Y_dual': frac(c['E1'], c['PARTNER2']), 'one_edge_to_X_dual': frac(c['E1'], c['FOCAL2']),
            'Y_dual_to_three_edge': frac(c['PARTNER2'], c['E3']), 'X_dual_to_three_edge': frac(c['FOCAL2'], c['E3']),
            'Y_dual_kept_as_class': frac(c['PARTNER2'], c['PARTNER2']), 'X_dual_kept_as_class': frac(c['FOCAL2'], c['FOCAL2'])}


def species_O(np, I, U, species):
    """O in its original form on this grid: per frame the mean of I/U over the peptides of one species with U > 0, then the mean over frames."""
    out = {}
    for name in (X, Y):
        cols = [i for i, s in enumerate(species) if s == name]
        if not cols:
            out[name] = None
            continue
        i, u = I[:, cols].astype(float), U[:, cols].astype(float)
        valid = u > 0
        frame = np.where(valid, i / np.where(valid, u, 1.0), 0.0).sum(1) / np.maximum(valid.sum(1), 1)
        used = valid.any(1)
        out[name] = {'value': float(frame[used].mean()) if used.any() else None, 'frames_used': int(used.sum()), 'frames': int(len(used))}
    return out


def read_run(H, np, folder, meta, seen):
    """Open the tables of one gated run. Identity is taken from inside TABLES.npz; the sidecar must agree with it and with
    the registered configuration, otherwise the run is refused."""
    with np.load(Path(folder) / 'TABLES.npz', allow_pickle=False) as z:
        arrays = {k: z[k] for k in z.files}
    inside = {k: str(arrays[k]) for k in ('run_id', 'arm', 'kind', 'sites_sha256', 'species_source', 'program_sha256')}
    cfg = H.ARMS[inside['arm']]
    H.req(inside['run_id'] == meta.get('run_id') and inside['arm'] == meta.get('arm') and inside['kind'] == seen['kind']
          and inside['sites_sha256'] == seen['sites_sha256'] and inside['program_sha256'] == meta.get('program_sha256'),
          'the sidecar TABLES.json does not describe the tables it lies next to: ' + str(folder))
    H.req(meta.get('windows') == list(cfg['windows']) and meta.get('lags') == cfg['lags'] and meta.get('n_t') == cfg['n_t']
          and meta.get('types') == list(H.TYPES) and meta.get('classes') == {k: list(v) for k, v in H.CLASSES.items()}
          and meta.get('identity') == H.parse_run_id(inside['run_id']) and meta.get('fixture') is False,
          'the sidecar TABLES.json differs from the registered configuration: ' + str(folder))
    H.req(not inside['species_source'].startswith('pseudo'), 'tables with pseudo labels are not summarised: ' + str(folder))
    return inside['arm'], inside['run_id'], arrays


def per_run(H, np, arm, run_id, arrays):
    """Readings of one run. Windows, lags and n_t are those of the registered program; nothing is taken from a sidecar."""
    cfg, identity = H.ARMS[arm], H.parse_run_id(run_id)
    species = [str(s) for s in arrays['species']]
    nx = sum(s == X for s in species)
    need(len(species) == H.N and set(species) <= set(H.SEQ_CODE), 'species')
    need(identity['composition'] == 'X%02dY%02d' % (nx, H.N - nx), 'composition_ne_run_id')
    out = {'run_id': run_id, 'identity': identity, 'n_WFD': nx, 'n_WDF': H.N - nx, 'windows': {}}
    for win in cfg['windows']:
        r = window_readings(H, arrays['static__' + win], cfg['n_t'])
        opp = arrays['opp__' + win]
        r['opportunity'] = {}
        for i, ty in enumerate(H.TYPES):
            row = dict(zip(H.OPP_FIELDS, (int(v) for v in opp[i])))
            total = row['possible_ordered_pairs'] * row['times']
            row['contact_frequency'] = row['contact_records'] / total if total else None
            r['opportunity'][ty] = row
        r['successor'] = {lag: successor(H, np, arrays['succ__%s__%s' % (win, lag)][1]) for lag in cfg['lags']}
        r['O_by_species'] = species_O(np, arrays['I__' + win], arrays['U__' + win], species)
        if 'geomSum__' + win in arrays:
            s = arrays['geomSum__' + win]
            r['dual_contact_geometry'] = {ty: {'edges': int(s[i, 0]), 'mean_ring_centre_distance_nm': float(s[i, 1] / s[i, 0]) if s[i, 0] else None,
                                               'mean_ring_plane_angle_degree': float(s[i, 2] / s[i, 0]) if s[i, 0] else None,
                                               'distance_histogram': [int(v) for v in arrays['geomDist__' + win][i]],
                                               'angle_histogram': [int(v) for v in arrays['geomAngle__' + win][i]]} for i, ty in enumerate(H.TYPES)}
        out['windows'][win] = r
    return out


# ---------------------------------------------------------------- labels (design C 5.1 to 5.3)

def unit_label(values, states, missing):
    need(len(values) <= PLANNED, 'more_runs_than_planned_packings')
    if missing or len(values) != PLANNED:
        return 'PLAN_INCOMPLETE'
    if 'NOT_ESTIMABLE' in states or any(v is None for v in values):
        return 'NOT_ESTIMABLE'
    if 'LOW_CONTACT_OPPORTUNITY' in states:
        return 'LOW_CONTACT_OPPORTUNITY'
    return 'ALL_POSITIVE' if all(v > 0 for v in values) else 'ALL_NEGATIVE' if all(v < 0 for v in values) else 'UNRESOLVED'


def configuration_label(batch_labels):
    """Design C 5.2, from the unit labels of the batches of one configuration, composition and window."""
    found = sorted(set(batch_labels.values()))
    if found == ['ALL_POSITIVE']:
        return 'POSITIVE'
    if found == ['ALL_NEGATIVE']:
        return 'NEGATIVE'
    if found == ['ALL_NEGATIVE', 'ALL_POSITIVE']:
        return 'BATCHES_DISAGREE'
    return 'NOT_DIRECTIONAL'            # the reason codes of the batches are reported next to it and are not merged


def joint_row(label_c, label_f):
    """Design C 5.3: the rules compatible with both force fields, for one composition."""
    signs = {'POSITIVE': +1, 'NEGATIVE': -1}
    if label_c in DIRECTIONAL and label_f in DIRECTIONAL:
        rules = [k for k in RULES if RULE_SIGN['AA_C'][k] == signs[label_c] and RULE_SIGN['AA_F'][k] == signs[label_f]]
        need(len(rules) <= 1, 'joint_table')
        return {'row': 'BOTH_DIRECTIONAL', 'rules_compatible_with_both': rules,
                'statement': ('only rule %d (%s)' % (rules[0], RULES[rules[0]])) if rules else 'none of the three rules'}
    if label_c in DIRECTIONAL or label_f in DIRECTIONAL:
        cfg, lab = ('AA_C', label_c) if label_c in DIRECTIONAL else ('AA_F', label_f)
        return {'row': 'ONE_DIRECTIONAL', 'directional_configuration': cfg,
                'rules_compatible_with_that_configuration': [k for k in RULES if RULE_SIGN[cfg][k] == signs[lab]],
                'statement': 'the judgment of %s is kept; the other force field counts neither for nor against' % cfg.replace('_', '-')}
    return {'row': 'NEITHER_DIRECTIONAL', 'statement': 'not discriminated; the reason codes are listed'}


def unit_key(identity):
    return identity['configuration'], identity['composition'], identity['batch']


def expected_units(H, rows, arm):
    out = {}
    for rid in H.planned(rows, arm):
        out.setdefault(unit_key(H.parse_run_id(rid)), []).append(rid)
    need(all(len(v) == PLANNED for v in out.values()), 'run_list_units_ne_three_packings')
    return out


def build_units(runs, windows, expected=None, absent=None):
    expected, absent = expected or {}, absent or {}
    groups = {}
    for r in runs:
        groups.setdefault(unit_key(r['identity']), []).append(r)
    for key, members in groups.items():
        packs = [m['identity']['packing'] for m in members]
        need(len(set(packs)) == len(packs) and set(packs) <= set(PACKINGS), 'unit_packings_not_the_planned_ones:%s' % (key,))
        need(not expected or (key in expected and {m['run_id'] for m in members} <= set(expected[key])), 'run_outside_the_planned_units:%s' % (key,))
        members.sort(key=lambda r: r['identity']['packing'])
    units = []
    for key in sorted(set(groups) | set(expected), key=lambda k: tuple(str(x) for x in k)):
        cfg, comp, batch = key
        members = groups.get(key, [])
        gone = [{'run_id': rid, **absent.get(rid, {'state': 'NOT_GIVEN'})} for rid in sorted(set(expected.get(key, [])) - {m['run_id'] for m in members})]
        for win in windows:
            values = [m['windows'][win]['delta_prime'] for m in members]
            states = [m['windows'][win]['status'] for m in members]
            units.append({'reading': 'delta_prime', 'configuration': cfg, 'composition': comp, 'batch': batch, 'window': win,
                          'runs': [m['run_id'] for m in members], 'missing_runs': gone, 'values': values, 'run_status': states,
                          'on_Trp': [None if m['windows'][win]['landing'] is None else m['windows'][win]['landing']['delta_on_Trp'] for m in members],
                          'on_Phe': [None if m['windows'][win]['landing'] is None else m['windows'][win]['landing']['delta_on_Phe'] for m in members],
                          'mean': mean(values), 'label': unit_label(values, states, gone)})
    return units


def configurations(units, windows):
    """Design C 5.2 for every configuration, composition and window; batches None (matched CG) give the unit label itself."""
    table = {}
    for u in units:
        table.setdefault((u['configuration'], u['composition'], u['window']), {})[u['batch'] or '-'] = u['label']
    out = []
    for (cfg, comp, win), batches in sorted(table.items()):
        out.append({'configuration': cfg, 'composition': comp, 'window': win, 'batch_labels': batches, 'label': configuration_label(batches),
                    'role': 'judgment' if win == PRIMARY else 'horizon check'})
    return out


def joint_tables(config_rows):
    out = []
    for comp in sorted({c['composition'] for c in config_rows}):
        for win in sorted({c['window'] for c in config_rows}, key=lambda w: w != PRIMARY):
            lab = {c['configuration']: c for c in config_rows if c['composition'] == comp and c['window'] == win}
            if set(lab) != {'AA_C', 'AA_F'}:
                continue
            out.append({'composition': comp, 'window': win, 'role': 'judgment' if win == PRIMARY else 'horizon check',
                        'AA_C': lab['AA_C']['label'], 'AA_C_batches': lab['AA_C']['batch_labels'], 'AA_F': lab['AA_F']['label'],
                        'AA_F_batches': lab['AA_F']['batch_labels'], **joint_row(lab['AA_C']['label'], lab['AA_F']['label'])})
    return out


def six_run_summary(runs, windows):
    """Design C 5.5 (report only): per configuration, composition and window the Delta' of all runs: mean, range, runs > 0."""
    groups = {}
    for r in runs:
        for win in windows:
            groups.setdefault((r['identity']['configuration'], r['identity']['composition'], win), []).append(r['windows'][win]['delta_prime'])
    out = []
    for (cfg, comp, win), v in sorted(groups.items()):
        v = [x for x in v if x is not None]
        out.append({'configuration': cfg, 'composition': comp, 'window': win, 'runs': len(v), 'mean': mean(v), 'min': min(v) if v else None,
                    'max': max(v) if v else None, 'runs_positive': sum(x > 0 for x in v)})
    return out


def between_compositions(runs, windows):
    """Three-edge share of the hetero pool, Y-rich against X-rich packings of the same configuration, batch and window (report only)."""
    groups = {}
    for r in runs:
        i = r['identity']
        for win in windows:
            groups.setdefault((i['configuration'], i['batch'], win), {}).setdefault(i['composition'], []).append(r['windows'][win]['report_only']['three_edge_share_hetero'])
    return [{'configuration': k[0], 'batch': k[1], 'window': k[2], 'values': v, 'difference_of_means_Yrich_minus_Xrich': diff(mean(v.get('X08Y24', [])), mean(v.get('X24Y08', [])))}
            for k, v in sorted(groups.items(), key=lambda kv: tuple(str(x) for x in kv[0]))]


def baseline(row3, runs):
    """Design C 3.5: B' = pure s(Y) - s(X) from the pure high-condition read (six runs per sequence, equal weight), primary
    window only, and the three-term split  Delta' - B' = -(g_Y - g_X) + (Y dual - pure q_dual of Y) - (X dual - pure q_dual of X)."""
    pure = [r for r in row3['runs'] if r['condition'] == 'high_E12']
    need(len(pure) == 24, 'row3_high_runs')
    out = {'source_reading_note_sha256': row3.get('reading_note_sha256'), 'window': PRIMARY, 'per_configuration': {}, 'per_run': []}
    for cfg, label in (('AA_C', 'AA-C'), ('AA_F', 'AA-F')):
        rows = [r for r in pure if r['configuration'] == label]
        need(sorted((r['sequence'], r['batch']) for r in rows) == sorted((s, b) for s in (X, Y) for b in 'AB' for _ in range(3)), 'row3_cell:' + cfg)
        m = {s: {k: mean([r[k] for r in rows if r['sequence'] == s]) for k in ('s', 'd', 'g')} for s in (X, Y)}
        direction = {}
        for b in 'AB':
            y, x = ([r['s'] for r in rows if r['sequence'] == s and r['batch'] == b] for s in (Y, X))
            direction[b] = 'Y_above' if min(y) > max(x) else 'X_above' if max(y) < min(x) else 'overlap'
        out['per_configuration'][cfg] = {'B': m[Y]['s'] - m[X]['s'], 'pure_s': {s: m[s]['s'] for s in m}, 'pure_q_dual': {s: m[s]['d'] for s in m},
                                         'pure_g': {s: m[s]['g'] for s in m}, 'pure_direction_by_old_batch': direction,
                                         'pure_direction_repeatable': len(set(direction.values())) == 1 and 'overlap' not in direction.values()}
    for r in runs:
        ref, w = out['per_configuration'].get(r['identity']['configuration']), r['windows'][PRIMARY]
        if ref is None or w['delta_prime'] is None:
            continue
        terms = {'minus_pure_g_difference': -(ref['pure_g'][Y] - ref['pure_g'][X]), 'Y_dual_shift': w['q'][HET]['PARTNER2'] - ref['pure_q_dual'][Y],
                 'minus_X_dual_shift': -(w['q'][HET]['FOCAL2'] - ref['pure_q_dual'][X])}
        error = w['delta_prime'] - ref['B']
        need(abs(error - sum(terms.values())) < 1e-12, 'three_term_identity')
        out['per_run'].append({'run_id': r['run_id'], 'window': PRIMARY, 'delta_prime': w['delta_prime'], 'B': ref['B'], 'delta_minus_B': error, **terms, 'status': w['status']})
    return out


# ---------------------------------------------------------------- report

def fmt(x, digits=4):
    if x is None:
        return '—'
    return '%+.*f' % (digits, x) if isinstance(x, float) else str(x)


def zh(code):
    return ZH.get(code, code)


def markdown(result):
    arm = result['arm']
    lines = ['# Readings of the unlike WFD/WDF boxes (%s arm)' % arm, '',
             'Generated at %s. X = WFD, Y = WDF; the unit is the packing (run); labels follow design C section 5 and are not significance tests. Only Δ′ is given a direction label.' % result['UTC'], '']
    plan = result.get('plan')
    if plan:
        lines += ['%d planned runs: %d read, %d declared terminal and not read.' % (len(plan['planned_runs']), len(plan['read']), len(plan['terminal_not_read'])), '']
    lines += ['## 1. Δ′ = q(Y strict dual) − q(X strict dual), unlike pool (three packings per unit)', '',
              '| Configuration | Composition | Batch | Window | Δ′ of the three packings | Mean | Unit label | Landing on Trp (Δ′_W) | Landing on Phe (Δ′_F) |', '|---|---|---|---|---|---:|---|---|---|']
    for u in result['units']:
        gone = '' if not u['missing_runs'] else ' (missing %s)' % ', '.join(g['run_id'].split('__')[-1] for g in u['missing_runs'])
        lines.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            u['configuration'], u['composition'], u['batch'] or '—', u['window'], (' / '.join(fmt(v) for v in u['values']) or '—') + gone, fmt(u['mean']),
            zh(u['label']), ' / '.join(fmt(v) for v in u['on_Trp']) or '—', ' / '.join(fmt(v) for v in u['on_Phe']) or '—'))
    if arm == 'AA':
        lines += ['', '## 2. Label per configuration and per composition (design 5.2; the original primary window is used for the judgement, the shifted primary window only as a horizon check)', '',
                  '| Configuration | Composition | Window | Batch A | Batch B | Label |', '|---|---|---|---|---|---|']
        for c in result['configurations']:
            lines.append('| %s | %s | %s | %s | %s | %s |' % (c['configuration'], c['composition'], c['window'], zh(c['batch_labels'].get('A', '—')),
                                                          zh(c['batch_labels'].get('B', '—')), zh(c['label'])))
        lines += ['', '## 3. Joint outcome (design 5.3; one table per composition, not merged, not selected between)', '',
                  '| Composition | Window | AA-C | AA-F | Rules compatible with both configurations |', '|---|---|---|---|---|']
        for j in result['joint_tables']:
            lines.append('| %s | %s | %s (%s; %s) | %s (%s; %s) | %s |' % (
                j['composition'], j['window'], zh(j['AA_C']), zh(j['AA_C_batches'].get('A')), zh(j['AA_C_batches'].get('B')),
                zh(j['AA_F']), zh(j['AA_F_batches'].get('A')), zh(j['AA_F_batches'].get('B')), j['statement']))
        lines += ['', 'Rule 1 arrangement class (positive in both); rule 2 pure-system inter-site distance (negative in both); rule 3 pure-system two-site use (AA-C negative, AA-F positive). '
                  'A rule hit supports the extrapolation rule, not a mechanism, and does not adjudicate between the force fields.']
    else:
        lines += ['', '## 2. Against the registered analogy expectation (Δ′ > 0; not a replication, not a gate for the AA reading)', '', '| Composition | Window | Unit label | Against expectation |', '|---|---|---|---|']
        for u in result['units']:
            lines.append('| %s | %s | %s | %s |' % (u['composition'], u['window'], zh(u['label']), result['cg_expectation'][u['composition'] + '|' + u['window']]))
    lines += ['', '## 4. Report-only readings (values and raw signs, no labels)', '',
              '| run | Window | Y toward unlike minus toward like | X toward unlike minus toward like | Three-edge share in unlike pool | g(unlike) − g(Y→Y) | g(unlike) − g(X→X) |', '|---|---|---:|---:|---:|---:|---:|']
    for r in result['runs']:
        for win, w in r['windows'].items():
            o = w['report_only']
            lines.append('| %s | %s | %s | %s | %s | %s | %s |' % (r['run_id'], win, fmt(o['partner_type_Y']), fmt(o['partner_type_X']),
                                                              fmt(o['three_edge_share_hetero']), fmt(o['g_hetero_minus_g_YY']), fmt(o['g_hetero_minus_g_XX'])))
    lines += ['', '## 5. Supplementary side-by-side: all runs per configuration, per composition and per window (design 5.5; produces no label, not a success rate)', '',
              '| Configuration | Composition | Window | Runs | Mean | Min | Max | Positive runs |', '|---|---|---|---:|---:|---:|---:|---:|']
    for s in result['six_run_summary']:
        lines.append('| %s | %s | %s | %d | %s | %s | %s | %d |' % (s['configuration'], s['composition'], s['window'], s['runs'], fmt(s['mean']), fmt(s['min']),
                                                               fmt(s['max']), s['runs_positive']))
    lines += ['', '## 6. Contact opportunity (unlike pool)', '', '| run | Window | Contact records | Contact frequency | Status line n_t | Status |', '|---|---|---:|---:|---:|---|']
    for r in result['runs']:
        for win, w in r['windows'].items():
            o = w['opportunity'][HET]
            lines.append('| %s | %s | %d | %s | %d | %s |' % (r['run_id'], win, o['contact_records'], '—' if o['contact_frequency'] is None else '%.4f' % o['contact_frequency'],
                                                         result['n_t'], w['status']))
    if result.get('baseline'):
        lines += ['', '## 7. Pure-system numerical reference and three-term split (original primary window only; a transparency reference only, s is not expected to be conserved)', '',
                  '| Configuration | B′ | Pure-system direction (old batch A; batch B) | Repeatable |', '|---|---:|---|---|']
        for cfg, v in result['baseline']['per_configuration'].items():
            lines.append('| %s | %s | %s; %s | %s |' % (cfg, fmt(v['B']), v['pure_direction_by_old_batch']['A'], v['pure_direction_by_old_batch']['B'],
                                                    'yes' if v['pure_direction_repeatable'] else 'no'))
        lines += ['', '| run | Δ′ | B′ | Δ′ − B′ | −(g_Y − g_X) | Y strict-dual shift | −X strict-dual shift |', '|---|---:|---:|---:|---:|---:|---:|']
        for b in result['baseline']['per_run']:
            lines.append('| %s | %s | %s | %s | %s | %s | %s |' % (b['run_id'], fmt(b['delta_prime']), fmt(b['B']), fmt(b['delta_minus_B']),
                                                              fmt(b['minus_pure_g_difference']), fmt(b['Y_dual_shift']), fmt(b['minus_X_dual_shift'])))
    lines += ['', 'Full values (class shares, 16-class mask shares, endpoint successors, O of the two molecule types, strict-dual geometry, three-edge share between compositions) are in RESULTS.json.', '']
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--arm', required=True, choices=('AA', 'CG'))
    ap.add_argument('--tables', required=True, nargs='+', type=Path)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('--locks', type=Path)
    ap.add_argument('--collected', type=Path, help='the folder the tables of the arm were made from (plan state is checked again)')
    ap.add_argument('--row3', type=Path, help='pure-system read RESULTS.json (numerical reference B\' and three-term split of the AA arm)')
    a = ap.parse_args(argv)
    H = load_tables_module()
    gated = []
    try:
        for folder in a.tables:                               # gate first: only the sidecar is read and the table file is hashed
            meta, seen = H.gate_tables(folder, a.locks, a.collected)
            H.req(meta.get('arm') == a.arm and seen['kind'] == H.NEW_KINDS[a.arm] and not meta.get('fixture'), 'not a full %s table of this pack: %s' % (a.arm, folder))
            gated.append((folder, meta, seen))
        ids = [meta['run_id'] for _, meta, _ in gated]
        H.req(len(set(ids)) == len(ids), 'the same run was given twice')
        rows, _ = H.plan()
        states = gated[0][2]['plan_state']
        read = sorted(rid for rid, st in states.items() if st['state'] == 'READ_COMPLETE')
        H.req(sorted(ids) == read, 'the readout takes every planned run that was read and no other; given %d, read %d' % (len(ids), len(read)))
        absent = {rid: st for rid, st in states.items() if st['state'] != 'READ_COMPLETE'}
        expected = expected_units(H, rows, a.arm)
        plan = {'planned_runs': sorted(states), 'read': read, 'terminal_not_read': [{'run_id': rid, **st} for rid, st in sorted(absent.items())]}
        H.req(a.row3 is None or H.sha(a.row3) == H.known_inputs()['row3_baseline']['sha256'], '--row3 is not the pure-system read listed in KNOWN_INPUTS.json')
        H.req(a.arm != 'AA' or a.row3 is not None, 'the AA readout needs --row3 (design C 3.5)')
    except H.Refused as r:
        print(json.dumps({'status': 'REFUSED', 'reason': str(r)}))
        return r.code
    import numpy as np
    runs, inputs = [], {}
    try:
        for folder, meta, seen in gated:
            arm, run_id, arrays = read_run(H, np, folder, meta, seen)
            runs.append(per_run(H, np, arm, run_id, arrays))
            inputs[run_id] = {'tables_sha256': meta['tables_sha256'], 'tables_json_sha256': H.sha(Path(folder) / 'TABLES.json'),
                              'program_sha256': meta['program_sha256'], 'gate': seen}
    except H.Refused as r:
        print(json.dumps({'status': 'REFUSED', 'reason': str(r)}))
        return r.code
    runs.sort(key=lambda r: r['run_id'])
    windows = list(H.ARMS[a.arm]['windows'])
    units = build_units(runs, windows, expected, absent)
    config_rows = configurations(units, windows)
    result = {'schema': SCHEMA, 'UTC': H.utc(), 'arm': a.arm, 'windows': windows, 'n_t': H.ARMS[a.arm]['n_t'], 'species': {'X': X, 'Y': Y},
              'rules': RULES, 'rule_sign': RULE_SIGN, 'program_sha256': {name: H.sha(HERE / name) for name in H.DOWNSTREAM_FILES}, 'plan': plan, 'inputs': inputs,
              'runs': runs, 'units': units, 'configurations': config_rows, 'joint_tables': joint_tables(config_rows) if a.arm == 'AA' else None,
              'cg_expectation': None if a.arm == 'AA' else {u['composition'] + '|' + u['window']: (
                  zh(u['label']) if u['label'] not in ('ALL_POSITIVE', 'ALL_NEGATIVE') else 'same direction as expectation' if (u['label'] == 'ALL_POSITIVE') == (CG_EXPECTATION > 0) else 'opposite direction to expectation')
                  for u in units},
              'six_run_summary': six_run_summary(runs, windows), 'three_edge_between_compositions': between_compositions(runs, windows),
              'baseline': baseline(json.loads(a.row3.read_text()), runs) if a.row3 else None,
              'notes': ['only Delta\' carries a direction label; every other reading is listed with values and raw signs',
                        'reaching n_t is a reporting line, not sampling adequacy; unresolved is not equivalence and gives no bound on the effect',
                        'the two windows of a run are not independent; the shifted window is a horizon check and has no pure-system reference',
                        'a rule that is hit is supported as an extrapolation rule only: not a mechanism, not a verdict on a force field']}
    a.out.mkdir(parents=True, exist_ok=False)
    with (a.out / 'RESULTS.json').open('x') as fh:
        json.dump(result, fh, ensure_ascii=False, indent=1, allow_nan=False)
        fh.write('\n')
    with (a.out / 'RESULTS.md').open('x') as fh:
        fh.write(markdown(result))
    print(json.dumps({'status': 'READOUT_WRITTEN', 'arm': a.arm, 'runs': len(runs), 'units': len(units), 'not_read': len(plan['terminal_not_read'])}))
    return 0


if __name__ == '__main__':
    sys.exit(main())
