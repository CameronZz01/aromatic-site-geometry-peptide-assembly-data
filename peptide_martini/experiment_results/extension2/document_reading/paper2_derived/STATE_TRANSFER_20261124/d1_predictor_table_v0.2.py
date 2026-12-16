#!/usr/bin/env python3
"""Deliverable 1 (ROOT-reviewed v0.2, 2026-11-24): predictors of the restrained arms scored against one common target.

  d1_predictor_table_v0.2.py --self-test
  d1_predictor_table_v0.2.py --run --fixed ROOT_RECORD.json --out NEW_DIR

Report only: values, errors, means and ranges per configuration, arm and window. No label, no interval, no win count in the
text output. Inputs (read only, both pinned by sha256): the accepted DISTANCE_RESOLVED.json of the intervention reading and
the frozen natural reference C_REFERENCE_CELLS.json. No trajectory and no science array is opened.

Target of a restrained run (configuration c, arm a, start s, window w), both listed:
  on_support   delta-prime on the reference-supported cells of (c, w)      (the target of the registered prediction)
  all_records  delta-prime on all hetero contact records of the run
Predictors (every one is scored against BOTH targets; the same window w is used for the natural table):
  parent_value      whole-pool delta-prime of the run's own unrestrained parent              (one trajectory, no state information)
  six_parent_mean   mean of the whole-pool values of the six parents of c                    (six trajectories, no state information)
  layer_mean        mean over the six parents of the delta-prime inside the DESIGNED distance window of the arm
                    (near: every cell below 0.60 nm; far: the cells 0.70-0.95 nm); needs no input from a restrained run
  registered        the conditional prediction fixed in the geometry stage: six-parent cell responses on the reference
                    support, weighted with the realised cell records of the restrained run
History to be stated with the table: the four layer means of the primary window were written down on 2026-11-23, before any
restrained reading; choosing layer_mean as the displayed simple predictor and scoring it next to the others was done after
the direction reading. It is not the confirmatory test of the frozen design.
"""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
CI = HERE.parent / 'CONF_INTERVENTION_WFDWDF_20261119'
INPUTS = {'resolved': (CI / 'readout/READ_20261124/direction/DISTANCE_RESOLVED.json', '1aa0d6c73cc0e36839e8ea7ce3954fde3a8853d1a6f74abb3056e1eb5b0770c8'),
          'reference': (CI / 'readout/reference/C_REFERENCE_CELLS.json', '7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7')}
NOTE = HERE / 'DEFINITION_ROOT_v0.2_2026-11-24.md'
CANDIDATE_NOTE = HERE / 'DEFINITION_candidate_v0.1_2026-11-24.md'
CANDIDATE_SHA256 = '1d4100fe67fc5840202360672833689c3f2f4749d3fbff37934ed9753a4ed848'
CONTEXT_BOOKKEEPING = CI / 'readout/READ_20261124/time/SIDES_TWO_BOOKKEEPINGS.txt'
CONTEXT_ACCEPTANCE = CI / 'readout/READ_20261124/ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json'
CONTEXT_ANALYSIS = CI / 'readout/READ_20261124/ANALYSIS_SUMMARY_20261124.md'
CONTEXT_BOOKKEEPING_SHA256 = '612af4e68d013b94a82cb3bbf4ff9f0c99a81a32750aeb8f55e57513f64c4893'
FIXED_SCHEMA, DELIVERABLE = 'root-fixed-state-transfer-v1', 'D1'
WINDOWS, CONFIGS, ARMS = ('main', 'main_shift300'), (('AA-C', 'AA_C'), ('AA-F', 'AA_F')), ('near', 'far')
STARTS = ('A__p1', 'A__p2', 'A__p3', 'B__p1', 'B__p2', 'B__p3')
DESIGN_WINDOW_NM = {'near': (None, 0.60), 'far': (0.70, 0.95)}
PREDICTORS = ('parent_value', 'six_parent_mean', 'layer_mean', 'registered')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def need(ok, why):
    if not ok:
        raise SystemExit('REFUSED: ' + why)


def layer_cells(edges, arm):
    """Cells of the designed window: cell 0 = below edges[0]; cell i = [edges[i-1], edges[i]); the last cell = edges[-1] and above."""
    lo, hi = DESIGN_WINDOW_NM[arm]
    cells = [i for i in range(1, len(edges)) if (lo is None or edges[i - 1] >= lo - 1e-9) and edges[i] <= hi + 1e-9]
    return ([0] if lo is None else []) + cells


def ratio(w, cells):
    n = sum(w['n'][i] for i in cells)
    need(n > 0, 'a parent has no record in the designed window')
    return (sum(w['y_dual'][i] for i in cells) - sum(w['x_dual'][i] for i in cells)) / n


def stats(v):
    return dict(values=[float(x) for x in v], mean=sum(v) / len(v), rmse=math.sqrt(sum(x * x for x in v) / len(v)), min=min(v), max=max(v))


def count_summary(v):
    return dict(values=list(v), mean=sum(v) / len(v), min=min(v), max=max(v))


def table(resolved, ref):
    edges = ref['edges_nm']
    out = dict(schema='state-transfer-d1-v1', role='report only: values, errors, means and ranges; no label, no interval', starts=list(STARTS),
               designed_window_cells={a: layer_cells(edges, a) for a in ARMS},
               error_convention='observed minus predicted',
               accepted_context=dict(role='context links only, not new numerical inputs; D1 compares scalar delta-prime predictions',
                                     two_bookkeepings_and_contact_frequency_path=str(CONTEXT_BOOKKEEPING.relative_to(HERE.parent)),
                                     two_bookkeepings_and_contact_frequency_sha256=CONTEXT_BOOKKEEPING_SHA256,
                                     acceptance_path=str(CONTEXT_ACCEPTANCE.relative_to(HERE.parent)),
                                     formal_analysis_path=str(CONTEXT_ANALYSIS.relative_to(HERE.parent)),
                                     path_base='parent of the program folder'), windows={})
    for win in WINDOWS:
        by_run, block = resolved['conditional_prediction'][win]['by_run'], {}
        for conf, tag in CONFIGS:
            parents = [ref['runs']['hetaa__X24Y08__%s__N32__HIGH__%s' % (tag, s)]['windows'][win] for s in STARTS]
            block[conf] = {}
            for arm in ARMS:
                run_ids = ['ciaa__X24Y08__%s__%s__%s' % (tag, arm.upper(), s) for s in STARTS]
                rows = [by_run[rid] for rid in run_ids]
                need(all(r['reference_support_cells'] == rows[0]['reference_support_cells'] for r in rows), 'the six runs do not share one reference support')
                support = rows[0]['reference_support_cells']
                cell_counts = [resolved['by_run'][rid][win]['n'] for rid in run_ids]
                record_counts = dict(on_support=[sum(n[i] for i in support) for n in cell_counts],
                                     all_records=[sum(n) for n in cell_counts])
                need(all(n > 0 for n in record_counts['all_records']), 'a target has no contact record')
                need(all(abs(ns / nt - r['coverage']) <= 1e-12 for ns, nt, r in
                         zip(record_counts['on_support'], record_counts['all_records'], rows)), 'record counts differ from registered coverage')
                target = dict(on_support=[r['observed_on_the_same_cells'] for r in rows], all_records=[r['observed_all_records'] for r in rows])
                p0 = [p['delta_prime'] for p in parents]
                pred = dict(parent_value=p0, six_parent_mean=[sum(p0) / 6] * 6,
                            layer_mean=[sum(ratio(p, layer_cells(edges, arm)) for p in parents) / 6] * 6, registered=[r['predicted'] for r in rows])
                err = {t: {k: stats([a - b for a, b in zip(target[t], pred[k])]) for k in PREDICTORS} for t in target}
                block[conf][arm] = dict(run_ids=run_ids, reference_support_cells=support, coverage=[r['coverage'] for r in rows],
                                        record_counts={t: count_summary(v) for t, v in record_counts.items()},
                                        target={t: stats(v) for t, v in target.items()}, predictors={k: stats(v) for k, v in pred.items()}, errors=err)
        contrast = {}
        for conf, _ in CONFIGS:                          # near minus far, start by start
            g = block[conf]
            item = {t: stats([a - b for a, b in zip(g['near']['target'][t]['values'], g['far']['target'][t]['values'])]) for t in ('on_support', 'all_records')}
            item['predictors'] = {k: stats([a - b for a, b in zip(g['near']['predictors'][k]['values'], g['far']['predictors'][k]['values'])]) for k in PREDICTORS}
            contrast[conf] = item
        gap = {arm: dict(target={t: block['AA-F'][arm]['target'][t]['mean'] - block['AA-C'][arm]['target'][t]['mean'] for t in ('on_support', 'all_records')},
                         predictors={k: block['AA-F'][arm]['predictors'][k]['mean'] - block['AA-C'][arm]['predictors'][k]['mean'] for k in PREDICTORS}) for arm in ARMS}
        out['windows'][win] = dict(groups=block, near_minus_far=contrast, configuration_difference=gap)
    return out


NAMES_ZH = {'parent_value': 'parent run value carried over', 'six_parent_mean': 'constant mean of the six parent runs', 'layer_mean': 'layer mean (design distance window only)', 'registered': 'registered conditional prediction'}


def markdown(t, output_dir=None):
    output_dir = Path(output_dir) if output_dir is not None else HERE
    context_link = os.path.relpath(CONTEXT_BOOKKEEPING, output_dir)
    acceptance_link = os.path.relpath(CONTEXT_ACCEPTANCE, output_dir)
    analysis_link = os.path.relpath(CONTEXT_ANALYSIS, output_dir)
    L = ['# Several ways of forecasting the restraint-arm direction: errors against the same observed value (report only)', '',
         'Observed and forecast values are both Δ′ (WDF strict-dual share − WFD strict-dual share among unlike contact records). Error = observed − forecast. Six starts per group; the means and the error RMS are taken over the six starts. No labels, no intervals, no winners or losers counted.',
         'This is a table of scalar prediction accuracy; it does not re-measure the full contact composition. Read it together with the accepted [two bookkeepings and contact frequency](%s), [formal analysis](%s) and [ROOT science acceptance record](%s); these links are existing context, not new numerical inputs to this table.' % (context_link, analysis_link, acceptance_link),
         'Layer mean: the mean within-layer direction of the six unrestrained parent runs within the design distance window of that arm (near: below 0.60 nm; separated: 0.70–0.95 nm), using no input from any restrained box. '
         'The four primary-window layer means were written on 2026-11-23, before any restrained box was read; choosing it as the display focus and placing it beside the other methods was done after the direction readout and is not a confirmatory test of a frozen design.', '']
    for win in WINDOWS:
        w = t['windows'][win]
        for tname, tzh in (('on_support', 'observed on reference support'), ('all_records', 'observed on all records')):
            L += ['## %s; target: %s' % ('original primary window' if win == 'main' else 'shifted window', tzh), '',
                  '| Configuration | Arm | Observed mean | ' + ' | '.join('%s: forecast / mean error / RMS' % NAMES_ZH[k] for k in PREDICTORS) + ' | Coverage | contact record counts: on support / full-pool range |', '|---|---|---|' + '---|' * (len(PREDICTORS) + 2)]
            for conf, _ in CONFIGS:
                for arm in ARMS:
                    g = w['groups'][conf][arm]
                    cells = ' | '.join('%+.4f / %+.4f / %.4f' % (g['predictors'][k]['mean'], g['errors'][tname][k]['mean'], g['errors'][tname][k]['rmse']) for k in PREDICTORS)
                    ns, nt = g['record_counts']['on_support'], g['record_counts']['all_records']
                    L.append('| %s | %s | %+.4f | %s | %.3f–%.3f | %d–%d / %d–%d |' %
                             (conf, arm, g['target'][tname]['mean'], cells, min(g['coverage']), max(g['coverage']),
                              ns['min'], ns['max'], nt['min'], nt['max']))
            L.append('')
        L += ['### %s: near − separated (six-start mean after start-by-start subtraction) and the difference between the two configurations' % ('original primary window' if win == 'main' else 'shifted window'), '']
        for conf, _ in CONFIGS:
            c = w['near_minus_far'][conf]
            L.append('- %s near − separated: observed (on support) %+.4f, all records %+.4f; ' % (conf, c['on_support']['mean'], c['all_records']['mean'])
                     + '; '.join('%s %+.4f' % (NAMES_ZH[k], c['predictors'][k]['mean']) for k in PREDICTORS))
        for arm in ARMS:
            g = w['configuration_difference'][arm]
            L.append('- %s arm configuration difference (AA-F mean − AA-C mean): observed (on support) %+.4f, all records %+.4f; ' % (arm, g['target']['on_support'], g['target']['all_records'])
                     + '; '.join('%s %+.4f' % (NAMES_ZH[k], g['predictors'][k]) for k in PREDICTORS))
        L.append('')
    L += ['Note: besides whether they use state information, the four forecasting methods also differ in support bins and aggregation weights (the layer mean takes all bins in the design window, weighted by the within-layer records of each parent run, then the mean of six; the registered conditional prediction takes the mean of six on the reference-support bins, weighted by the actual records of the restrained run); '
          'close errors are not an equivalence test, and 24 starts are not 24 independent verifications. The conditional prediction and the layer mean are both conditional on the contact having formed and do not forecast contact frequency. '
          'The on-support configuration difference uses the separate reference supports of AA-C and AA-F; it is not a common-support comparison and does not replace the full-pool G / τ. The contact record counts are not independent sample counts; per-start values, errors, ranges and denominators are in PREDICTOR_TABLE.json in the same directory.', '']
    return '\n'.join(L)


def self_test():
    edges = [round(0.30 + 0.05 * i, 2) for i in range(25)]
    assert layer_cells(edges, 'near') == [0, 1, 2, 3, 4, 5, 6] and layer_cells(edges, 'far') == [9, 10, 11, 12, 13]
    ref, resolved = dict(edges_nm=edges, runs={}), dict(conditional_prediction={}, by_run={})
    def cells(near_ratio, far_ratio, n_near, n_far):
        n, y, x = [0] * 26, [0] * 26, [0] * 26
        n[4], n[10] = n_near, n_far
        y[4], x[4] = (int(n_near * near_ratio), 0) if near_ratio >= 0 else (0, int(-n_near * near_ratio))
        y[10], x[10] = (int(n_far * far_ratio), 0) if far_ratio >= 0 else (0, int(-n_far * far_ratio))
        return dict(n=n, y_dual=y, x_dual=x, delta_prime=(sum(y) - sum(x)) / sum(n))
    for win in WINDOWS:
        resolved['conditional_prediction'][win] = dict(by_run={})
        for conf, tag in CONFIGS:
            for k, s in enumerate(STARTS):
                ref['runs'].setdefault('hetaa__X24Y08__%s__N32__HIGH__%s' % (tag, s), dict(windows={}))['windows'][win] = cells(-0.10, 0.20, 1000 + 100 * k, 1000)
                for arm, obs in (('near', -0.12), ('far', 0.18)):
                    rid = 'ciaa__X24Y08__%s__%s__%s' % (tag, arm.upper(), s)
                    n = [0] * 26
                    n[4], n[10], n[20] = 1000 + k, 1000, 20
                    resolved['by_run'].setdefault(rid, {})[win] = dict(n=n)
                    resolved['conditional_prediction'][win]['by_run'][rid] = dict(
                        predicted=-0.10 if arm == 'near' else 0.20, observed_on_the_same_cells=obs + 0.01 * k, observed_all_records=obs + 0.01 * k + 0.002,
                        coverage=(2000 + k) / (2020 + k), reference_support_cells=[4, 10])
    t = table(resolved, ref)
    g = t['windows']['main']['groups']['AA-C']
    assert abs(g['near']['predictors']['layer_mean']['mean'] + 0.10) < 1e-12 and abs(g['far']['predictors']['layer_mean']['mean'] - 0.20) < 1e-12
    p0 = g['near']['predictors']['parent_value']['values']
    assert abs(g['near']['predictors']['six_parent_mean']['mean'] - sum(p0) / 6) < 1e-15 and len(set(round(v, 12) for v in p0)) == 6
    e = g['near']['errors']['on_support']['registered']['values']
    assert all(abs(e[k] - (-0.12 + 0.01 * k + 0.10)) < 1e-12 for k in range(6))
    e2 = g['near']['errors']['all_records']['registered']['values']
    assert all(abs(b - a - 0.002) < 1e-12 for a, b in zip(e, e2)), 'the two targets are scored separately'
    assert abs(g['near']['errors']['on_support']['parent_value']['mean'] - g['near']['errors']['on_support']['six_parent_mean']['mean']) < 1e-12
    c = t['windows']['main']['near_minus_far']['AA-C']
    assert abs(c['on_support']['mean'] + 0.30) < 1e-12 and abs(c['predictors']['layer_mean']['mean'] + 0.30) < 1e-12 and abs(c['predictors']['six_parent_mean']['mean']) < 1e-15
    assert abs(t['windows']['main']['configuration_difference']['near']['target']['on_support']) < 1e-12
    assert g['near']['record_counts']['on_support']['values'] == [2000 + k for k in range(6)]
    assert g['near']['record_counts']['all_records']['values'] == [2020 + k for k in range(6)]
    assert t['error_convention'] == 'observed minus predicted'
    md = markdown(t)
    assert 'layer mean' in md and 'winner' not in md.replace('no winners or losers counted', '') and 'nan' not in md
    assert 'SIDES_TWO_BOOKKEEPINGS.txt' in md and 'not a common-support comparison' in md and 'contact record counts' in md
    first = resolved['conditional_prediction']['main']['by_run']['ciaa__X24Y08__AA_C__NEAR__A__p1']
    first['coverage'] = 0.5
    try:
        table(resolved, ref)
    except SystemExit as e:
        assert 'record counts differ from registered coverage' in str(e)
    else:
        raise AssertionError('bad coverage must be refused')
    print('self-test passed: same-target arithmetic, count summaries, coverage refusal and context-link checks')


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--self-test', action='store_true'); ap.add_argument('--run', action='store_true')
    ap.add_argument('--fixed'); ap.add_argument('--out')
    a = ap.parse_args(argv)
    if a.self_test:
        return self_test()
    need(a.run and a.fixed and a.out, 'a real table needs --run, --fixed (the record written by ROOT) and --out')
    rec = json.loads(Path(a.fixed).read_text())
    need(rec.get('schema') == FIXED_SCHEMA and rec.get('status') == 'FIXED' and rec.get('fixed_by') == 'ROOT' and rec.get('deliverable') == DELIVERABLE,
         'the record is not a fixing record written by ROOT for deliverable 1')
    need(rec.get('program_sha256') == sha(__file__) and rec.get('definition_sha256') == sha(NOTE), 'the record names another program or another definition text')
    need(sha(CANDIDATE_NOTE) == CANDIDATE_SHA256 and rec.get('candidate_definition_sha256') == CANDIDATE_SHA256,
         'the inherited candidate definition differs or is not bound by the fixing record')
    for name, (path, pin) in INPUTS.items():
        need(path.is_file() and sha(path) == pin, 'input differs from its pinned sha256: ' + name)
    out = Path(a.out)
    need(not out.exists(), 'the output folder exists; no overwrite')
    t = table(json.loads(INPUTS['resolved'][0].read_text()), json.loads(INPUTS['reference'][0].read_text()))
    t.update(fixed_record_sha256=sha(a.fixed), program_sha256=sha(__file__), definition_sha256=sha(NOTE),
             candidate_definition_sha256=CANDIDATE_SHA256, inputs_sha256={k: v[1] for k, v in INPUTS.items()})
    out.mkdir(parents=True)
    (out / 'PREDICTOR_TABLE.json').write_text(json.dumps(t, indent=1, allow_nan=False) + '\n')
    (out / 'PREDICTOR_TABLE.md').write_text(markdown(t, out))
    print(json.dumps(dict(status='D1_WRITTEN', out=str(out))))


if __name__ == '__main__':
    main()

