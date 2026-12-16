#!/usr/bin/env python3
"""Independent arithmetic audit of fixed time tables; never opens raw arrays.

No adapter, registered reader, or core counting/statistics function is imported.
This checks published N/Y/X block aggregates, not raw-frame-to-block assignment.
"""
import hashlib
import json
import math
import re
import statistics
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONF = HERE.parents[2]
READ = HERE.parent
PIN = '01cf90a6605375044eaf89187a8d8d928584279a780f4b96723302421a1b606c'
STARTS = ['A p1', 'A p2', 'A p3', 'B p1', 'B p2', 'B p3']
WINS = ['main', 'main_shift300']
CFGS = ['AA-C', 'AA-F']
ARMS = ['near', 'far']
SIZES = [482, 482, 481, 482, 482, 482]
CLASSES = ['E1', 'FOCAL2', 'PARTNER2', 'SAME', 'CROSS', 'E3', 'E4']
BOOKS = ['E1', 'FOCAL2', 'PARTNER2', 'M', 'sX', 'sY', 'delta']
TOL = 5e-12


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


class Audit:
    def __init__(self):
        self.count = 0
        self.maximum = 0.0
        self.differences = []

    def same(self, actual, expected, path):
        if isinstance(expected, dict):
            if not isinstance(actual, dict):
                self.differences.append({'path': path, 'reason': 'not an object'})
                return
            for k, v in expected.items():
                self.same(actual.get(k), v, path + '/' + k)
            return
        if isinstance(expected, list):
            if not isinstance(actual, list) or len(actual) != len(expected):
                self.differences.append({'path': path, 'reason': 'list length mismatch'})
                return
            for k, v in enumerate(expected):
                self.same(actual[k], v, path + '/' + str(k))
            return
        self.count += 1
        if isinstance(expected, (int, float)) and not isinstance(expected, bool):
            good = isinstance(actual, (int, float)) and not isinstance(actual, bool) and math.isfinite(actual)
            err = abs(actual - expected) if good else None
            if err is not None:
                self.maximum = max(self.maximum, err)
            good = good and (err == 0 if isinstance(expected, int) else err <= TOL)
        else:
            good = actual == expected
        if not good:
            self.differences.append({'path': path, 'actual': actual, 'expected': expected})


def avg(xs):
    if len(xs) != 6 or any(x is None for x in xs):
        raise ValueError('This complete-pack audit requires all six starts to be estimable')
    return statistics.fmean(xs)


def ratio(t):
    n, y, x = t
    if n <= 0:
        raise ValueError('Zero-contact branch is outside this actual-data complete-pack audit')
    return [(y - x) / n, y / n, x / n]


def derive(blocks):
    if len(blocks) != 6 or any(len(b) != 3 or any(type(v) is not int or v < 0 for v in b) or b[1] + b[2] > b[0] for b in blocks):
        raise ValueError('Malformed N/Y/X integer blocks')
    totals = [sum(b[j] for b in blocks) for j in range(3)]
    full = ratio(totals)
    br = [ratio(b) for b in blocks]
    dr = [ratio([totals[j] - b[j] for j in range(3)]) for b in blocks]
    out = dict(records=totals[0], Y_dual=totals[1], X_dual=totals[2], value=full[0], Y_share=full[1], X_share=full[2],
               block_records=[b[0] for b in blocks], blocks=blocks)
    for j, suffix in enumerate(['value', 'Y_share', 'X_share']):
        out['block_' + suffix] = [b[j] for b in br]
        out['delete_block_' + suffix] = [b[j] for b in dr]
    out['delete_block_range'] = [min(out['delete_block_value']), max(out['delete_block_value'])]
    out['largest_shift'] = max(abs(v - full[0]) for v in out['delete_block_value'])
    return out


def books(comp):
    m = math.fsum(comp[k] for k in ['SAME', 'CROSS', 'E3', 'E4'])
    return dict(E1=comp['E1'], FOCAL2=comp['FOCAL2'], PARTNER2=comp['PARTNER2'], M=m,
                sX=comp['FOCAL2'] + m, sY=comp['PARTNER2'] + m,
                delta=comp['PARTNER2'] - comp['FOCAL2'])


def book_identity(a, b, path, total):
    a.same(b['sY'] - b['sX'], b['delta'], path + '/total-use-minus')
    a.same(b['PARTNER2'] - b['FOCAL2'], total, path + '/strict-dual-minus')
    a.same(b['sX'] - b['FOCAL2'], b['M'], path + '/X-multi-layout')
    a.same(b['sY'] - b['PARTNER2'], b['M'], path + '/Y-multi-layout')


def desc(xs):
    return dict(mean=avg(xs), minimum=min(xs), maximum=max(xs), positive=sum(x > 0 for x in xs), negative=sum(x < 0 for x in xs))


def check_text(a, text, all_books, recs, freqs):
    """Parse every numeric display row; compare its printed precision independently."""
    win = cfg = None
    seen = dict(rows=0, arm_summaries=0, response_summaries=0, identities=0, configuration_differences=0)
    summary_books = {}
    for w in WINS:
        summary_books[w] = {}
        for c in CFGS:
            summary_books[w][c] = {arm: {k: avg([all_books[w][c][s][arm][k] for s in STARTS]) for k in BOOKS} for arm in ['near', 'far', 'n-f']}
    for lineno, line in enumerate(text.splitlines(), 1):
        loc = 'SIDES_TXT/line' + str(lineno)
        if line.startswith('WINDOW '):
            win = line.split()[1]
        m = re.match(r'\[(\w+) \| (AA-[CF])\]', line)
        if m:
            win, cfg = m.groups()
        m = re.match(r'\s+([AB] p[123])\s+(near|far|n-f)\s+(.+)', line)
        if m:
            s, arm, rest = m.groups()
            parts = rest.split('|')
            got = parts[0].split()
            want = [format(all_books[win][cfg][s][arm][k], '+.4f') for k in BOOKS]
            a.same(got, want, loc + '/bookkeeping-row')
            if arm != 'n-f':
                a.same(parts[1].split(), [str(recs[win][cfg][s][arm]), format(freqs[win][cfg][s][arm], '.5f')], loc + '/records-frequency')
            seen['rows'] += 1
            continue
        m = re.match(r'\s+(near|far)\s+arm\s+(sX .+)', line)
        if m:
            arm, rest = m.groups()
            chunks = rest.split(' | ')
            want = []
            for k in ['sX', 'sY', 'M', 'delta']:
                d = desc([all_books[win][cfg][s][arm][k] for s in STARTS])
                want.append('%s %+.4f [%+.4f, %+.4f] %d+/%d-' % (k, d['mean'], d['minimum'], d['maximum'], d['positive'], d['negative']))
            a.same(chunks, want, loc + '/arm-summary')
            seen['arm_summaries'] += 1
            continue
        m = re.match(r'\s+near-far\s+(E1|FOCAL2|PARTNER2|M|sX|sY|delta)\s+(.+)', line)
        if m:
            k, rest = m.groups()
            d = desc([all_books[win][cfg][s]['n-f'][k] for s in STARTS])
            want = '%+.4f [%+.4f, %+.4f] %d+/%d-' % (d['mean'], d['minimum'], d['maximum'], d['positive'], d['negative'])
            a.same(rest, want, loc + '/response-summary')
            seen['response_summaries'] += 1
            continue
        if 'tau, strict-dual bookkeeping' in line or 'tau, two-site-use bookkeeping' in line:
            k = ['PARTNER2', 'FOCAL2', 'delta'] if 'strict-dual' in line else ['sY', 'sX', 'delta', 'M']
            got = re.findall(r'[+-]\d+\.\d+', line)
            want = [format(summary_books[win][cfg]['n-f'][x], '+.4f') for x in k]
            a.same(got, want, loc + '/tau-identity')
            seen['identities'] += 1
            continue
        if '(G(near) = delta)' in line or '(G(far) = delta)' in line or '(Gamma = delta)' in line:
            arm = 'near' if '(G(near)' in line else 'far' if '(G(far)' in line else 'n-f'
            got = re.findall(r'(E1|FOCAL2|PARTNER2|M|sX|sY|delta) ([+-]\d+\.\d+)', line)
            want = [(k, format(summary_books[win]['AA-F'][arm][k] - summary_books[win]['AA-C'][arm][k], '+.4f')) for k in BOOKS]
            a.same([list(x) for x in got], [list(x) for x in want], loc + '/configuration-difference')
            seen['configuration_differences'] += 1
    a.same(seen, dict(rows=72, arm_summaries=8, response_summaries=28, identities=8, configuration_differences=6), 'SIDES_TXT/coverage')
    return seen, summary_books


def main():
    a = Audit()
    source = HERE / 'TIME_BLOCKS_INTERVENTION.json'
    if sha(source) != PIN:
        raise ValueError('Fixed TIME_BLOCKS_INTERVENTION.json hash changed')
    d = load(source)
    p = load(READ / 'direction/PER_RUN.json')['runs']
    recount = load(READ / 'recount/RECOUNT.json')
    rr = recount['runs']
    contract = {r['run_id']: r for r in load(CONF / 'production/package/contract/RUNS.json')['runs']}
    a.same(d['status'], 'REPORT_ONLY_NO_LABEL', 'status')
    a.same(d['starts'], STARTS, 'starts')
    a.same(d['blocks'], SIZES, 'block-sizes')
    a.same(len(d['runs']), 24, 'run-count')
    a.same(sorted(d['runs']), sorted(contract), 'run-identities')
    a.same(recount['status'], 'PASS_SCOPED', 'recount-status')
    source_paths = {
        'GEOMETRY_GATE.json': READ / 'geometry/GEOMETRY_GATE.json',
        'RESULTS.json': READ / 'direction/RESULTS.json', 'PER_RUN.json': READ / 'direction/PER_RUN.json',
        'VALUES.json': READ / 'direction/VALUES.json', 'contract/RUNS.json': CONF / 'production/package/contract/RUNS.json',
        'SCIENCE_LOCK.json': CONF / 'production/locks/SCIENCE_LOCK.json', 'READER_REGISTRATION.json': CONF / 'production/locks/READER_REGISTRATION.json',
        'time_blocks_v0.2.1.py': CONF.parent / 'TIME_STABILITY_20261122/time_blocks_v0.2.1.py',
        'read_intervention.py': CONF / 'readout/read_intervention.py', 'intervention_entry.py': CONF / 'readout/intervention_entry.py'}
    for k, path in source_paths.items():
        a.same(d['source']['sha256'][k], sha(path), 'source/' + k)
    for k, path in [('program_sha256', CONF.parent / 'TIME_STABILITY_20261122/time_blocks_intervention_v0.2.py'),
                    ('core_sha256', source_paths['time_blocks_v0.2.1.py']),
                    ('definition_sha256', CONF.parent / 'TIME_STABILITY_20261122/TIME_BLOCK_DEFINITION_candidate_v0.2.1_2026-11-23.md')]:
        a.same(d['fixed'][k], sha(path), 'fixed/' + k)
    a.same(d['fixed']['primary_rules_changed'], False, 'fixed/primary_rules_changed')
    for win, begin in [('main', 10000), ('main_shift300', 310000)]:
        times = []
        for size in SIZES:
            times.append([float(begin), float(begin + (size - 1) * 100)])
            begin += size * 100
        a.same(d['block_time_ps'][win], times, 'block_time_ps/' + win)
    mine = {}
    for rid, r in d['runs'].items():
        a.same(r['sites_sha256'], rr[rid]['sites_sha256'], rid + '/recount-digest')
        a.same(r['sites_sha256'], p[rid]['sites_sha256'], rid + '/formal-digest')
        mine[rid] = {}
        for win in WINS:
            w, ref, formal = r['windows'][win], rr[rid]['windows'][win], p[rid]['windows'][win]
            m = derive(w['blocks'])
            a.same(w, m, rid + '/' + win)
            totals = [m['records'], m['Y_dual'], m['X_dual']]
            a.same(totals, [ref['D'], ref['class_counts']['PARTNER2'], ref['class_counts']['FOCAL2']], rid + '/' + win + '/recount-NYX')
            comp = {k: ref['class_counts'][k] / ref['D'] for k in CLASSES}
            m.update(composition=comp, contact_frequency=totals[0] / (192 * 2891))
            a.same(w, dict(composition=comp, contact_frequency=m['contact_frequency'], possible_ordered_pairs=192, time_points=2891,
                           formal_delta_prime=formal['delta_prime'], formal_status='REPORTABLE'), rid + '/' + win + '/full')
            a.same(formal, dict(D={'X>Y': totals[0], 'Y>X': totals[0]}, q={'X>Y': comp}, delta_prime=m['value'], status='REPORTABLE',
                                opportunity={'X>Y': {'contact_records': totals[0], 'contact_frequency': m['contact_frequency']}}), rid + '/' + win + '/formal')
            a.same(math.fsum(comp.values()), 1.0, rid + '/' + win + '/composition-sum')
            book_identity(a, books(comp), rid + '/' + win + '/books', m['value'])
            for scope, vals, ys, xs in [('block', m['block_value'], m['block_Y_share'], m['block_X_share']),
                                       ('delete', m['delete_block_value'], m['delete_block_Y_share'], m['delete_block_X_share'])]:
                a.same([y - x for y, x in zip(ys, xs)], vals, rid + '/' + win + '/' + scope + '-identity')
            if win == 'main':
                for half, bb in [('main_h1', w['blocks'][:3]), ('main_h2', w['blocks'][3:])]:
                    h = rr[rid]['windows'][half]
                    a.same([sum(b[j] for b in bb) for j in range(3)], [h['D'], h['class_counts']['PARTNER2'], h['class_counts']['FOCAL2']], rid + '/' + half + '/recount-NYX')
            mine[rid][win] = m
    lookup = {(r['configuration'], r['intervention'], r['batch'] + ' p' + str(r['packing_replica'])): rid for rid, r in contract.items()}
    all_books, records, frequencies, sensitivity, config_means = {}, {}, {}, {}, {}
    for win in WINS:
        all_books[win], records[win], frequencies[win], sensitivity[win], config_means[win] = {}, {}, {}, {}, {}
        for cfg in CFGS:
            all_books[win][cfg], records[win][cfg], frequencies[win][cfg] = {}, {}, {}
            responses = []
            for s in STARTS:
                near_id, far_id = [lookup[(cfg, arm, s)] for arm in ARMS]
                a.same(contract[near_id]['parent_run_id'], contract[far_id]['parent_run_id'], win + '/' + cfg + '/' + s + '/shared-parent')
                n, f = mine[near_id][win], mine[far_id][win]
                response = {}
                for part, key in [('total', 'value'), ('Y_side', 'Y_share'), ('X_side', 'X_share')]:
                    value = n[key] - f[key]
                    piece = dict(value=value,
                        block_value=[x - y for x, y in zip(n['block_' + key], f['block_' + key])],
                        delete_block_value=[x - y for x, y in zip(n['delete_block_' + key], f['delete_block_' + key])])
                    if part == 'total':
                        response.update(piece)
                    else:
                        response[part] = piece
                comp = {k: n['composition'][k] - f['composition'][k] for k in CLASSES}
                response.update(near=near_id, far=far_id, parent_run_id=contract[near_id]['parent_run_id'],
                    composition_response=comp, records=dict(near=n['records'], far=f['records']),
                    contact_frequency=dict(near=n['contact_frequency'], far=f['contact_frequency']),
                    delete_block_range=[min(response['delete_block_value']), max(response['delete_block_value'])],
                    largest_shift=max(abs(v - response['value']) for v in response['delete_block_value']))
                a.same(d['responses'][win][cfg][s], response, win + '/' + cfg + '/' + s + '/synchronous-response')
                a.same(math.fsum(comp.values()), 0.0, win + '/' + cfg + '/' + s + '/composition-response-sum')
                for key in ['value', 'block_value', 'delete_block_value']:
                    total = response[key]
                    y, x = response['Y_side'][key], response['X_side'][key]
                    a.same([u - v for u, v in zip(y, x)] if isinstance(y, list) else y - x, total, win + '/' + cfg + '/' + s + '/' + key + '-identity')
                all_books[win][cfg][s] = {'near': books(n['composition']), 'far': books(f['composition']), 'n-f': books(comp)}
                records[win][cfg][s] = response['records']
                frequencies[win][cfg][s] = response['contact_frequency']
                book_identity(a, books(comp), win + '/' + cfg + '/' + s + '/response-books', response['value'])
                responses.append(response)
            cm = {'composition_response_mean': {k: avg([r['composition_response'][k] for r in responses]) for k in CLASSES}}
            for part in ['total', 'Y_side', 'X_side']:
                rs = responses if part == 'total' else [r[part] for r in responses]
                cm[part] = dict(mean=avg([r['value'] for r in rs]), estimable_starts=6, not_estimable=[],
                    between_start_sd=statistics.stdev(r['value'] for r in rs),
                    block_mean=[avg([r['block_value'][k] for r in rs]) for k in range(6)], block_not_estimable=[[] for _ in range(6)],
                    delete_block_mean=[avg([r['delete_block_value'][k] for r in rs]) for k in range(6)], delete_block_not_estimable=[[] for _ in range(6)])
            a.same(d['configurations'][win][cfg], cm, win + '/' + cfg + '/all-six-means')
            a.same(cm['total']['mean'], recount['statistics'][win]['question1'][cfg]['mean'], win + '/' + cfg + '/tau-recount')
            config_means[win][cfg] = cm
            sensitivity[win][cfg] = dict(full_tau=cm['total']['mean'], between_start_sd=cm['total']['between_start_sd'],
                block_means=cm['total']['block_mean'], delete_block_means=cm['total']['delete_block_mean'],
                largest_group_delete_shift=max(abs(x - cm['total']['mean']) for x in cm['total']['delete_block_mean']),
                per_start={s: dict(full=r['value'], block_range=[min(r['block_value']), max(r['block_value'])], delete_range=r['delete_block_range'],
                    largest_delete_shift=r['largest_shift'], block_opposite_to_full=[k + 1 for k, x in enumerate(r['block_value']) if x * r['value'] < 0],
                    delete_opposite_to_full=[k + 1 for k, x in enumerate(r['delete_block_value']) if x * r['value'] < 0]) for s, r in zip(STARTS, responses)})
            for arm in ARMS:
                rows = [mine[lookup[(cfg, arm, s)]][win] for s in STARTS]
                group = dict(starts=STARTS, mean=avg([r['value'] for r in rows]), estimable_starts=6, not_estimable=[],
                    between_start_sd=statistics.stdev(r['value'] for r in rows), largest_shift_by_start={s: r['largest_shift'] for s, r in zip(STARTS, rows)},
                    block_group_mean=[avg([r['block_value'][k] for r in rows]) for k in range(6)],
                    block_estimable_starts=[6] * 6, block_not_estimable=[[] for _ in range(6)],
                    block_group_mean_Y_share=[avg([r['block_Y_share'][k] for r in rows]) for k in range(6)],
                    block_group_mean_X_share=[avg([r['block_X_share'][k] for r in rows]) for k in range(6)])
                a.same(d['arms'][win][cfg + ' ' + arm], group, win + '/' + cfg + '/' + arm + '/all-six-arm')
        for part in ['total', 'Y_side', 'X_side']:
            f, c = [config_means[win][cfg][part] for cfg in ['AA-F', 'AA-C']]
            a.same(d['difference_of_configurations'][win][part], dict(order='AA-F minus AA-C', value=f['mean'] - c['mean'],
                block_value=[x - y for x, y in zip(f['block_mean'], c['block_mean'])],
                delete_block_value=[x - y for x, y in zip(f['delete_block_mean'], c['delete_block_mean'])]), win + '/difference/' + part)
        a.same(d['difference_of_configurations'][win]['composition_response'],
            {k: config_means[win]['AA-F']['composition_response_mean'][k] - config_means[win]['AA-C']['composition_response_mean'][k] for k in CLASSES}, win + '/difference/composition')
    txt = (HERE / 'SIDES_TWO_BOOKKEEPINGS.txt').read_text()
    a.same(txt.splitlines()[0], 'source sha256 ' + PIN + ' | formal adapter output', 'SIDES_TXT/source')
    text_coverage, book_means = check_text(a, txt, all_books, records, frequencies)
    result = dict(schema='ci-time-independent-arithmetic-audit-v1', status='PASS_SCOPED' if not a.differences else 'FAIL',
        UTC=datetime.now(timezone.utc).isoformat(), comparisons=a.count, max_abs_numeric_difference=a.maximum, tolerance=TOL, differences=a.differences,
        source_sha256={'TIME_BLOCKS_INTERVENTION.json': PIN, 'SIDES_TWO_BOOKKEEPINGS.txt': sha(HERE / 'SIDES_TWO_BOOKKEEPINGS.txt'),
            'PER_RUN.json': sha(READ / 'direction/PER_RUN.json'), 'RECOUNT.json': sha(READ / 'recount/RECOUNT.json'), 'check_time_report.py': sha(__file__)},
        coverage=dict(runs=24, full_run_windows=48, integer_NYX_blocks=288, main_half_NYX_totals=48,
            synchronous_start_window_responses=24, configuration_window_summaries=4, arm_window_summaries=8, printed_rows=text_coverage),
        time_sensitivity=sensitivity, two_bookkeeping_means=book_means,
        not_checked=['Raw frame-to-block assignment or within-block N/Y/X counting; no raw NPZ was opened',
                     'Raw-array hashes were not recomputed; stored digests were cross-checked to previously accepted formal/recount records',
                     'Sampling sufficiency, equilibrium, block independence, physical or causal interpretation',
                     'Zero/low-contact and missing-start runtime branches: none occurred in these 48 full run-windows'],
        scientific_labels_added=False, original_primary_rules_changed=False)
    with (HERE / 'CHECK_TIME_REPORT.json').open('x') as stream:
        json.dump(result, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write('\n')
    print(json.dumps({k: result[k] for k in ['status', 'comparisons', 'max_abs_numeric_difference', 'differences', 'coverage']}, ensure_ascii=False))
    return 0 if result['status'] == 'PASS_SCOPED' else 1


if __name__ == '__main__':
    raise SystemExit(main())
