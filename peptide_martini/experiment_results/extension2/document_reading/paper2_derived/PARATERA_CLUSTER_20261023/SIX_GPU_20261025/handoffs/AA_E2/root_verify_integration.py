"""ROOT arithmetic check of the new cross-AA integration, using saved evidence."""
import hashlib
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
records = []


def read(path):
    return json.loads(Path(path).read_text())


def check(subject, actual, expected, tol=1e-12):
    if isinstance(expected, (float, int)) and not isinstance(expected, bool):
        ok = abs(actual - expected) <= tol
    else:
        ok = actual == expected
    records.append(dict(subject=subject, pass_check=ok, actual=actual, expected=expected))


def tvd(p, q):
    return math.fsum(abs(a-b) for a, b in zip(p, q)) / 2


def contrast(subject, result, x, y):
    values = [a-b for a in x for b in y]
    check(subject + '/mean', result['difference_equal_six_run_means'], statistics.mean(x)-statistics.mean(y))
    for i, value in enumerate((min(values), max(values))):
        check(subject + '/range/' + str(i), result['all36_cross_run_range'][i], value)


x = read(HERE / 'SCIENTIFIC_INTEGRATION.json')
ind = read(HERE / 'INDEPENDENT_AUDIT.json')
source = read(HERE / 'ROOT_SOURCE_VERIFICATION.json')
check('independent status', ind['status'], 'INDEPENDENT_SMALL_RESULT_AUDIT_PASS')
check('independent failures', ind['failures'], [])
check('source status', source['status'], 'PASS')
check('scope', x['physical_run_count_by_configuration'], {'AA-F': 12, 'AA-C': 12})
check('sampling', x['sampling_status'], 'NOT_YET_SUFFICIENT')
check('compatibility', x['AA_CG_compatibility'], 'UNKNOWN')

for obj, label in ((ind, 'independent'), (x, 'integration')):
    for name, digest in obj['source_pins'].items():
        actual = hashlib.sha256(Path(name).read_bytes()).hexdigest()
        check(label + '/source/' + name, actual, digest)

for key, view in x['views'].items():
    check(key + '/six original physical runs', len(set(view['physical_run_ids'])), 6)
    for window, data in view['windows'].items():
        check(key + '/' + window + '/d mean', statistics.mean(data['d_by_original_start']), data['scalars_equal_run']['d'])
        check(key + '/' + window + '/frames', data['frames_per_run'], {'EARLY':19001, 'LATE':20000, 'FULL':39001}[window])
        for grid, distributions in data['histograms_equal_run'].items():
            for field, p in distributions.items():
                check(key + '/' + window + '/' + grid + '/' + field + '/normalization', math.fsum(p), 1.0)
                check(key + '/' + window + '/' + grid + '/' + field + '/nonnegative', min(p) >= 0, True)
    for field in view['windows']['FULL']['scalars_equal_run']:
        e = view['windows']['EARLY']['scalars_equal_run'][field]
        l = view['windows']['LATE']['scalars_equal_run'][field]
        check(key + '/FULL weighted/' + field, view['windows']['FULL']['scalars_equal_run'][field], (e*19001+l*20000)/39001)
    for grid, distributions in view['windows']['EARLY']['histograms_equal_run'].items():
        for field, p in distributions.items():
            q = view['windows']['LATE']['histograms_equal_run'][grid][field]
            check(key + '/EL/' + grid + '/' + field, view['EARLY_LATE_TVD'][grid][field], tvd(p,q))

for key, result in x['WFD_minus_WDF_d'].items():
    aa, model, window = key.split('/')
    a = x['views'][aa + '/WFD/' + model]['windows'][window]['d_by_original_start']
    b = x['views'][aa + '/WDF/' + model]['windows'][window]['d_by_original_start']
    contrast('arrangement/' + key, result, a, b)

for key, result in x['AA_F_vs_AA_C'].items():
    seq, model, window = key.split('/')
    a = x['views']['AA-F/' + seq + '/' + model]['windows'][window]
    b = x['views']['AA-C/' + seq + '/' + model]['windows'][window]
    contrast('AA contrast/' + key, result['AA_F_minus_AA_C_d'], a['d_by_original_start'], b['d_by_original_start'])
    for field in result['scalar_AA_F_minus_AA_C']:
        check('AA scalar/' + key + '/' + field, result['scalar_AA_F_minus_AA_C'][field], a['scalars_equal_run'][field]-b['scalars_equal_run'][field])
    for grid, distributions in result['AA_F_vs_AA_C_TVD'].items():
        for field, value in distributions.items():
            p, q = a['histograms_equal_run'][grid][field], b['histograms_equal_run'][grid][field]
            check('AA TVD/' + key + '/' + grid + '/' + field, value, tvd(p,q))

for seq in ('WDF', 'WFD'):
    for model in ('M2', 'M3'):
        key = 'AA-F/' + seq + '/' + model
        perrun = sorted([r for r in ind['perrun'] if r['sequence']==seq and r['mapping']==model], key=lambda r:r['start'])
        for window, data in x['views'][key]['windows'].items():
            for i, r in enumerate(perrun):
                check(key + '/' + window + '/independent d/' + str(i), data['d_by_original_start'][i], r['windows'][window]['d_nm'])
            for field, saved in (('d','d_nm'),('r_cc','r_cc_nm'),('theta_BBB','theta_BBB_deg'),('theta_pp','theta_pp_deg'),('volume_nm3','volume_nm3')):
                check(key + '/' + window + '/independent ' + field, data['scalars_equal_run'][field], statistics.mean(r['windows'][window][saved] for r in perrun))

failures = [r for r in records if not r['pass_check']]
out = dict(UTC=datetime.now(timezone.utc).isoformat(), status='PASS' if not failures else 'NEEDS_REVIEW', checks=len(records), failures=len(failures), records=records, independent_math='Python math.fsum/statistics; no integration or producer code imported', scope='New descriptive C/F contrasts, histogram normalization/TVD, window weighting, independent F scalar replay and input SHA', coordinate_redecode=False, IAT_bootstrap_recomputed=False)
(HERE / 'ROOT_INTEGRATION_VERIFICATION.json').write_text(json.dumps(out, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='records'}, ensure_ascii=False, indent=2))
if failures:
    print(json.dumps(failures, ensure_ascii=False, indent=2))
    raise SystemExit(1)
