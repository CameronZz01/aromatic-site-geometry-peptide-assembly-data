"""Bounded local E3 complete36 audit; no ROOT acceptance writes or trajectory reads."""
from datetime import datetime, timezone
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
E3 = HERE.parent/'E3_G6_CG_N32_LOW36'


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def main():
    a = module('accepted_e3_array_audit', E3/'accept_received_science.py')
    expected = {f'{c}_{s}_{b}{i}' for c in ('M2','M3-A','M3-OFF') for s in ('WDF','WFD') for b in ('A','B') for i in (1,2,3)}
    paths = {p.parent.name:p for p in (a.ROOT/'E3/science').glob('*/RESULT.json')}
    previous = a.read(E3/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json')
    status = a.read(a.OUT/'LOCAL_STATUS.json')
    a.need(set(paths) == expected, 'full36_exact_scientific_identity')
    a.need(status['scopes']['E3']['scientific_count'] == 36, 'collector_complete36')
    # The accepted audit had a single exact-coverage check requiring missing2.
    # Replace only that historical coverage expectation; all numerical checks are unchanged.
    original_need = a.need
    def complete_need(ok, why):
        if why == 'E3:exact_coverage':
            ok = set(paths) == expected
        original_need(ok, why)
    a.need = complete_need
    rows, missing = a.audit('E3')
    a.need(not missing and len(rows) == 36, 'complete_array_audit')
    lookup = {r['run_id']:r for r in rows}
    old = [r for r in previous['runs'] if r['scope'] == 'E3']
    a.need(len(old) == 34, 'old_accepted34_domain')
    for row in old:
        current = lookup[row['run_id']]
        for key in ('RESULT_sha256','NPZ_sha256','source_row_sha256'):
            a.need(current[key] == row[key], f'old34_unchanged:{row["run_id"]}:{key}')
    a.need(a.sha(a.OUT/'E3_PARTIAL34_TABLES.json') == previous['E3_PARTIAL34_TABLES_sha256'], 'old34_table_unchanged')

    integration = module('complete_e3_integrator', E3/'integrate_successors.py')
    av, separation, keys = integration.T.accepted_arithmetic()
    source_rows = integration.collect('E3', keys, av)
    regenerated = integration.e3_table(source_rows, av, separation, keys)
    tablepath = a.OUT/'E3_TABLES.json'
    table = a.read(tablepath)
    for key, value in regenerated.items():
        a.need(value == table[key], 'integrated_table_replay:'+key)
    groups = {(g['configuration'],g['sequence'],g['batch'],g['window']):g['stats'] for g in table['groups']}
    a.need(len(groups) == 24, 'six_member_configurations_two_batches_two_windows')
    for g in table['groups']:
        for z in g['stats'].values():
            a.need(len(z['values']) == 3, 'full_three_independent_packings')
    for row in table['C_WFD_minus_WDF']:
        c,b,w,k = (row[t] for t in ('configuration','batch','window','quantity'))
        value = a.difference(groups[c,'WFD',b,w][k]['values'], groups[c,'WDF',b,w][k]['values'])
        for field, expected_value in value.items():
            if isinstance(expected_value,str): a.need(row[field] == expected_value,'independent_C_category')
            else: a.close(row[field],expected_value,'independent_C_'+field)
    for row in table['member_OFF_minus_A']:
        s,b,w,k = (row[t] for t in ('sequence','batch','window','quantity'))
        before = groups['M3-A',s,b,w][k]['values']
        after = groups['M3-OFF',s,b,w][k]['values']
        value = a.difference(after,before)
        for field, expected_value in value.items():
            if isinstance(expected_value,str): a.need(row[field] == expected_value,'independent_response_category')
            else: a.close(row[field],expected_value,'independent_response_'+field)
        a.close(row['common_start_differences'],[y-x for x,y in zip(before,after)],'paired_common_start_response')
    new_ids = ['M3-A_WFD_B1','M3-OFF_WFD_B1']
    recovery = status['E3_recovery_state']
    a.need(recovery['status'] == 'COMPLETE_NOT_ROOT_ACCEPTED' and not recovery['errors'], 'finite_recovery_completed')
    a.need({r['global_run_id'] for r in recovery['scientific']} == {'E3::'+r for r in new_ids}, 'recovery_exact_pair')
    compact = [{k:r[k] for k in ('scope','run_id','RESULT_sha256','NPZ_sha256','source_row_sha256')} for r in rows]
    report = {
        'UTC':datetime.now(timezone.utc).isoformat(), 'status':'PASS_COMPLETE36_LOCAL_SCIENCE_AUDIT_PENDING_ROOT_ACCEPTANCE',
        'n_runs':36,'new_runs':new_ids,'run_windows':72,'peptide_frames':36*19200,'checks':a.checks,'tolerance':1e-12,
        'new_pair_source_and_native_binding':True,'old34_result_array_source_hashes_unchanged':True,'old34_table_unchanged':True,
        'two_batches_three_packings_both_windows':True,'independent_contrasts_and_responses':True,
        'prior_audit_sha256':a.sha(E3/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json'),
        'reused_array_audit_source_sha256':a.sha(E3/'accept_received_science.py'),
        'coverage_adaptation':'Only E3 exact coverage changes from expected missing2 to complete36; all accepted source/NPZ/count/window/block/histogram checks are reused.',
        'local_status_sha256':a.sha(a.OUT/'LOCAL_STATUS.json'),'E3_TABLES_sha256':a.sha(tablepath),
        'script_sha256':a.sha(Path(__file__)),'runs':compact,
        'primary_contrasts':[r for r in table['C_WFD_minus_WDF'] if r['window']=='primary' and r['quantity']in('O','d','n1','n2','I_site','U','A')],
        'primary_member_responses':[r for r in table['member_OFF_minus_A'] if r['window']=='primary' and r['quantity']in('O','d','n1','n2','I_site','U','A')],
        'scope':'Local per-run sources/native receipts/transport, 600x32x11 arrays, exact0.5-599.5ns grid, counts and Jaccard identities, random expectation, disjoint300-frame windows, six50-frame blocks/window and seven histograms; complete36 group/contrast arithmetic.',
        'limits':['No coordinate reread or new MD.','No sampling PASS, graph/R, physical validation or AA-CG compatibility is inferred.','WFD B1 A/OFF use the disclosed common5fs preparation recovery, original packing/seeds and20fs600ns production; original failure remains retained.'],
        'root_acceptance_written':False,
    }
    a.save(HERE/'E3_COMPLETE_AUDIT.json',report)
    print(json.dumps({k:report[k] for k in ('UTC','status','n_runs','checks','E3_TABLES_sha256')}))


if __name__=='__main__':main()
