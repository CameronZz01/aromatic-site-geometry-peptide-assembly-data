#!/usr/bin/env python3
"""Four-arm fixed-horizon effects from accepted A/OFF plus six collected arms."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import statistics

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'G6_AOFF_PREPARATION_20261022'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stats(v):
    if any(x is None for x in v):return {'values':v,'n_values':len(v),'mean':None,'min':None,'max':None,'status':'undefined_member'}
    return {'values':v,'n_values':len(v),'mean':statistics.mean(v),'min':min(v),'max':max(v),'status':'descriptive_value_range_not_CI'}
def values(w):
    b,c,g,r=w['basic'],w['partner_counts'],w['graph'],w['retention']
    out={k:b[v]for k,v in {'O':'O_mean_covered_peptides','d_nm':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides','coverage':'O_coverage_fraction','peptide_mM':'concentration_frame_mean_mM'}.items()}
    out.update({k:c[f+'_all_peptide_frame_equal_mean']for k,f in zip(('nW','nF','I_site'),('site1_partner_count_sum','site2_partner_count_sum','site_shared_partner_count_sum'))})
    out.update(degree=g['crosslayer']['association_partner_degree_2EG_over_N_frame_mean'],LCC=g['largest_component_fraction_mean'],P=g['P_fraction'])
    out.update({f'R{t}':r['lags'][str(t)]['R']['main_start_equal_mean']for t in (1,3,10,30,100)})
    return out
def difference(a,b):return None if a is None or b is None else a-b
def paired_effects(v):
    e={k:[difference(x,a)for x,a in zip(v[arm],v['A'])]for k,arm in [('eH','H'),('eHprime','HPRIME'),('eOFF','OFF')]}
    e['OFF_minus_H']=[difference(x,h)for x,h in zip(v['OFF'],v['H'])]
    e['OFF_minus_Hprime']=[difference(x,h)for x,h in zip(v['OFF'],v['HPRIME'])]
    e['I']=[None if any(x is None for x in triple)else triple[0]-triple[1]-triple[2]for triple in zip(e['eOFF'],e['eH'],e['eHprime'])]
    return e

def build(out):
    out=Path(out);newp=out/'RESULTS.json';oldp=OLD/'COLLECTED/RESULTS.json'
    for rel,digest in json.loads((HERE/'REFERENCE_PINS.json').read_text()).items():
        assert sha(OLD/rel)==digest,'accepted_reference_changed:'+rel
    accepted=OLD/'ACCEPTANCE_20261022/ROOT_ACCEPTANCE.json'
    acceptance=json.loads(accepted.read_text())
    assert acceptance['technical_runs']==acceptance['scientific_runs']==12
    assert acceptance['status']=='ROOT_ACCEPTED_FIXED_HORIZON_SCIENTIFIC_READOUT'
    audit_path=accepted.parent/'independent_small_audit.json'
    assert sha(audit_path)==acceptance['inputs']['independent_small_audit.json']
    audit=json.loads(audit_path.read_text())
    old,new=json.loads(oldp.read_text()),json.loads(newp.read_text())
    assert old['science_complete']==12 and new['science_complete']==6
    for row in old['runs']:
        for win in ('primary','companion'):
            assert values(row['windows'][win])==audit['runs'][row['run_id']]['windows'][win]
    runs={r['run_id']:r for r in old['runs']+new['runs']}
    assert all(r['science_complete']and not r['issues']for r in runs.values())
    tables={}
    for window in ('primary','companion'):
        m={rid:values(r['windows'][window])for rid,r in runs.items()}
        tables[window]={}
        for metric in m['WFD_r1_A']:
            v={arm:[m[f'WFD_r{i}_{arm}'][metric]for i in (1,2,3)]for arm in ('A','H','HPRIME','OFF')}
            wdfa=[m[f'WDF_r{i}_A'][metric]for i in (1,2,3)]
            wdfo=[m[f'WDF_r{i}_OFF'][metric]for i in (1,2,3)]
            e=paired_effects(v)
            tables[window][metric]={
                'WFD_members':{k:stats(x)for k,x in v.items()},
                'paired_by_original_common':{k:stats(x)for k,x in e.items()},
                'fixed_WDF_A_permutation':{k:stats([difference(x,y)for x,y in itertools.product(a,wdfa)])for k,a in v.items()},
                'Hprime_same_condition_WDF_OFF':stats([difference(x,y)for x,y in itertools.product(v['HPRIME'],wdfo)]),
                'fixed_reference_interaction_equals_positive_I_WFD':True,
                'ratios':'not produced automatically; inspect member eOFF support before a descriptive ratio',
                'cross_sequence_3x3_not_nine_independent_repeats':True}
    result={'status':'FOUR_ARM_DESCRIPTIVE_INTEGRATION_PENDING_INDEPENDENT_ROOT_ACCEPTANCE',
            'sources':{str(p):sha(p)for p in (newp,oldp,accepted,audit_path,HERE/'READ_BEFORE.md')},
            'scope':'WFD paired A H Hprime OFF; WDF fixed and same-condition references separately',
            'sampling_PASS':False,'AA_CG_compatibility':'NOT_APPLICABLE','tables':tables}
    (out/'FOUR_ARM_RESULTS.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    lines=['# G6 WFD four-arm fixed-horizon results (pending independent acceptance)','','The original A/OFF were already seen; the added H/H′ are not blind. The raw range over three starts is not a CI; the two windows overlap.',
           'Primary permutation WFD−WDF-A, interaction = +I_WFD; H′ against the same-condition WDF-OFF reference is listed separately. Ratios are not tabulated automatically.','',
           '| window | readout | eH | eH′ | eOFF | I=OFF−H−H′+A |','|---|---|---:|---:|---:|---:|']
    for win,tab in tables.items():
        for metric,row in tab.items():
            means=[row['paired_by_original_common'][k]['mean']for k in ('eH','eHprime','eOFF','I')]
            fmt=lambda x:'undefined'if x is None else f'{x:+.6f}'
            lines.append('| '+win+' | '+metric+' | '+' | '.join(map(fmt,means))+' |')
    lines+=['','Full member values, three-start effects, unpaired permutation ranges and same-condition references are in FOUR_ARM_RESULTS.json.',
            'This automatic integration still needs an independent arithmetic/source check and immediate scientific interpretation; READ_COMPLETE is not equated with final scientific acceptance.','']
    (out/'FOUR_ARM_RESULTS.md').write_text('\n'.join(lines))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=HERE/'COLLECTED');a=p.parse_args();build(a.out)
