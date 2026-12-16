#!/usr/bin/env python3
"""Bounded E6 acceptance: independently check arithmetic and native byte identity."""
import datetime as dt
import hashlib
import json
from pathlib import Path
import statistics
import subprocess

HERE=Path(__file__).resolve().parent
OUT=HERE/'ACCEPTANCE_20261024'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    OUT.mkdir(exist_ok=True)
    new=json.loads((HERE/'COLLECTED/RESULTS.json').read_text())
    old=json.loads((HERE.parent/'G6_AOFF_PREPARATION_20261022/COLLECTED/RESULTS.json').read_text())
    full=json.loads((HERE/'COLLECTED/FOUR_ARM_RESULTS.json').read_text())
    assert new['technical_complete']==new['science_complete']==6
    runs={r['run_id']:r for r in new['runs']+old['runs']}
    assert all(not r['issues'] for r in runs.values())
    def v(row,metric,win):
        w=row['windows'][win]
        if metric in ('O','d_nm','A','U','coverage','peptide_mM'):
            key=dict(O='O_mean_covered_peptides',d_nm='distance_mean_nm',A='residue_contact_degree_all_peptides',U='aromatic_partner_degree_all_peptides',coverage='O_coverage_fraction',peptide_mM='concentration_frame_mean_mM')[metric]
            return w['basic'][key]
        if metric in ('nW','nF','I_site'):
            key=dict(nW='site1_partner_count_sum',nF='site2_partner_count_sum',I_site='site_shared_partner_count_sum')[metric]
            return w['partner_counts'][key+'_all_peptide_frame_equal_mean']
        if metric.startswith('R'):return w['retention']['lags'][metric[1:]]['R']['main_start_equal_mean']
        if metric=='degree':return w['graph']['crosslayer']['association_partner_degree_2EG_over_N_frame_mean']
        return w['graph'][dict(LCC='largest_component_fraction_mean',P='P_fraction')[metric]]
    checks=[]
    for win,table in full['tables'].items():
        for metric,row in table.items():
            arms={a:[v(runs[f'WFD_r{i}_{a}'],metric,win) for i in (1,2,3)] for a in ('A','H','HPRIME','OFF')}
            for a,values in arms.items():assert values==row['WFD_members'][a]['values']
            expr={'eH':(1,-1,0,0),'eHprime':(0,-1,1,0),'eOFF':(0,-1,0,1),'OFF_minus_H':(-1,0,0,1),'OFF_minus_Hprime':(0,0,-1,1),'I':(-1,1,-1,1)}
            for name,coefs in expr.items():
                expected=[sum(c*arms[a][i] for c,a in zip(coefs,('H','A','HPRIME','OFF'))) for i in range(3)]
                actual=row['paired_by_original_common'][name]
                assert all(abs(a-b)<1e-12 for a,b in zip(expected,actual['values']))
                assert abs(statistics.mean(expected)-actual['mean'])<1e-12
                checks.append((win,metric,name))
            for r in (runs[f'WFD_r{i}_{a}'] for i in (1,2,3) for a in arms):
                # Exact count identity remains valid under equal all-peptide weighting.
                assert abs(v(r,'nW',win)+v(r,'nF',win)-v(r,'I_site',win)-v(r,'U',win))<1e-11
    script=r'''
import datetime,hashlib,json,pathlib,re
root=pathlib.Path('<node>/second_paper_G6_singleterm6_20261024')
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8<<20),b''):h.update(b)
 return h.hexdigest()
out={'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'runs':{},'read_only':True}
for d in sorted((root/'runs').iterdir()):
 t=json.loads((d/'TECHNICAL_COMPLETE.json').read_text());s=json.loads((d/'SCIENCE/READ_COMPLETE.json').read_text())
 assert t['production_ns']==350 and s['status']=='COMPLETE' and s['selected_frames']==350
 files={}
 for n,e in t['files'].items():
  p=d/n;got={'bytes':p.stat().st_size,'sha256':digest(p)};assert got==e,(d.name,n);files[n]=got
 log=(d/'md.log').read_text()
 assert 'Finished mdrun' in log and 'LINCS WARNING' not in log and 'Fatal error' not in log
 out['runs'][d.name]={'native_files':files,'terminal_ns':350,'production_no_LINCS':True,'science_frames':350}
out['state']=json.loads((root/'STATUS.json').read_text())
out['budget']=json.loads((root/'BUDGET.json').read_text())
print(json.dumps(out))
'''
    result=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15','Gromacs-bj1','<node>/envs/wp2-analysis-20260919-v1/bin/python -'],input=script,text=True,capture_output=True,timeout=600)
    if result.returncode:raise RuntimeError(result.stderr[-4000:])
    native=json.loads(result.stdout);assert len(native['runs'])==6
    (OUT/'NATIVE_BYTE_RECHECK.json').write_text(json.dumps(native,ensure_ascii=False,indent=2)+'\n')
    report={'status':'SCIENTIFIC_ACCEPTANCE_RECOMMENDED','UTC':dt.datetime.now(dt.timezone.utc).isoformat(),'technical_runs':6,'scientific_runs':6,'independent_effect_checks':len(checks),'native_file_checks':sum(len(x['native_files']) for x in native['runs'].values()),'GPU_days':native['budget']['spent_seconds']/86400,'sampling_status':'NOT_ASSESSED','AA_CG_compatibility':'NOT_APPLICABLE','fixed_horizon_only':True,'inputs':{str(p.relative_to(HERE)):sha(p) for p in (HERE/'COLLECTED/RESULTS.json',HERE/'COLLECTED/FOUR_ARM_RESULTS.json',HERE/'READ_BEFORE.md',OUT/'NATIVE_BYTE_RECHECK.json',Path(__file__))}}
    (OUT/'INDEPENDENT_ACCEPTANCE.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(report,ensure_ascii=False))
if __name__=='__main__':main()
