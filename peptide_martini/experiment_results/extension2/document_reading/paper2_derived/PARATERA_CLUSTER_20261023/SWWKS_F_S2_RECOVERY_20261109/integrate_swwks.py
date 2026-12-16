#!/usr/bin/env python3
"""After recovery: original SWWKS six-start AA-F diagnosis, two mappings.

Only this previously incomplete unit is recomputed. It never promotes sampling
or AA-CG compatibility, and produces a candidate awaiting independent ROOT review.
"""
import argparse,hashlib,importlib.util,json,os,sys
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent;C=HERE.parent
PACKAGE=C/'MONOMER_AAF30/package'
OLD=C/'AA_REMAINING_20261025/dispatch/COLLECTED/remote/MONOMER_AAF30/runs'
AUDIT=C/'SIX_GPU_20261025/AUDIT_20261101'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(ok,msg):
 if not ok:raise ValueError(msg)
def main():
 import numpy as np
 ap=argparse.ArgumentParser();ap.add_argument('--new-run',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 need(not a.output.exists(),'output_exists_no_duplicate_integrate')
 rid='e5mono__SWWKS__AA_F__s2';need(a.new_run.name==rid,'wrong_recovered_run')
 accepted=json.loads((AUDIT/'ROOT_ACCEPTANCE.json').read_text())
 oldaudit=json.loads((AUDIT/'NEW_SCIENCE_AUDIT.json').read_text())
 project=next(p for p in HERE.parents if p.name=='project')
 key=str((AUDIT/'NEW_SCIENCE_AUDIT.json').relative_to(project))
 need(accepted['pins'][key]==sha(AUDIT/'NEW_SCIENCE_AUDIT.json'),'old_acceptance_chain')
 need(json.loads((a.new_run/'NATIVE_EM_QUALIFICATION.json').read_text())['status']=='PASS','new_EM_not_qualified')
 need(json.loads((a.new_run/'PREPARATION_REPAIR.json').read_text())['classification']=='PREPARATION_REPAIR','repair_label')
 expected={x['run_id']:x for x in json.loads((PACKAGE/'QUEUE.json').read_text())['runs']}
 sources=[];pins={}
 for start in range(1,7):
  current=f'e5mono__SWWKS__AA_F__s{start}';d=a.new_run if start==2 else OLD/current
  s=json.loads((d/'SCIENCE/RUN_SUMMARY.json').read_text());t=json.loads((d/'TECHNICAL_COMPLETE.json').read_text())
  need(t['run']==expected[current] and t['terminal']['step']==200000000,'native_identity_target')
  need(s['run_id']==current and s['frames']==40001 and s['analysis_frames']==39001,'reader_scope')
  need(s['reader_sha256']==sha(PACKAGE/'E5/reader.py'),'original_reader')
  for n in ['TECHNICAL_COMPLETE.json','NATIVE_IDENTITY.json','SCIENCE/RUN_SUMMARY.json','SCIENCE/ARRAYS.npz','SCIENCE/CHEMICAL.json']:
   h=sha(d/n);pins[str(d/n)]=h
   if start!=2:need(oldaudit['source_pins'].get(str((d/n).relative_to(C)))==h,'old_accepted_source_changed')
  need(s['source_technical_sha256']==pins[str(d/'TECHNICAL_COMPLETE.json')] and s['array_sha256']==pins[str(d/'SCIENCE/ARRAYS.npz')] and s['chemical_sha256']==pins[str(d/'SCIENCE/CHEMICAL.json')],'new_source_closure')
  sources.append(d)
 for n,h in json.loads((PACKAGE/'MANIFEST.json').read_text())['files'].items():need(sha(PACKAGE/n)==h,'package_changed')
 spec=importlib.util.spec_from_file_location('original_e5_reader',PACKAGE/'E5/reader.py')
 m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 a.output.mkdir(parents=True)
 chemistry=[json.loads((d/'SCIENCE/CHEMICAL.json').read_text()) for d in sources]
 units=[]
 for model in ('M2','M3'):
  arrays=[];extras=[]
  for d in sources:
   with np.load(d/'SCIENCE/ARRAYS.npz') as z:arrays.append(z[model]);extras.append(z[model+'_extra'])
  result=m.clean(m.diagnose_group(arrays,chemistry,extras))
  result.update(sequence='SWWKS',mapping=model,configuration='AA-F',empirical_d_run_means=[float(x[1000:,0].mean()) for x in arrays])
  m.core.atomic_json(a.output/f'SWWKS__{model}__DIAGNOSIS.json',result)
  units.append({k:result[k] for k in ['sequence','mapping','sampling_status','AA_CG_compatibility','empirical_d_run_means']})
 for n,h in pins.items():need(sha(n)==h,'source_changed_during_read')
 m.core.atomic_json(a.output/'INTEGRATION_CANDIDATE.json',{'UTC':m.core.utc(),'status':'CANDIDATE_PENDING_ROOT',
  'physical_runs':6,'newly_recovered_runs':1,'mapping_views':2,'units':units,'source_pins':pins,
  'preparation_repair_sha256':sha(a.new_run/'PREPARATION_REPAIR.json'),'all_18_rerun':False,
  'sampling_promoted':False,'no_automatic_extension':True,'ROOT_scientific_acceptance':False})
 print(json.dumps({'output':str(a.output),'status':'CANDIDATE_PENDING_ROOT','physical_runs':6,'newly_recovered_runs':1}))
if __name__=='__main__':main()

