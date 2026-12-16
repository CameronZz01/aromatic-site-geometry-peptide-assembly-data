#!/usr/bin/env python3
"""ROOT independent check of the two recovered E5 AA-F runs and of the two complete six-start units (read-only).

New runs: 400 ns terminal, technical/MD receipt cross-pins, reader and state-definition identity, small-output SHA,
and an independent replay of RUN_SUMMARY windows from ARRAYS.npz with the frozen reader's own summary_windows.
Units: SKWWS and SWKWS (6 starts each = 5 accepted old + 1 new) diagnosed with the frozen reader's diagnose_group;
SWWKS stays 5/6 (s2 failed its single small-step EM recheck; no further attempt). Outputs go only to this folder.
"""
from pathlib import Path
import datetime,hashlib,importlib.util,json,math,os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
HERE=Path(__file__).resolve().parent;E=HERE.parent;PC=E.parent
READER=PC/'MONOMER_AAF30/package/E5/reader.py'
OLD=PC/'AA_REMAINING_20261025/dispatch/COLLECTED/remote/MONOMER_AAF30/runs';NEW=E/'COLLECTED/remote/runs'
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('root_e5_reader',READER);R=importlib.util.module_from_spec(spec);sys.modules['root_e5_reader']=R;spec.loader.exec_module(R)
checks={'terminal_and_receipts':0,'reader_and_source_identity':0,'window_replay':0,'unit_source_identity':0}
def need(v,k):
    checks[k]+=1
    if not v:raise AssertionError(k)
def same(a,b,k):
    if isinstance(a,dict):
        need(isinstance(b,dict) and set(a)==set(b),k)
        for x in a:same(a[x],b[x],k)
    elif isinstance(a,(list,tuple)):
        need(isinstance(b,(list,tuple)) and len(a)==len(b),k)
        for x,y in zip(a,b):same(x,y,k)
    elif isinstance(a,float) or isinstance(b,float):
        need(a is not None and b is not None and (abs(float(a)-float(b))<=1e-9*max(1.0,abs(float(a)))) or (a is None and b is None),k)
    else:need(a==b,k)
READER_SHA=sha(READER)
NEWIDS=['e5mono__SKWWS__AA_F__s5','e5mono__SWKWS__AA_F__s2']
runs=[]
for rid in NEWIDS:
    d=NEW/rid;tc=read(d/'TECHNICAL_COMPLETE.json');mdc=read(d/'md.COMPLETE.json');emq=read(d/'NATIVE_EM_QUALIFICATION.json');rs=read(d/'SCIENCE/RUN_SUMMARY.json')
    need(tc['run']['run_id']==rid and tc['terminal']=={'step':200000000,'time_ps':400000.0,'ns':400.0} and tc['sampling_claimed'] is False,'terminal_and_receipts')
    for key,name in (('tpr_sha256','md.tpr'),('gro_sha256','md.gro'),('log_sha256','md.log')):
        if name in tc['files']:need(tc['files'][name]==mdc[key],'terminal_and_receipts')
    need(emq['run_id']==rid and emq['status']=='PASS' and emq['EM_only'] and emq['original_zero_warning_validator'] and emq['emstep']==0.0001 and emq['emtol']==1000,'terminal_and_receipts')
    need(rs['run_id']==rid and rs['readout_complete'] and rs['frames']==40001 and rs['analysis_frames']==39001 and rs['configuration']=='AA-F','terminal_and_receipts')
    need(rs['reader_sha256']==READER_SHA and rs['state_definition_sha256']==R.STATE_SHA,'reader_and_source_identity')
    need(rs['source_technical_sha256']==sha(d/'TECHNICAL_COMPLETE.json'),'reader_and_source_identity')
    need(rs['array_sha256']==sha(d/'SCIENCE/ARRAYS.npz') and rs['chemical_sha256']==sha(d/'SCIENCE/CHEMICAL.json'),'reader_and_source_identity')
    A=np.load(d/'SCIENCE/ARRAYS.npz')
    need(len(A['time_ns'])==40001,'window_replay')
    for m in ('M2','M3'):
        same(R.clean(R.summary_windows(np.asarray(A[m]),np.asarray(A[m+'_extra']))),rs['windows'][m],'window_replay')
    runs.append({'run_id':rid,'terminal_ns':tc['terminal']['ns'],'EM_recheck':'PASS (single small-step SP EM, emstep 1e-4)','readout_frames':rs['frames'],
                 'summary_sha256':sha(d/'SCIENCE/RUN_SUMMARY.json'),'array_sha256':rs['array_sha256']})
units=[]
for seq in ('SKWWS','SWKWS'):
    dirs=[(NEW if f'e5mono__{seq}__AA_F__s{i}' in NEWIDS else OLD)/f'e5mono__{seq}__AA_F__s{i}' for i in range(1,7)]
    summaries=[read(x/'SCIENCE/RUN_SUMMARY.json') for x in dirs]
    for x,s in zip(dirs,summaries):
        need(s['state_definition_sha256']==R.STATE_SHA and s['reader_sha256']==READER_SHA,'unit_source_identity')
        need(s['array_sha256']==sha(x/'SCIENCE/ARRAYS.npz') and s['chemical_sha256']==sha(x/'SCIENCE/CHEMICAL.json'),'unit_source_identity')
    chemistry=[read(x/'SCIENCE/CHEMICAL.json') for x in dirs]
    for model in ('M2','M3'):
        arrays=[np.load(x/'SCIENCE/ARRAYS.npz')[model] for x in dirs];extras=[np.load(x/'SCIENCE/ARRAYS.npz')[model+'_extra'] for x in dirs]
        res=R.clean(R.diagnose_group(arrays,chemistry,extras))
        res.update(sequence=seq,mapping=model,configuration='AA-F',empirical_d_run_means=[float(a[1000:,0].mean()) for a in arrays],
                   members=[str(x.relative_to(PC)) for x in dirs])
        out=HERE/f'{seq}__{model}__DIAGNOSIS.json'
        if out.exists():raise RuntimeError('no_overwrite')
        out.write_text(json.dumps(res,ensure_ascii=False,indent=1,allow_nan=False)+'\n')
        units.append({'sequence':seq,'mapping':model,'sampling_status':res['sampling_status'],'empirical_d_run_means':res['empirical_d_run_means'],'file_sha256':sha(out)})
        print(json.dumps(units[-1]),flush=True)
res={'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS','checks':checks,'new_runs':runs,'complete_six_start_units':units,
     'incomplete_unit':{'sequence':'SWWKS','starts_available':5,'missing':'e5mono__SWWKS__AA_F__s2','reason':'single small-step EM recheck failed (LINCS WARNING); no automatic retry or parameter sweep'},
     'reader_sha256':READER_SHA,'state_definition_sha256':R.STATE_SHA,'script_sha256':sha(Path(__file__)),'raw_XTC_read':False,'new_MD':False}
out=HERE/'ROOT_INDEPENDENT_CHECK.json'
if out.exists():raise RuntimeError('no_overwrite')
out.write_text(json.dumps(res,ensure_ascii=False,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':'PASS','checks':checks}))
