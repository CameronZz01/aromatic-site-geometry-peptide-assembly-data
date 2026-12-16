#!/usr/bin/env python3
"""Finite local collector for the approved G4 free-penta36 only; remote read-only.

Transfers bounded receipts, geometry arrays and scientific summaries, never XTC,
TPR, GRO or other coordinates. Cached SHA values suppress unchanged transfers.
No task is started/stopped on the node. A failed SSH attempt preserves the last
good local snapshot and can retry at the ordinary 600-second interval.
"""
import argparse
import base64
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

HERE=Path(__file__).resolve().parent
REMOTE='<node>/g4_free_penta36_20261022'
PYTHON='<node>/envs/wp2-analysis-20260919-v1/bin/python'
RID_CONFIGURATION={'M2':'M2','M3':'M3_k75'}
RUNS=tuple(f'g4freepenta36__{s}__{c}__s{i}'for s in ('SKWWS','SWKWS','SWWKS')for c in ('M2','M3_k75')for i in range(1,7))
UNITS=tuple(f'SCIENCE/{s}__{m}.json'for s in ('SKWWS','SWKWS','SWWKS')for m in ('M2','M3'))
GLOBALS=('STATUS.json','BUDGET.json','SHORT_PERFORMANCE.json','UNIFORM_BOX_RECEIPT.json','BUILD_FAILURE.json')
RUN_FILES=('BUILD_RECEIPT.json','TECHNICAL_COMPLETE.json','PRODUCTION_STOP.json','SCIENCE_FAILED.json',
           'SCIENCE/READ_COMPLETE.json','SCIENCE/READOUT.json','SCIENCE/geometry.npz')
PATHS=GLOBALS+tuple(f'runs/{rid}/{name}'for rid in RUNS for name in RUN_FILES)+UNITS+('SCIENCE/CONTRASTS.json',)


def utc():return datetime.now(timezone.utc).isoformat()
def digest(raw):return hashlib.sha256(raw).hexdigest()
def load(path):return json.loads(Path(path).read_text())
def encoded(value):return (json.dumps(value,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()


def atomic(path,raw):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.tmp')
    tmp.write_bytes(raw);tmp.replace(path)


def plan_identity():
    path=HERE/'inputs'/'INPUT_PLAN36.json';raw=path.read_bytes();plan=json.loads(raw)
    if len(plan['runs'])!=36 or {r['run_id']for r in plan['runs']}!=set(RUNS):raise ValueError('scope_not_original_approved36')
    if any(r['duration_ns']!=200 or r['discard_ns']!=50 for r in plan['runs']):raise ValueError('duration_or_discard_changed')
    for row in plan['runs']:
        expected=f"g4freepenta36__{row['sequence']}__{RID_CONFIGURATION[row['model']]}__{row['start']}"
        if row['run_id']!=expected:raise ValueError('run_id_vs_physical_model_mismatch')
    return digest(raw)


def known_files(output):
    # Recheck local bytes before claiming the remote file need not be transferred.
    return {relative:digest((output/'remote'/relative).read_bytes())for relative in PATHS if(output/'remote'/relative).is_file()}


def fetch(known):
    script=r'''
import base64,datetime,hashlib,json,pathlib
root=pathlib.Path(ROOT).resolve();known=KNOWN;files={}
for relative in PATHS:
 p=root/relative
 if not p.exists():files[relative]={'present':False};continue
 if not p.is_file() or not p.resolve().is_relative_to(root):raise ValueError('outside_root:'+relative)
 if p.stat().st_size>16*1024*1024:raise ValueError('small_file_size_limit:'+relative)
 raw=p.read_bytes();sha=hashlib.sha256(raw).hexdigest()
 row={'present':True,'sha256':sha,'bytes':len(raw)}
 if known.get(relative)!=sha:row['data_b64']=base64.b64encode(raw).decode()
 files[relative]=row
status=json.loads((root/'STATUS.json').read_text()) if(root/'STATUS.json').is_file()else{}
pid=status.get('pid');alive=False
if isinstance(pid,int)and pid>0:
 proc=pathlib.Path('/proc')/str(pid)/'cmdline'
 try:
  cmd=proc.read_bytes().replace(b'\x00',b' ').decode(errors='replace')
  alive='run_penta.py' in cmd and str(root) in cmd
 except OSError:pass
print(json.dumps({'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'remote_root':str(root),
 'remote_writes':False,'XTC_read_or_transferred':False,'worker_alive':alive,
 'plan_sha256':hashlib.sha256((root/'inputs/INPUT_PLAN36.json').read_bytes()).hexdigest(),'files':files}))
'''.replace('ROOT',repr(REMOTE)).replace('KNOWN',repr(known)).replace('PATHS',repr(PATHS))
    result=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ServerAliveInterval=15',
        '-o','ServerAliveCountMax=2','Gromacs-bj1',PYTHON+' -'],input=script,text=True,capture_output=True,timeout=180)
    if result.returncode:raise RuntimeError('SSH_read_failed:'+result.stderr[-1500:])
    return json.loads(result.stdout)


def integrate(payload, output, expected_plan_sha):
    output=Path(output)
    if payload['remote_root']!=REMOTE or set(payload['files'])!=set(PATHS):raise ValueError('remote_scope_changed')
    if payload['plan_sha256']!=expected_plan_sha:raise ValueError('remote_plan_changed')
    if payload['remote_writes'] or payload['XTC_read_or_transferred']:raise ValueError('not_read_only_small_scope')
    raw={};changed={};transport_bytes=0
    for relative,item in payload['files'].items():
        if not item['present']:continue
        if not 0<=item['bytes']<=16*1024*1024:raise ValueError('small_file_size_limit:'+relative)
        if 'data_b64'in item:
            data=base64.b64decode(item['data_b64'],validate=True);changed[relative]=data;transport_bytes+=len(data)
        else:
            path=output/'remote'/relative
            if not path.is_file():raise ValueError('cached_file_missing:'+relative)
            data=path.read_bytes()
        if len(data)!=item['bytes'] or digest(data)!=item['sha256']:raise ValueError('transport_or_cache_SHA:'+relative)
        raw[relative]=data
    records={p:json.loads(b)for p,b in raw.items()if p.endswith('.json')}
    rows=[]
    for rid in RUNS:
        prefix='runs/'+rid+'/';build=records.get(prefix+'BUILD_RECEIPT.json');tech=records.get(prefix+'TECHNICAL_COMPLETE.json');read=records.get(prefix+'SCIENCE/READ_COMPLETE.json')
        row={'run_id':rid,'build_complete':False,'technical_complete':False,'science_complete':False,'issues':[]}
        if build:
            row['build_complete']=build.get('status')=='BUILD_COMPLETE' and build.get('run_id')==rid and build.get('source_plan_sha256')==expected_plan_sha
        if tech:
            row['technical_complete']=tech.get('status')=='TECHNICAL_COMPLETE' and tech.get('run_id')==rid and tech.get('ns')==200
            build_pin=tech.get('files',{}).get('BUILD_RECEIPT.json',{}).get('sha256')
            if not row['build_complete'] or build_pin!=digest(raw.get(prefix+'BUILD_RECEIPT.json',b'')):
                row['technical_complete']=False;row['issues'].append('build_technical_binding')
        if read:
            if not row['technical_complete']:row['issues'].append('no_matching_technical_complete')
            if read.get('status')!='COMPLETE' or read.get('run_id')!=rid or read.get('frames')!=10001 or read.get('analysis_frames')!=7501:row['issues'].append('read_identity_or_grid')
            for name in ('BUILD_RECEIPT.json','TECHNICAL_COMPLETE.json'):
                if read.get('source_sha256',{}).get(name)!=digest(raw.get(prefix+name,b'')):row['issues'].append('read_source_binding:'+name)
            if set(read.get('output_sha256',{}))!={'geometry.npz','READOUT.json'}:row['issues'].append('read_output_scope')
            for name in ('geometry.npz','READOUT.json'):
                if read.get('output_sha256',{}).get(name)!=digest(raw.get(prefix+'SCIENCE/'+name,b'')):row['issues'].append('read_output_SHA:'+name)
            row['science_complete']=not row['issues']
        row['failure_receipts']=[n for n in ('PRODUCTION_STOP.json','SCIENCE_FAILED.json')if prefix+n in records]
        rows.append(row)
    units={}
    for name in UNITS:
        unit=records.get(name);issues=[]
        if unit:
            seq,model=Path(name).stem.split('__');expected_ids={f'g4freepenta36__{seq}__{RID_CONFIGURATION[model]}__s{i}'for i in range(1,7)}
            if unit.get('status')!='SIX_START_EMPIRICAL_DIAGNOSTICS' or len(unit.get('source_runs',[]))!=6 or {r.get('run_id')for r in unit.get('source_runs',[])}!=expected_ids or unit.get('sequence')!=seq or unit.get('model')!=model:issues.append('unit_scope')
            for source in unit.get('source_runs',[]):
                rid=source.get('run_id');prefix='runs/'+str(rid)+'/SCIENCE/'
                if rid not in RUNS or source.get('READ_COMPLETE_sha256')!=digest(raw.get(prefix+'READ_COMPLETE.json',b'')) or source.get('geometry_sha256')!=digest(raw.get(prefix+'geometry.npz',b'')):issues.append('unit_source_binding:'+str(rid))
        units[name]={'present':bool(unit),'complete':bool(unit)and not issues,'issues':issues}
    contrast=records.get('SCIENCE/CONTRASTS.json');contrast_ok=False
    if contrast:
        expected_contrasts={m+'__SWKWS-minus-'+s for m in ('M2','M3')for s in ('SKWWS','SWWKS')}
        contrast_ok=contrast.get('status')=='COMPLETE' and contrast.get('runs')==36 and contrast.get('units')==6 and len(contrast.get('source_units',{}))==6 and set(contrast.get('comparisons',{}))==expected_contrasts
        for unit,pin in contrast.get('source_units',{}).items():contrast_ok=contrast_ok and 'SCIENCE/'+unit+'.json' in UNITS and pin==digest(raw.get('SCIENCE/'+unit+'.json',b''))
    science=sum(r['science_complete']for r in rows);nunits=sum(r['complete']for r in units.values());status=records.get('STATUS.json',{});state=status.get('state')
    terminal=None
    if science==36 and nunits==6 and contrast_ok:terminal='ALL36_SCIENCE_6_UNITS_AND_CONTRASTS_COLLECTED'
    elif state in ('FINISHED_WITH_OUTSTANDING','STOPPED_WITH_EVIDENCE','COMPLETE'):terminal='QUEUE_TERMINAL_WITH_OUTSTANDING'
    elif status.get('failure')and not payload.get('worker_alive') and not status.get('active_processes'):terminal='QUEUE_STOPPED_WITH_FAILURE_EVIDENCE'
    result={'schema':'G4-free-penta36-local-collector-v1','UTC':utc(),'remote_UTC':payload['UTC'],'plan_sha256':expected_plan_sha,
            'remote_writes':False,'XTC_read_or_transferred':False,'remote_worker_alive':payload.get('worker_alive'),
            'status':status,'budget':records.get('BUDGET.json'),'technical_complete':sum(r['technical_complete']for r in rows),
            'science_complete':science,'units_complete':nunits,'contrasts_complete':contrast_ok,'terminal':terminal,
            'scientific_admission':False,'runs':rows,'units':units,'transferred_files':len(changed),'transferred_bytes':transport_bytes,
            'source_sha256':{p:digest(b)for p,b in raw.items()}}
    # Only commit a whole validated transport snapshot. Scientific missing fields
    # are recorded as incomplete, not silently fixed or replaced by stale copies.
    for path,data in changed.items():atomic(output/'remote'/path,data)
    atomic(output/'RESULTS.json',encoded(result))
    lines=['# G4 free pentapeptide 36: local collection status','',f"UTC {result['UTC']}; remote {result['remote_UTC']}.",
           f"Technically complete {result['technical_complete']}/36; science small files complete {science}/36; six-start units {nunits}/6; contrast table complete {contrast_ok}.",
           f"Queue state {state}; collection exit {terminal or 'continue collecting at 600-second intervals'}.",
           'Collection checks source and output SHA; this is not ROOT scientific acceptance or certification of equilibrium sampling. Original XTC and other production trajectories stay on bj1 and were not copied locally.',
           f"This transfer: {len(changed)} files, {transport_bytes} bytes; unchanged files reused from the local SHA cache.",'',
           '| Run | Technically complete | Science small files complete | Issues |','|---|---|---|---|']
    lines += [f"| {r['run_id']} | {r['technical_complete']} | {r['science_complete']} | {'; '.join(r['issues']+r['failure_receipts'])} |"for r in rows]
    atomic(output/'LOCAL_STATUS.md',('\n'.join(lines)+'\n').encode())
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group();g.add_argument('--once',action='store_true');g.add_argument('--loop',action='store_true')
    p.add_argument('--interval',type=float,default=600);p.add_argument('--out',type=Path,default=HERE/'COLLECTED');a=p.parse_args()
    if a.interval<=0:p.error('positive interval required')
    a.out.mkdir(parents=True,exist_ok=True);plan=plan_identity()
    with(a.out/'.collector.lock').open('a+')as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        while True:
            try:
                result=integrate(fetch(known_files(a.out)),a.out,plan)
                print(json.dumps({k:result[k]for k in ('UTC','technical_complete','science_complete','units_complete','contrasts_complete','terminal','transferred_bytes')}),flush=True)
                if result['terminal']:return 0 if result['terminal']=='ALL36_SCIENCE_6_UNITS_AND_CONTRASTS_COLLECTED'else 2
            except (OSError,ValueError,RuntimeError,subprocess.TimeoutExpired)as error:
                note={'UTC':utc(),'status':'LOCAL_COLLECTION_ERROR','error':str(error),'remote_modified':False,'previous_good_snapshot_preserved':True}
                atomic(a.out/'LAST_ERROR.json',encoded(note));print(json.dumps(note),flush=True)
                if not a.loop:return 1
            if not a.loop:return 0
            time.sleep(a.interval)


if __name__=='__main__':raise SystemExit(main())
