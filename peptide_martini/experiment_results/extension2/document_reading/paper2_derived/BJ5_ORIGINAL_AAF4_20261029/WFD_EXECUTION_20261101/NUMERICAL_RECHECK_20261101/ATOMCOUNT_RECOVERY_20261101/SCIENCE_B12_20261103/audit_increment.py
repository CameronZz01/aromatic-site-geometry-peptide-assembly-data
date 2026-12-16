#!/usr/bin/env python3
"""Replay only complete original WFD600 small outputs; no trajectory decode.

This is a dated independent candidate, not ROOT acceptance. Earlier signed A1
outputs remain untouched. Selection is explicit and is retained in the output.
"""
from pathlib import Path
import argparse, datetime, hashlib, importlib.util, json, math, os, sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
H=HERE.parent; N=H.parent; D=N.parents[2]
T=D/'THREE_NODE_NEXT_STAGE_20261025/WFD_N200_FOURCELL'
NEW=H/'COLLECTED/wfd24/remote/work'
OLD=N/'SEGMENTED_COLLECTED/wfd24/remote/work'
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads(path.read_text())
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod);return mod
def save(path,value):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n');temp.replace(path)
parser=argparse.ArgumentParser()
parser.add_argument('--run',action='append',required=True)
parser.add_argument('--output',required=True)
args=parser.parse_args()
outpath=HERE/args.output
if outpath.exists(): raise RuntimeError('dated_output_already_exists_no_overwrite')
reader=module('increment_original_WFD_reader',T/'BJ5_EXECUTION_20261029/read_n200.py')
integrator=module('increment_original_WFD_integrator',T/'BJ5_EXECUTION_20261029/integrate_n200.py')
identity=module('increment_independent_integer_identity',D/'THREE_NODE_NEXT_STAGE_20261025/G4_N200_FOURCELL/PARTNER_IDENTITY_20261029/audit_replay.py')
allrows=integrator.queue_rows(T/'package/QUEUE.json')
selected=set(args.run)
if len(selected)!=len(args.run): raise RuntimeError('duplicate_selected_identity')
rows=[r for r in allrows if r['run_id'] in selected]
if len(rows)!=len(selected) or any(r['common_id']=='WFD_A1' for r in rows):
    raise RuntimeError('only_original_remaining20_selected')
pins={};checks=0;audits=[];loaded={}
def pin(path): pins[str(path.relative_to(D))]=sha(path)
def need(condition,label):
    global checks
    checks+=1
    if not condition: raise AssertionError(label)
for row in rows:
    rid=row['run_id'];run=NEW/'runs'/rid;science=NEW/'science'/rid
    md=read(run/'MD_RECEIPT.json');sr=read(run/'SCIENTIFIC_RECEIPT.json')
    need(md['status']=='TECHNICALLY_COMPLETE' and md['checkpoint']['complete'] and md['checkpoint']['step']==30000000,rid+':native600_terminal')
    need(md['mdrun']['returncode']==0 and md['mdrun']['native_error']is None,rid+':native_success')
    for name,digest in sr['outputs'].items():need(sha(science/name)==digest,rid+':receipt:'+name)
    for name,digest in sr['identity_outputs'].items():need(sha(science/'IDENTITY'/name)==digest,rid+':identity_receipt:'+name)
    value,status=integrator.load_run(NEW/'science',row)
    need(value is not None and status['status']=='COMPLETE_VALIDATED',rid+':original_schema')
    actual=read(run/'ACTUAL_PREPARATION.json');em=read(run/'EM_RECEIPT.json');companion=read(science/'ACTUAL_PREPARATION.json')
    need(actual['EM_RECEIPT_SHA256']==sha(run/'EM_RECEIPT.json'),rid+':actual_EM_source')
    need(actual['actual_preparation_protocol']=='double_steep_reset25_emstep1e-4_total30000_v1',rid+':actual_protocol')
    need(em['status']=='TECHNICALLY_COMPLETE' and math.isfinite(em['maximum_force']) and 0<=em['maximum_force']<10 and 25<=em['nominal_steps_used']<=30000,rid+':original_EM_criteria')
    need(companion['original_RUN_SUMMARY_SHA256']==sha(science/'RUN_SUMMARY.json') and companion['run_ACTUAL_PREPARATION_SHA256']==sha(run/'ACTUAL_PREPARATION.json'),rid+':science_companion')
    need(md['actual_preparation_source_SHA256']==sr['actual_preparation_source_SHA256']==sha(run/'ACTUAL_PREPARATION.json'),rid+':MD_science_actual_source')
    replay=reader.replay_arrays(science,verify_sources=False)
    identity_replay=identity.audit_one(science,science/'IDENTITY')
    value['row']['preparation_protocol']=actual['actual_preparation_protocol'];loaded[rid]=value
    summary=read(science/'RUN_SUMMARY.json');native_bound=[]
    for label,item in summary['source_files'].items():
        name=Path(item['path']).name
        if name in md['output_sha256']:
            need(item['sha256']==md['output_sha256'][name],rid+':native_output_binding:'+label);native_bound.append(label)
    audits.append(dict(run_id=rid,array_replay=replay,identity_replay=identity_replay,
        actual_preparation=actual,native_terminal_step=md['checkpoint']['step'],
        actual_MD_seconds=md['mdrun']['elapsed_seconds'],native_performance_ns_per_day=md['performance_ns_per_day'],
        large_output_bindings_checked=native_bound,source_byte_redecode=False,ROOT_acceptance=False))
    for path in [*science.glob('*'),*science.glob('IDENTITY/*'),run/'MD_RECEIPT.json',run/'SCIENTIFIC_RECEIPT.json',run/'ACTUAL_PREPARATION.json',run/'EM_RECEIPT.json']:
        if path.is_file():pin(path)
    print(json.dumps({'run':rid,'status':'STATIC_AND_IDENTITY_REPLAY_PASS'}),flush=True)

# Signed A1 inputs are revalidated for transparent integration, not re-accepted.
a1root=N/'SCIENCE_A1_20261101/ROOT_ACCEPTANCE.json'
pin(a1root)
a1review=N/'SCIENCE_A1_20261101/A1_SCIENTIFIC_REPLAY.json'
need(sha(a1review)==read(a1root)['source_files_sha256']['A1_SCIENTIFIC_REPLAY.json'],'signed_A1_review_binding')
pin(a1review)
for relative,digest in read(a1review)['source_SHA256'].items():
    need(sha(D/relative)==digest,'signed_A1_source_unchanged:'+relative)
for row in [r for r in allrows if r['common_id']=='WFD_A1']:
    value,status=integrator.load_run(OLD/'science',row)
    need(value is not None and status['status']=='COMPLETE_VALIDATED','accepted_A1_schema')
    actual=read(OLD/'runs'/row['run_id']/'ACTUAL_PREPARATION.json')
    value['row']['preparation_protocol']=actual['actual_preparation_protocol'];loaded[row['run_id']]=value
    for path in (OLD/'science'/row['run_id']/'RUN_SUMMARY.json',OLD/'science'/row['run_id']/'COMPLETE.json',OLD/'runs'/row['run_id']/'ACTUAL_PREPARATION.json'):pin(path)
available=[r for r in allrows if r['run_id']in loaded]
commons={}
for common in sorted({r['common_id'] for r in available}):
    members=[r for r in available if r['common_id']==common]
    if len(members)!=4:continue
    commons[common]={}
    for window in integrator.WINDOWS:
        pair=integrator.paired_common(members,loaded,window);commons[common][window]=pair
        cells={(r['target_state'],r['partner_state']):loaded[r['run_id']]['windows'][window]['target_run_mean']for r in members}
        for field in integrator.FIELDS:
            a,b,c,d=[cells[key][field]for key in [('A','A'),('OFF','A'),('A','OFF'),('OFF','OFF')]]
            expected=[None]*5 if any(v is None for v in (a,b,c,d))else [math.fsum([b,-a]),math.fsum([d,-c]),math.fsum([c,-a]),math.fsum([d,-b]),math.fsum([d,-c,-b,a])]
            for kind,value in zip(integrator.KINDS,expected):
                got=pair['responses'][kind][field]
                need(got is None if value is None else abs(got-value)<1e-12,common+':independent_pair_arithmetic')
groups={batch:integrator.complete_group('WFD',batch,[r for r in allrows if batch=='ALL6' or r['batch']==batch],loaded) for batch in ('A','B','ALL6')}
for batch,group in groups.items():
    if group['status']=='PARTIAL':continue
    for window,data in group['windows'].items():
        for kind,fields in data['paired_response_summary'].items():
            for field,stats in fields.items():
                values=[commons[c][window]['responses'][kind][field]for c in group['common_ids']]
                expected=None if any(v is None for v in values)else math.fsum(values)/len(values)
                need(stats['mean'] is None if expected is None else abs(stats['mean']-expected)<1e-12,'independent_group_mean')
                need(stats['range']==(None if expected is None else[min(values),max(values)]),'independent_group_range')
for path in (Path(__file__),Path(reader.__file__),Path(integrator.__file__),Path(identity.__file__),T/'package/QUEUE.json',H/'ROOT_ADOPTION.json',H/'ACTUAL20_TESTS.json'):pin(path)
result=dict(UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='WFD_INCREMENT_SCIENTIFIC_CANDIDATE_REPLAY_PASS',
    selected_original_run_ids=[r['run_id']for r in rows],new_physical_runs=len(rows),previously_ROOT_accepted_A1_runs=4,
    available_physical_runs=len(loaded),science_frames=600*len(rows),identity_endpoint_pairs=sum(a['identity_replay']['endpoint_pairs_checked']for a in audits),
    checks=checks,run_audits=audits,complete_common_boxes=sorted(commons),paired_common_box_responses=commons,groups=groups,
    members={rid:dict(actual_preparation_protocol=v['row']['preparation_protocol'],windows=v['windows'])for rid,v in loaded.items()},
    source_SHA256=pins,raw_trajectory_redecoded=False,new_MD=False,ROOT_acceptance=False,sampling_status='NOT_ASSESSED',AA_CG_compatibility='UNKNOWN',
    interpretation='Finite 600ns single-target readout; independent replicate is the common initial box, not the four arms, frames, or neighbours. Only complete registered batches receive descriptive group summaries; no new CI, test, equilibrium claim or full-association-graph readout.')
save(outpath,result)
print(json.dumps({key:result[key]for key in ('UTC','status','new_physical_runs','available_physical_runs','science_frames','identity_endpoint_pairs','checks','complete_common_boxes')}))
