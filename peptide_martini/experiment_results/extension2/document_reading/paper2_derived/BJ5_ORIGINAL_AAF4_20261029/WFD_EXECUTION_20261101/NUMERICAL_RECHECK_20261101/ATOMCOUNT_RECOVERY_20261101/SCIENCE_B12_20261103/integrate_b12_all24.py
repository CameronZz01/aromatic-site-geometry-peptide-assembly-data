#!/usr/bin/env python3
"""Complete original WFD B batch and the two-batch ALL6 set from two preserved execution epochs.

Adapted from SCIENCE_INCREMENT_20261102/A12_BATCH_20261102/integrate_batch.py (e6b708b3...): B12 is wholly in
the atom-count recovery epoch; ALL6 joins the signed A1 epoch exactly as the A12 integration did.

Static/identity math is the original kernel; only the source-root lookup joins
A1 and A2/A3. Every event contrast/mean/range is independently checked with fsum.
This creates a candidate, not ROOT acceptance, and never reads trajectories.
"""
from pathlib import Path
import datetime,hashlib,importlib.util,json,math,os,sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent;H=HERE.parent;N=H.parent;D=N.parents[2];I=H/'SCIENCE_INCREMENT_20261102'
T=D/'THREE_NODE_NEXT_STAGE_20261025/WFD_N200_FOURCELL'
NEW=H/'COLLECTED/wfd24/remote/work';OLD=N/'SEGMENTED_COLLECTED/wfd24/remote/work'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mod(name,p):
    s=importlib.util.spec_from_file_location(name,p);v=importlib.util.module_from_spec(s);sys.modules[name]=v;s.loader.exec_module(v);return v
core=mod('original_wfd_batch_and_event_integrator',T/'BJ5_EXECUTION_20261029/integrate_n200.py')
out=HERE/'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json'
if out.exists():raise RuntimeError('frozen_candidate_no_overwrite')
pins={};checks=0
def need(condition,label):
    global checks
    checks+=1
    if not condition:raise AssertionError(label)
def pin(p):pins[str(p.relative_to(D))]=sha(p)
static_path=HERE/'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json';static=read(static_path);pin(static_path)
need(static['available_physical_runs']==24 and all(static['groups'][g]['status']=='COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED' for g in ('A','B','ALL6')),'ALL24_static_complete')
for rel,digest in static['source_SHA256'].items():need(sha(D/rel)==digest,'static_source_unchanged:'+rel)
previous=read(I/'A12_BATCH_20261102/ROOT_ACCEPTANCE.json');pin(I/'A12_BATCH_20261102/ROOT_ACCEPTANCE.json');pin(I/'ROOT_ACCEPTANCE.json')
need(sha(I/'A12_BATCH_20261102/A12_COMPLETE_SCIENTIFIC_CANDIDATE.json')==previous['files_sha256']['A12_COMPLETE_SCIENTIFIC_CANDIDATE.json'],'previous_A12_signed_unchanged')
pin(I/'A12_BATCH_20261102/A12_COMPLETE_SCIENTIFIC_CANDIDATE.json')
rows=core.queue_rows(T/'package/QUEUE.json');selected=list(rows);loaded={};events={}
for row in selected:
    work=OLD if row['common_id']=='WFD_A1' else NEW
    value,status=core.load_run(work/'science',row);need(value is not None,'static_original_schema')
    actual=read(work/'runs'/row['run_id']/'ACTUAL_PREPARATION.json')
    value['row']['preparation_protocol']=actual['actual_preparation_protocol'];loaded[row['run_id']]=value
    event,status=core.load_events(work/'science',row);need(event is not None,'original_event_schema:'+row['run_id']);events[row['run_id']]=event
    for p in (work/'science'/row['run_id']/'IDENTITY/RUN_EVENTS.json',work/'science'/row['run_id']/'IDENTITY/TARGET_EVENTS.npz',work/'science'/row['run_id']/'ACTUAL_PREPARATION.json'):pin(p)
original_loader=core.load_events
def source_join(_unused,row):
    work=OLD if row['common_id']=='WFD_A1' else NEW
    return original_loader(work/'science',row)
core.load_events=source_join
try:event_integration=core.integrate_events(NEW/'science',rows,loaded,HERE)
finally:core.load_events=original_loader
need(event_integration['validated_event_runs']==24,'event24_complete')
for gname in ('WFD_A','WFD_B','WFD_ALL6'):need(event_integration['groups'][gname]['status']=='COMPLETE_PAIRED_EVENT_INTEGRATION_NOT_ROOT_ACCEPTED',gname+'_event_complete')
for gname,comp,data in [(g,c,v) for g in ('WFD_B','WFD_ALL6') for c,v in event_integration['groups'][g]['comparisons'].items()]:
    window,lag,role=comp.split('/')
    independent={}
    for pair in data['paired_common_box_responses']:
        common=pair['common_id'];corners={r['target_state']+'/'+r['partner_state']:events[r['run_id']]['window_lag_reports'][lag][role][window] for r in selected if r['common_id']==common}
        independent[common]={kind:{}for kind in core.KINDS}
        for field in core.EVENT_FIELDS:
            a,b,c,d=[corners[key]['metrics'][field]['equal_time_pair_mean']for key in ('A/A','OFF/A','A/OFF','OFF/OFF')]
            values=[None]*5 if any(x is None for x in (a,b,c,d))else [math.fsum([b,-a]),math.fsum([d,-c]),math.fsum([c,-a]),math.fsum([d,-b]),math.fsum([d,-c,-b,a])]
            for kind,value in zip(core.KINDS,values):
                got=pair['responses'][kind][field];independent[common][kind][field]=value
                need(got is None if value is None else abs(got-value)<1e-12,'independent_event_pair')
        for field,corner_cov in pair['corner_coverage'].items():
            for cell,cov in corner_cov.items():
                source=corners[cell]['metrics'][field]
                need(cov=={key:source[key]for key in ('defined_time_pairs','all_time_pairs')},'event_defined_pair_coverage')
    for kind,fields in data['paired_response_summary'].items():
        for field,stats in fields.items():
            commons=('WFD_B1','WFD_B2','WFD_B3') if gname=='WFD_B' else ('WFD_A1','WFD_A2','WFD_A3','WFD_B1','WFD_B2','WFD_B3')
            values=[independent[c][kind][field]for c in commons]
            expected=None if any(v is None for v in values)else math.fsum(values)/len(values)
            need(stats['mean'] is None if expected is None else abs(stats['mean']-expected)<1e-12,'independent_event_batch_mean')
            expected_range=None if expected is None else[min(values),max(values)]
            need(stats['range'] is None if expected_range is None else all(abs(a-b)<1e-12 for a,b in zip(stats['range'],expected_range)),'independent_event_batch_range')

# Target and all-peptide companion records are explicitly separate. The latter
# is not a replacement for the preregistered molecule-0 intervention estimand.
target_rows=[];whole_rows=[];whole_cells={}
for row in selected:
    for window in core.WINDOWS:
        w=loaded[row['run_id']]['windows'][window]
        target=w['target_run_mean'];whole=w['whole_box_companion_run_mean']
        head=[row['run_id'],row['common_id'],row['target_state'],row['partner_state'],window]
        target_rows.append(head+[target[f]for f in core.FIELDS]+[target['O_coverage_fraction'],target['n_frames']])
        whole_rows.append(head+[whole[f]for f in core.FIELDS]+[whole['O_coverage'],whole['O_coverage_fraction'],whole['n_frames']])
        need(abs(target['n1_only']-(target['n1']-target['I_site']))<1e-10 and abs(target['n2_only']-(target['n2']-target['I_site']))<1e-10,'target_only_algebra')
        need(abs(whole['n1_only']-(whole['n1']-whole['I_site']))<1e-10 and abs(whole['n2_only']-(whole['n2']-whole['I_site']))<1e-10,'whole_only_algebra')
        key=window+'/'+row['target_state']+'/'+row['partner_state']
        whole_cells.setdefault(key,[]).append({'run_id':row['run_id'],'common_id':row['common_id'],'values':whole})
whole_summary={key:{'per_run':members,'arithmetic_means_and_ranges':{field:core.statistics([r['values'][field]for r in members])for field in core.FIELDS},'role':'ALL_PEPTIDE_COMPANION_NOT_SINGLE_TARGET_REPLACEMENT'}for key,members in whole_cells.items()}
head=['run_id','common_id','target_state','partner_state','window',*core.FIELDS]
core.tsv(HERE/'TARGET_MEMBER_RUNS.tsv',head+['defined_O_frame_fraction','n_frames'],target_rows)
core.tsv(HERE/'WHOLE_BOX_COMPANION_MEMBER_RUNS.tsv',head+['mean_peptide_O_coverage','defined_whole_mean_frame_fraction','n_frames'],whole_rows)
pin(Path(__file__));pin(T/'package/QUEUE.json');pin(Path(core.__file__))
for p in HERE.glob('*.tsv'):pin(p)
new_ids=sorted(r['run_id'] for r in rows if r['batch']=='B')
need(len(new_ids)==12 and all(x in static['members'] for x in new_ids),'exact_B12_new_beyond_ROOT_A12')
result={'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'COMPLETE_WFD_B12_AND_ALL24_SCIENTIFIC_CANDIDATE_NOT_ROOT_ACCEPTED',
 'physical_runs':24,'previously_ROOT_accepted_runs':12,'new_run_ids':new_ids,'new_science_frames':7200,'all_science_frames':14400,
 'independent_common_boxes':['WFD_A1','WFD_A2','WFD_A3','WFD_B1','WFD_B2','WFD_B3'],'B_common_boxes':['WFD_B1','WFD_B2','WFD_B3'],'static_replay_source':str(static_path.relative_to(D)),
 'static_groups':static['groups'],'static_members':static['members'],'whole_box_companion':whole_summary,
 'identity_event_integration':event_integration,'checks':checks,'source_SHA256':pins,
 'original_target_id_0based':0,'actual_preparation_protocol':'double_steep_reset25_emstep1e-4_total30000_v1',
 'sampling_status':'NOT_ASSESSED','AA_CG_compatibility':'UNKNOWN','ROOT_accepted':False,'new_MD':False,'raw_trajectory_redecoded':False,
 'scope':'B batch (three common initial boxes) and the registered two-batch ALL6 set (six boxes), 600ns each. A1 comes from the signed segmented epoch; A2-B3 from the atom-count recovery epoch with the same recorded preparation protocol. Values and ranges are descriptive, not confidence intervals. Endpoint R/LENS/J at 1ns/10ns do not establish continuous lifetime or full association-network properties.'}
core.write_json(out,result)
print(json.dumps({key:result[key]for key in ('UTC','status','physical_runs','new_run_ids','checks')}))
