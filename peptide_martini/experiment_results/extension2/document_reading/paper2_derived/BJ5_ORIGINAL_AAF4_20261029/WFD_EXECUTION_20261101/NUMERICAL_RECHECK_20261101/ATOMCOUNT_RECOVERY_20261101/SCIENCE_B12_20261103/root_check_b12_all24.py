#!/usr/bin/env python3
"""ROOT independent source, native-terminal and complete-batch arithmetic check for WFD B12 and the two-batch ALL6 set.

Adapted from SCIENCE_INCREMENT_20261102/A12_BATCH_20261102/root_check.py (6e04c7f6...).

Read existing small scientific arrays only. Never rewrite candidate or raw data.
"""
from pathlib import Path
import datetime, hashlib, importlib.util, json, math, os, sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
H = HERE.parent
D = H.parents[3]
T = D / 'THREE_NODE_NEXT_STAGE_20261025'
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def module(name, p):
    s = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(s); sys.modules[name] = m; s.loader.exec_module(m)
    return m
checks = {'source_SHA256': 0, 'native_and_identity': 0, 'static_arithmetic': 0, 'event_arithmetic': 0}
def need(v, kind):
    checks[kind] += 1
    if not v: raise AssertionError(kind)
def close(a,b,kind):
    need(a is None if b is None else a is not None and abs(a-b) < 1e-11, kind)
c = read(HERE/'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json')
s = read(HERE/'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json')
for obj in (c,s):
    for rel,digest in obj['source_SHA256'].items():
        need(sha(D/rel)==digest, 'source_SHA256')
need(c['physical_runs']==24 and len(c['new_run_ids'])==12 and all(r.endswith(('B1','B2','B3')) for r in c['new_run_ids']), 'native_and_identity')
need(c['static_groups']['B']['expected_runs']==12 and c['static_groups']['ALL6']['expected_runs']==24 and all(c['static_groups'][g]['status']=='COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED' for g in ('A','B','ALL6')), 'native_and_identity')
reader = module('root_original_wfd_reader',T/'WFD_N200_FOURCELL/BJ5_EXECUTION_20261029/read_n200.py')
identity = module('root_original_identity_audit',T/'G4_N200_FOURCELL/PARTNER_IDENTITY_20261029/audit_replay.py')
new_audits=[]
for rid in c['new_run_ids']:
    work=H/'COLLECTED/wfd24/remote/work'
    run=work/'runs'/rid; science=work/'science'/rid
    md=read(run/'MD_RECEIPT.json')
    need(md['checkpoint']['complete'] and md['checkpoint']['step']==30000000 and md['mdrun']['returncode']==0 and md['mdrun']['native_error'] is None,'native_and_identity')
    arr=reader.replay_arrays(science,verify_sources=False)
    ids=identity.audit_one(science,science/'IDENTITY')
    new_audits.append({'run_id':rid,'array_replay':arr,'integer_identity_replay':ids})
GROUPS={'B':['WFD_B1','WFD_B2','WFD_B3'],'ALL6':['WFD_A1','WFD_A2','WFD_A3','WFD_B1','WFD_B2','WFD_B3']}
fields=('O','I_site','U','n1','n2','n1_only','n2_only','A','d')
kinds=('target_OFF_minus_A_given_partner_A','target_OFF_minus_A_given_partner_OFF','partner_OFF_minus_A_given_target_A','partner_OFF_minus_A_given_target_OFF','difference_in_differences')
# Use actual output keys, after checking their fixed order against the original integrator.
core=module('root_original_wfd_integration',T/'WFD_N200_FOURCELL/BJ5_EXECUTION_20261029/integrate_n200.py')
need(len(core.KINDS)==5,'static_arithmetic')
for gkey,commons in GROUPS.items():
  g=c['static_groups'][gkey]
  for window,data in g['windows'].items():
    independent={}
    for pair in data['paired_common_box_responses']:
        common=pair['common_id']; cells={}
        for ts,ps in (('A','A'),('OFF','A'),('A','OFF'),('OFF','OFF')):
            rid='wfdn200__WFD__T'+ts+'__P'+ps+'__'+common.split('_')[-1]
            cells[ts+'/'+ps]=c['static_members'][rid]['windows'][window]['target_run_mean']
        independent[common]={k:{} for k in core.KINDS}
        for f in fields:
            a,b,cc,d=[cells[key][f] for key in ('A/A','OFF/A','A/OFF','OFF/OFF')]
            vals=[math.fsum([b,-a]),math.fsum([d,-cc]),math.fsum([cc,-a]),math.fsum([d,-b]),math.fsum([d,-cc,-b,a])]
            for k,v in zip(core.KINDS,vals):
                close(pair['responses'][k][f],v,'static_arithmetic'); independent[common][k][f]=v
        for x in cells.values():
            close(x['n1_only'],x['n1']-x['I_site'],'static_arithmetic')
            close(x['n2_only'],x['n2']-x['I_site'],'static_arithmetic')
            close(x['U'],x['n1']+x['n2']-x['I_site'],'static_arithmetic')
    for k,fs in data['paired_response_summary'].items():
        for f in fields:
            vs=[independent[x][k][f] for x in commons]
            close(fs[f]['mean'],math.fsum(vs)/len(vs),'static_arithmetic')
            for a,b in zip(fs[f]['range'],(min(vs),max(vs))):close(a,b,'static_arithmetic')
events={}
old=H.parent/'SEGMENTED_COLLECTED/wfd24/remote/work'
new=H/'COLLECTED/wfd24/remote/work'
for common in c['independent_common_boxes']:
    events[common]={}
    for ts,ps in (('A','A'),('OFF','A'),('A','OFF'),('OFF','OFF')):
        rid='wfdn200__WFD__T'+ts+'__P'+ps+'__'+common.split('_')[-1]
        base=old if common=='WFD_A1' else new
        events[common][ts+'/'+ps]=read(base/'science'/rid/'IDENTITY/RUN_EVENTS.json')
for gname,commons,comp,data in [(gn,cs,cp,dv) for gn,cs in (('WFD_B',GROUPS['B']),('WFD_ALL6',GROUPS['ALL6'])) for cp,dv in c['identity_event_integration']['groups'][gn]['comparisons'].items()]:
    win,lag,role=comp.split('/');ind={}
    for p in data['paired_common_box_responses']:
        com=p['common_id'];ind[com]={k:{} for k in core.KINDS}
        for f in core.EVENT_FIELDS:
            vals=[events[com][k]['window_lag_reports'][lag][role][win]['metrics'][f]['equal_time_pair_mean'] for k in ('A/A','OFF/A','A/OFF','OFF/OFF')]
            a,b,cc,d=vals
            expected=[None]*5 if any(v is None for v in vals) else [math.fsum([b,-a]),math.fsum([d,-cc]),math.fsum([cc,-a]),math.fsum([d,-b]),math.fsum([d,-cc,-b,a])]
            for k,v in zip(core.KINDS,expected):
                close(p['responses'][k][f],v,'event_arithmetic');ind[com][k][f]=v
    for k,fs in data['paired_response_summary'].items():
        for f,stats in fs.items():
            vs=[ind[x][k][f] for x in commons]
            mean=None if any(v is None for v in vs) else math.fsum(vs)/len(vs)
            close(stats['mean'],mean,'event_arithmetic')
            if mean is not None:
                for a,b in zip(stats['range'],(min(vs),max(vs))):close(a,b,'event_arithmetic')
result={'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS','checks':checks,'new_run_array_and_integer_identity_audits':new_audits,'files_sha256':{p.name:sha(p) for p in (HERE/'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json',HERE/'integrate_b12_all24.py',HERE/'INCREMENT20_ALL24_SCIENTIFIC_REPLAY.json',HERE/'audit_increment.py',Path(__file__))},'raw_XTC_read':False,'new_MD':False}
out=HERE/'ROOT_INDEPENDENT_REPLAY.json'
if out.exists():raise RuntimeError('no_overwrite_ROOT_check')
out.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
print(json.dumps({'status':result['status'],'checks':checks,'new_physical_runs':len(new_audits)}))
