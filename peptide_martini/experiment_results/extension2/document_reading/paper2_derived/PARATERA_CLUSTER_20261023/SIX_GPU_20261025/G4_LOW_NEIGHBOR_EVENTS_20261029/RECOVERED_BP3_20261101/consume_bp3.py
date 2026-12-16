#!/usr/bin/env python3
"""One original Bp3, saved integer chunks only; unchanged accepted event kernel."""
from pathlib import Path
import argparse, datetime, hashlib, importlib.util, itertools, json, math, os, shutil, sys
import numpy as np
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
C=BASE.parents[1]
D=C.parent
P=next(p for p in D.parents if (p/'peptide_martini').is_dir())
RID='g4aa_E1__KWW__AA_C__N32__B__p3'
RUN=HERE/'source'/RID
SMALL=C/'RECOVERY_GPU7_20261028/COLLECTED/remote/m21/runs'/RID/'SCIENCE/SMALL_RESULTS'
OLD=C/'RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION'
INDEX_SHA='94d815a9a28a204d826ff0558729f5d8df4c0f5e0f9fa5f2534a5d9f1dc809f8'
KERNEL=BASE.parent/'G4_NEIGHBOR_EVENTS_20261028/neighbor_events.py'
SMALL_SHA={'SOURCE_IDENTITY.json':'1af33fbdf1293f493e3f5ece6cb5af29c2602e02dd9dacb406eeff7350fd0dd7','RUN_SUMMARY.json':'a7d1671b36b10402991a2e8259ac5251d0f0ebfdce129b780389360f5abb55bd','ARRAY_CHECK.json':'0e8b8203777a9bba7cbefa7dce46a09e9bb7f91bae3ee25400312bd337df33f8','BIN_CONTRACT.json':'9704ad26f883c08b21bc29355d30c4b607f8820b991b36c8dc79992152ad0221','DISTRIBUTIONS.npz':'4ca342c330c79d7d7dd1f1e3174a6fe8c67dc7af41496f1c5ed64f4990ec260f'}
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,x):(HERE/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def module(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def prepare():
 assert all(os.environ.get(n)=='1' for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))
 indexp=RUN/'SCIENCE/arrays/READ_RESULT.json';assert sha(indexp)==INDEX_SHA
 idx=read(indexp);assert idx['transport_complete'] and idx['selected_frames']==29001
 assert idx['first_selected_time_ps']==10000 and idx['last_selected_time_ps']==300000
 assert idx['source_identity']==read(SMALL/'SOURCE_IDENTITY.json')
 assert idx['source_identity']['run_id']==RID
 root=read(OLD/'ROOT_ACCEPTANCE.json');manifest=OLD/'ROOT_PENDING_SOURCES.json'
 assert root['scientific_readout_delivery_accepted'] and sha(manifest)==root['source_manifest_sha256']
 source=read(manifest)
 for p in [SMALL/name for name in SMALL_SHA]+[OLD/'BRIDGE_B12_RESULTS.json']:
  assert source['files'][str(p.relative_to(D))]['sha256']==sha(p)
 # Each local small piece is additionally pinned by the accepted static output.
 static=read(OLD/'BRIDGE_B12_RESULTS.json');assert RID in json.dumps(static)
 total=0;times=[]
 for ch in idx['chunks']:
  p=RUN/'SCIENCE/arrays'/ch['path'];assert p.parent==indexp.parent and sha(p)==ch['sha256'];total+=p.stat().st_size
  with np.load(p,allow_pickle=False)as z:
   t=z['time_ps'];assert len(t)==ch['frames'] and t[0]==ch['first_time_ps'] and t[-1]==ch['last_time_ps']
   assert z['M3_r0p60_residue_keys'].dtype.kind in 'iu' and z['M3_r0p60_residue_key_offsets'].dtype.kind in 'iu'
   times.extend(t.tolist())
 assert len(idx['chunks'])==227 and np.array_equal(times,np.arange(10000,300001,10))
 (RUN/'SCIENCE/SMALL_RESULTS').mkdir(exist_ok=True)
 for name,pin in SMALL_SHA.items():
  assert sha(SMALL/name)==pin;dest=RUN/'SCIENCE/SMALL_RESULTS'/name
  if not dest.exists():shutil.copy2(SMALL/name,dest)
  assert sha(dest)==pin
 original=read(BASE/'EXECUTION_M21/code/source_manifest.json');assert sha(KERNEL)==original['kernel']['sha256']
 row=dict(run_id=RID,sequence='KWW',aa_model='AA-C',batch='B',packing_id=3,remote_run_directory=str(RUN),
          original_remote_directory=idx['source_identity']['run_directory'],arrays_subdir='SCIENCE/arrays',small_sha256=SMALL_SHA,source_identity=idx['source_identity'])
 contract=dict(runs=[row],analysis=original['analysis'],original_manifest_sha256=sha(BASE/'EXECUTION_M21/code/source_manifest.json'),
               source_identity_note='remote_run_directory is a local byte-identical mirror for unmodified consumer; source_identity keeps original Paratera native paths')
 save('SOURCE_CONTRACT.json',contract)
 lock=dict(UTC=now(),post_hoc=True,contract_sha256=sha(HERE/'SOURCE_CONTRACT.json'),source_index_sha256={RID:INDEX_SHA},
           reading_note_sha256=sha(HERE/'README.md'),kernel_sha256=sha(KERNEL),mapping='M3',cutoff_nm=.60,sample_interval_ps=100,lags_ps=[1000,10000])
 save('INPUT_LOCK.json',lock)
 save('SOURCE_VERIFICATION.json',dict(UTC=now(),status='SOURCE_COMPLETE_VERIFIED',chunks=227,frames=29001,index_sha256=INDEX_SHA,
      compressed_chunk_bytes=total,original_ROOT_acceptance_sha256=sha(OLD/'ROOT_ACCEPTANCE.json'),static_source_manifest_sha256=sha(manifest),
      source_identity_sha256=SMALL_SHA['SOURCE_IDENTITY.json'],native_index_source_identity_exact=True,chunk_SHA_all_pass=True,
      first_time_ps=10000,last_time_ps=300000,raw_trajectory_read=False,remote_mutation=False,new_MD=False))
 return row,lock

def consume():
 row,lock=prepare();k=module('unchanged_events_for_Bp3',KERNEL);k.HERE=HERE
 assert not(HERE/'runs'/RID/'RUN_EVENTS.json').exists(),'do not overwrite generated product'
 k.one_run(row,lock)

def audit_and_group():
 resultp=HERE/'runs'/RID/'RUN_EVENTS.json';payloadp=resultp.parent/'SAMPLED_EVENTS.npz'
 result=read(resultp);assert result['sampled_payload_sha256']==sha(payloadp)
 assert result['source_index_sha256']==INDEX_SHA and result['sample_count_regression_exact']
 auditmod=module('accepted_independent_identity_replay',BASE/'audit_m21.py');audit=auditmod.Audit()
 with np.load(payloadp,allow_pickle=False)as z:rows=auditmod.replay_payload(z,result,audit)
 assert not audit.errors
 save('INDEPENDENT_REPLAY.json',dict(UTC=now(),status='PASS',run_id=RID,checks=sum(audit.checks.values()),checks_by_category=dict(audit.checks),
      errors=audit.errors,max_error=audit.max_error,rows=rows,producer_kernel_sha256=sha(KERNEL),independent_kernel_sha256=sha(BASE/'audit_m21.py'),
      result_sha256=sha(resultp),payload_sha256=sha(payloadp),source_verification_sha256=sha(HERE/'SOURCE_VERIFICATION.json'),ROOT_acceptance=False))
 oldroot=read(BASE/'EXECUTION_M21/ROOT_ACCEPTANCE.json');oldp=BASE/'EXECUTION_M21/INDEPENDENT_AUDIT.json'
 assert sha(oldp)==oldroot['files_sha256']['EXECUTION_M21/INDEPENDENT_AUDIT.json']
 old=read(oldp);selected=[r for r in old['rows'] if r['aa_model']=='AA-C']
 ids={r['run_id'] for r in selected};assert len(ids)==5 and RID not in ids
 selected+=rows
 aggregate=module('unchanged_three_run_description',BASE/'aggregate_m21.py')
 for r in selected:
  if r['role']=='union':
   matrix=r['state_transition_counts'];denom=32*r['time_pairs']
   r.update(shared_to_only1=matrix[2][1]/denom,shared_to_only2=matrix[2][3]/denom,
            only1_to_shared=matrix[1][2]/denom,only2_to_shared=matrix[3][2]/denom,none_to_none=matrix[0][0]/denom)
 comparisons=[]
 for lag,role,window in itertools.product((1.,10.),('site1','site2','union'),('main','half_1','half_2')):
  fields=aggregate.METRICS+(aggregate.TRANSITIONS if role=='union' else ())
  comparisons.append(aggregate.contrast(selected,fields,dict(aa_model='AA-C',batch='B',lag_ns=lag,role=role,window=window)))
 save('AAC_B6_IDENTITY_COMPARISON.json',dict(UTC=now(),status='COMPLETE_ORIGINAL_AAC_B6_CANDIDATE_PENDING_ROOT',
      physical_runs=6,original_accepted_five_run_ids=sorted(ids),new_completed_original_run_id=RID,comparisons=comparisons,rows=selected,
      old_ROOT_acceptance_sha256=sha(BASE/'EXECUTION_M21/ROOT_ACCEPTANCE.json'),old_independent_audit_sha256=sha(oldp),
      new_independent_replay_sha256=sha(HERE/'INDEPENDENT_REPLAY.json'),sampling_status='NOT_ASSESSED',AA_CG_compatibility='UNKNOWN',
      endpoint_retention_not_continuous_lifetime=True,raw_ranges_not_CI=True,new_MD=False,ROOT_acceptance=False))
 print(json.dumps(dict(status='CANDIDATE_COMPLETE',run=RID,independent_checks=sum(audit.checks.values()),comparisons=len(comparisons))))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--audit-only',action='store_true');a=ap.parse_args()
 if not a.audit_only:consume()
 audit_and_group()
