"""Audit newly collected E12/E2-F/E5-F scientific arrays, no trajectory or MD.

Preserves source output, failed identities, original estimands and diagnostics.
ROOT grants acceptance separately. Missing E5 starts are never imputed.
"""
from pathlib import Path
from datetime import datetime,timezone
import importlib.util,itertools,json,math,os,sys
for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[n]='1'
sys.dont_write_bytecode=True
import numpy as np
import audit_local as a
HERE=Path(__file__).resolve().parent;C=HERE.parent.parent
AA=C/'AA_REMAINING_20261025';M=C/'MONOMER_AAF30/package'
DATA=AA/'dispatch/COLLECTED/remote'
W={'EARLY':slice(1000,20001),'LATE':slice(20001,40001),'FULL':slice(1000,40001)}
SCALARS=('d','r_cc','theta_BBB','theta_pp','volume_nm3')

def module(name,path):
 a.PINS[str(path.relative_to(C))]=a.sha(path)
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
def close_tree(x,y,label):
 if isinstance(x,dict):
  a.check('replay_keys',isinstance(y,dict)and x.keys()==y.keys(),label)
  for k in x:
   if k in y:close_tree(x[k],y[k],label+'/'+k)
 elif isinstance(x,(list,tuple,np.ndarray)):
  a.check('replay_length',len(x)==len(y),label)
  for i,(p,q)in enumerate(zip(x,y)):close_tree(p,q,label+'/'+str(i))
 elif isinstance(x,(int,float,np.number))and not isinstance(x,bool):a.close('numeric_replay',x,y,1e-10)
 else:a.check('value_replay',x==y,label)
def circular(v):
 r=np.radians(v);return float(np.degrees(np.arctan2(np.sin(r).mean(),np.cos(r).mean())))
def tvd(x,y):return float(.5*np.abs(np.asarray(x)-np.asarray(y)).sum())

def monomer(q,expected,e2,e5):
 rid=q['run_id'];scope=q['scope'];d=DATA/q['output_scope']/'runs'/rid;sci=d/'SCIENCE'
 tech=a.doc(d/'TECHNICAL_COMPLETE.json');s=a.doc(sci/'RUN_SUMMARY.json');identity=a.doc(d/'NATIVE_IDENTITY.json')
 a.check('mono_run_identity',tech['run']==expected and s['run_id']==rid and s['configuration']==identity['configuration']=='AA-F'and s['sequence']==identity['sequence']==q['sequence'],rid)
 a.check('mono400_terminal',tech['terminal']=={'step':200000000,'time_ps':400000.,'ns':400.}and not tech['sampling_claimed'],rid)
 for name,field in [('ARRAYS.npz','array_sha256'),('CHEMICAL.json','chemical_sha256')]:
  p=sci/name;a.PINS[str(p.relative_to(C))]=a.sha(p);a.check('mono_science_SHA',a.sha(p)==s[field],rid+'/'+name)
 a.check('mono_technical_binding',s['source_technical_sha256']==a.sha(d/'TECHNICAL_COMPLETE.json'),rid)
 a.check('mono_scope_boundary',s['frames']==40001 and s['analysis_frames']==39001 and s['two_mappings_one_AA_run']and s['AA_CG_compatibility']=='UNKNOWN',rid)
 a.check('mono_image_record',s['physical_image_lower_bound_min_nm']>1.0 and math.isfinite(s['whole_closure_max_nm']),rid)
 a.check('mono_charged_termini',len(identity['N_terminal_H'])==3 and identity['C_terminal_oxygens']==['O','OXT'] and identity['charge_e']==(-1 if scope=='E2'else 1),rid)
 a.check('mono_residue_identity',len({r['resid']for r in identity['atoms']})==(3 if scope=='E2'else 5),rid)
 if scope=='E2':a.check('mono_ASP_identity',identity['ASP_deprotonated']and len(identity['atoms'])==59,rid)
 else:
  a.check('mono_penta_identity',identity['LYS_protonated']and identity['SER_termini']and identity['no_CG_elastic_or_scFix_terms']and len(identity['LYS_NZ_H'])==3,rid)
  a.check('mono_penta_reader_SHA',s['reader_sha256']==a.sha(M/'E5/reader.py')and s['state_definition_sha256']==e5.STATE_SHA,rid)
 with np.load(sci/'ARRAYS.npz',allow_pickle=False)as z:arrays={k:z[k]for k in z.files}
 a.check('mono_keys',set(arrays)==({'time_ns','volume_nm3','M2','M3'}if scope=='E2'else{'time_ns','volume_nm3','M2','M3','M2_extra','M3_extra','M2_BS','M3_BS'}),rid)
 a.check('mono_full_grid',np.array_equal(arrays['time_ns'],np.arange(40001,dtype=float)*10/1000),rid)
 for k,v in arrays.items():a.check('mono_finite_array',np.isfinite(v).all(),rid+'/'+k)
 a.check('mono_volume',arrays['volume_nm3'].shape==(40001,)and(arrays['volume_nm3']>0).all(),rid)
 chemical=json.loads((sci/'CHEMICAL.json').read_text());a.check('mono_chemistry_frames',len(chemical)==40001,rid)
 chem={k:np.array([r[k]for r in chemical],float)for k in ('r_cc','theta_pp','phi2','psi2','aromatic1_chi1','aromatic2_chi1','aromatic1_chi2',*(['asp_chi1']if scope=='E2'else[]))}
 a.check('mono_chemical_finite',all(np.isfinite(v).all()for v in chem.values()),rid)
 a.check('mono_ring_plane',((chem['theta_pp']>=0)&(chem['theta_pp']<=90)).all(),rid)
 a.check('mono_aromatic_identity',all(r['aromatic1_resname']=='TRP'and r['aromatic2_resname']==('PHE'if scope=='E2'else'TRP')for r in chemical),rid)
 states=None
 if scope=='E2':
  env=e2.diagnostic_env
  states={'phi2_psi2':env['phi_psi_region'](chem['phi2'],chem['psi2'])}
  states.update({k:env['rotamer'](chem[k])for k in ('aromatic1_chi1','aromatic2_chi1','aromatic1_chi2','asp_chi1')})
 out={}
 for model in ('M2','M3'):
  arr=arrays[model];a.check('mono_geometry_shape',arr.shape==(40001,4),rid+'/'+model)
  if scope=='E2':close_tree(e2.summary_windows(arr),s['windows'][model],rid+'/'+model)
  else:
   close_tree(e5.summary_windows(arr,arrays[model+'_extra']),s['windows'][model],rid+'/'+model)
   bs=arrays[model+'_BS'];a.check('mono_BS_shape',bs.shape==(40001,9),rid+'/'+model)
   b,side,r=bs[:,:3],bs[:,3:6],bs[:,6:9]
   a.close('mono_R_equals_B_plus_S',r,b+side,1e-10);a.close('mono_distance_R',np.linalg.norm(r,axis=1),arr[:,0],1e-10)
   ex=arrays[model+'_extra'];a.close('mono_BS_dot',np.sum(b*side,axis=1),ex[:,10],1e-10)
  windows={}
  encoded={g:np.asarray(e2.BINS.encode_seven_readouts(d_nm=arr[:,0],phi_a_deg=arr[:,1],phi_b_deg=arr[:,2],theta_bbb_deg=arr[:,3],grid=g).rows,dtype=np.int64)for g in e2.BINS.GRID_NAMES}
  for w,slice_ in W.items():
   x=arr[slice_];h={}
   for g,enc in encoded.items():
    n_bins=e2.BINS.contract_metadata(g).columns
    h[g]={}
    for j,k in enumerate(e2.BINS.COLUMN_NAMES):
     count=np.bincount(enc[slice_,j],minlength=n_bins[j].n_bins);a.check('mono_histogram_population',count.sum()==len(x),rid+'/'+w+'/'+g+'/'+k);h[g][k]=(count/len(x)).tolist()
   windows[w]={'frames':len(x),'d':float(x[:,0].mean()),'theta_BBB':float(x[:,3].mean()),'phi_a_circular':circular(x[:,1]),'phi_b_circular':circular(x[:,2]),'r_cc':float(chem['r_cc'][slice_].mean()),'theta_pp':float(chem['theta_pp'][slice_].mean()),'volume_nm3':float(arrays['volume_nm3'][slice_].mean()),'histograms':h}
  out[model]={'run_id':rid,'sequence':q['sequence'],'start':q['start'],'scope':scope,'model':model,'windows':windows,'E_vs_L_TVD':{g:{k:tvd(windows['EARLY']['histograms'][g][k],windows['LATE']['histograms'][g][k])for k in e2.BINS.COLUMN_NAMES}for g in e2.BINS.GRID_NAMES}}
 return out,({k:v[1000:]for k,v in states.items()}if states else None)

def six_start(seq,model,runs,states,e2):
 a.check('E2_six_original_starts',len(runs)==6 and [r['start']for r in runs]==['s'+str(i)for i in range(1,7)],seq+'/'+model)
 groups={}
 for w in W:
  groups[w]={'scalar_equal_run':{k:{'mean':float(np.mean([r['windows'][w][k]for r in runs])),'range':[min(r['windows'][w][k]for r in runs),max(r['windows'][w][k]for r in runs)],'by_run':[r['windows'][w][k]for r in runs]}for k in SCALARS},'histograms_equal_run':{g:{k:np.mean([r['windows'][w]['histograms'][g][k]for r in runs],axis=0).tolist()for k in e2.BINS.COLUMN_NAMES}for g in e2.BINS.GRID_NAMES}}
 original_path=DATA/'MONOMER_AAF30'/f'{seq}__{model}__DIAGNOSIS.json'
 a.check('E2_original_diagnosis_exists',original_path.is_file(),str(original_path))
 if not original_path.exists():return {'groups':groups,'diagnosis':'MISSING_ORIGINAL_GROUP_DIAGNOSIS_NO_SAMPLING_UPGRADE'}
 original=a.doc(original_path)
 a.check('E2_diagnosis_identity',original['sequence']==seq and original['mapping']==model and original['configuration']=='AA-F' and original['state_definition_sha256']==e2.STATE_SHA and original['AA_CG_compatibility']=='UNKNOWN',seq+'/'+model)
 close_tree(e2.SAMPLING.derive_block_plan(original['iat_by_run'],run_lengths=[39001]*6,dt_ns=.01),original['block_plan'],'E2_block_plan/'+seq+'/'+model)
 for key in states[0]:
  binding={'schema':e2.SAMPLING.STATE_CONTRACT_SCHEMA,'contract_sha256':e2.STATE_SHA,'state_ids':list(range(4 if key=='phi2_psi2'else 3)),'definition_origin':'EXTERNALLY_FROZEN_PRE_OUTPUT'}
  series=[s[key]for s in states]
  close_tree(e2.SAMPLING.assess_s2_state_exchange(series,state_contract=binding,dt_ns=.01),original['S2'][key],'E2_S2/'+seq+'/'+model+'/'+key)
  close_tree(e2.SAMPLING.assess_s3_population_drift(series,state_contract=binding),original['S3'][key],'E2_S3/'+seq+'/'+model+'/'+key)
 odd_even={}
 for i,key in enumerate(e2.BINS.COLUMN_NAMES):
  byrun=[r['windows']['FULL']['histograms']['primary'][key]for r in runs]
  value=tvd(np.mean([byrun[j]for j in (0,2,4)],axis=0),np.mean([byrun[j]for j in (1,3,5)],axis=0));odd_even[key]=value
  if 'd_hat'in original['S1'][i]:a.close('E2_S1_point',value,original['S1'][i]['d_hat'],1e-10)
 return {'groups':groups,'FULL_odd_even_TVD':odd_even,'E_vs_L_equal_run_TVD':{g:{k:tvd(groups['EARLY']['histograms_equal_run'][g][k],groups['LATE']['histograms_equal_run'][g][k])for k in e2.BINS.COLUMN_NAMES}for g in e2.BINS.GRID_NAMES},'diagnosis':{'original_sha256':a.sha(original_path),'sampling_status':original['sampling_status'],'AA_CG_compatibility':original['AA_CG_compatibility'],'block_plan_status':original['block_plan']['status'],'S1':original['S1'],'S2':original['S2'],'S3':original['S3'],'S4_status':{k:v['status']for k,v in original['S4'].items()},'bootstrap_or_IAT_recomputed':False,'S2_S3_and_S1_points_replayed':True}}

def main():
 start=datetime.now(timezone.utc).isoformat();plan=a.doc(AA/'dispatch/QUEUE_PLAN.json');queue=a.doc(M/'QUEUE.json');expected={q['run_id']:q for q in queue['runs']}
 manifest=a.doc(M/'MANIFEST.json');a.check('original_monomer_manifest',a.sha(M/'MANIFEST.json')==plan['manifest_sha256']['monomer'])
 for rel,h in manifest['files'].items():p=M/rel;a.PINS[str(p.relative_to(C))]=a.sha(p);a.check('monomer_package_SHA',a.sha(p)==h,rel)
 e2=module('paratera_E2F_fixed_reader',M/'E2/reader.py');e5=module('paratera_E5F_fixed_reader',M/'E5/reader.py')
 snapshot=a.doc(AA/'dispatch/COLLECTED/LOCAL_STATUS.json');a.check('fresh_collector_commit',snapshot.get('status')=='SMALL_RESULTS_COLLECTED_NOT_ROOT_ACCEPTED')
 committed={r['run_id']:r for r in snapshot.get('checks',[])}
 perrun=[];e12=[];states={};missing=[]
 for q in plan['runs']:
  if q['scope']not in ('E12','E2','E5'):continue
  d=DATA/q['output_scope']/'runs'/q['run_id'];sci=d/('SCIENCE'if q['package']=='monomer'else'SCIENCE/SMALL_RESULTS')
  if q['run_id']not in committed:missing.append(q['run_id']);continue
  c=committed[q['run_id']];a.check('collector_committed_SHA',c['summary_sha256']==a.sha(sci/'RUN_SUMMARY.json')and c['technical_sha256']==a.sha(d/'TECHNICAL_COMPLETE.json'),q['run_id'])
  if q['scope']=='E12':e12.extend(a.audit_run(q));continue
  result,state=monomer(q,expected[q['run_id']],e2,e5);perrun.extend(result.values())
  if state is not None:states[q['run_id']]=state
  print(json.dumps({'run_checked':q['run_id']}),flush=True)
 groups={}
 for seq,model in itertools.product(('WDF','WFD'),('M2','M3')):
  runs=sorted([r for r in perrun if r['scope']=='E2'and r['sequence']==seq and r['model']==model],key=lambda r:r['start'])
  if len(runs)==6:groups[seq+'_'+model]=six_start(seq,model,runs,[states[r['run_id']]for r in runs],e2)
 contrasts={}
 if len(groups)==4:
  for model,w,k in itertools.product(('M2','M3'),W,SCALARS):
   x=np.array(groups['WFD_'+model]['groups'][w]['scalar_equal_run'][k]['by_run']);y=np.array(groups['WDF_'+model]['groups'][w]['scalar_equal_run'][k]['by_run']);cross=x[:,None]-y[None,:]
   contrasts[f'{model}/{w}/{k}']={'difference_equal_six_run_means':float(x.mean()-y.mean()),'all36_cross_start_range':[float(cross.min()),float(cross.max())],'range_not_CI':True,'unpaired':True}
 for rel,h in list(a.PINS.items()):a.check('source_unchanged',a.sha(C/rel)==h,rel)
 out={'status':'CANDIDATE_SCIENCE_AUDIT_PASS'if not a.FAILURES else'FAIL','started_UTC':start,'finished_UTC':datetime.now(timezone.utc).isoformat(),'collector_snapshot_UTC':snapshot.get('UTC'),'E12_physical_runs':len({r['run_id']for r in e12}),'E12_rows':e12,'monomer_physical_runs':len({r['run_id']for r in perrun}),'monomer_perrun':perrun,'E2_complete_groups':groups,'E2_WFD_minus_WDF':contrasts,'missing_small_readout_run_ids':missing,'checks':dict(a.CHECKS),'check_total':sum(a.CHECKS.values()),'failures':a.FAILURES,'source_pins':a.PINS,'no_ROOT_grant':True,'no_MD_or_remote_access':True,'raw_coordinates_decoded':False,'full_bootstrap_or_IAT_recomputed':False}
 (HERE/'NEW_SCIENCE_AUDIT.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps({k:out[k]for k in ('status','E12_physical_runs','monomer_physical_runs','check_total','failures')},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
