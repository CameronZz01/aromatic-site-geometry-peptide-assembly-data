"""Read-only local inventory and independent E12 small-array audit, no ROOT grant.

Uses only existing fixed source artifacts. Does not contact Paratera, modify any
source, decode coordinates, start MD, or infer equilibrium/AA-CG compatibility.
"""
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter
import hashlib, itertools, json, math
import numpy as np

HERE = Path(__file__).resolve().parent
C = HERE.parent.parent
AA = C / 'AA_REMAINING_20261025'
MIRROR = AA / 'dispatch/COLLECTED/remote'
PINS, CHECKS, FAILURES = {}, Counter(), []
WINDOWS = {'main': (10000,300000,29001), 'half_1': (10000,155000,14500),
 'half_2': (155000,300000,14501), 'block_1': (10000,82500,7250),
 'block_2': (82500,155000,7250), 'block_3': (155000,227500,7250),
 'block_4': (227500,300000,7251)}
PARTITIONS = [('half_1','half_2'), ('block_1','block_2','block_3','block_4')]
FIELDS = ('n1','n2','I_site','U','A','O','random_E_Jaccard')

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''): h.update(b)
 return h.hexdigest()
def doc(p):
 PINS[str(p.relative_to(C))]=sha(p)
 return json.loads(p.read_text())
def check(name, value, detail=''):
 CHECKS[name]+=1
 if not value: FAILURES.append({'check':name,'detail':detail})
def close(name,x,y,tol=1e-9):
 e=float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
 check(name, math.isfinite(e) and e<=tol, e)

def audit_run(q):
 rid=q['run_id']; run=MIRROR/q['output_scope']/'runs'/rid
 small=run/'SCIENCE/SMALL_RESULTS'
 tech,source,marker=[doc(run/x)for x in ('TECHNICAL_COMPLETE.json','SOURCE_MANIFEST.json','SCIENCE_COMPLETE.json')]
 summary,identity,receipt=[doc(small/x)for x in ('RUN_SUMMARY.json','SOURCE_IDENTITY.json','ARRAY_CHECK.json')]
 check('identity',tech['run']==source['run'] and all(tech['run'][k]==v for k,v in q.items() if k not in ('package','worker','output_scope')),rid)
 check('scope',q['scope']=='E12' and q['expected_ns']==300 and q['N']==32 and q['Na']==51 and q['Cl']==19,rid)
 check('terminal',tech['terminal']=={'step':150000000,'time_ps':300000.,'ns':300.} and not tech['sampling_claimed'],rid)
 check('marker',marker['run_id']==rid and marker['summary_sha256']==sha(small/'RUN_SUMMARY.json'),rid)
 check('source_identity',identity['run_id']==rid and identity['ion_counts']=={'Na':51,'Cl':19} and identity['worker_source_manifest']['sha256']==sha(run/'SOURCE_MANIFEST.json'),rid)
 for key in ('xtc','gro'):check('native_receipt_SHA',identity['inputs'][key]['sha256']==tech['files']['md.'+key],rid+'/'+key)
 check('native_itp_SHA',identity['inputs']['peptide_itp']['sha256']==q['mother_itp_sha256'],rid)
 check('fixed_term_not_sampling',summary['readout_complete'] and summary['sampling_status']=='NOT_ASSESSED' and summary['AA_CG_compatibility']=='UNKNOWN',rid)
 check('original_array_check',receipt['all_checks_match'] and receipt['checked_frames']==29001 and receipt['max_independent_site_difference']==0,rid)
 npz=small/summary['distributions']['path'];PINS[str(npz.relative_to(C))]=sha(npz)
 check('NPZ_SHA',sha(npz)==summary['distributions']['sha256'],rid)
 for remote,digest in identity['source_pins'].items():
  marker='/g6/'
  if marker in remote:
   p=AA/'g6package'/remote.split(marker,1)[1]
   PINS[str(p.relative_to(C))]=sha(p);check('reader_source_SHA',sha(p)==digest,rid+'/'+p.name)
 check('full_fixed_frame_transport',summary['frame_transport']=={'expected_main_frames_at_10ps':29001,'first_selected_time_ps':10000.,'full_fixed_window_at_10ps':True,'intervals_not_10ps':0,'last_selected_time_ps':300000.,'observed_intervals':29000,'selected_frames':29001},rid)
 with np.load(npz,allow_pickle=False)as saved: arrays={k:saved[k]for k in saved.files}
 check('exact_key_count',len(arrays)==1960,rid)
 for k,a in arrays.items():
  check('finite_array',np.isfinite(a).all(),rid+'/'+k)
  if k.endswith('_count'):check('nonnegative_integer',a.dtype.kind in 'iu' and (a>=0).all(),rid+'/'+k)
  if k.startswith('main__'):
   suffix=k.split('__',1)[1]
   for parts in PARTITIONS:
    b=sum(arrays[p+'__'+suffix]for p in parts)
    close('array_window_partition',a/(32*29001),b/(32*29001),1e-12)
 endpoints=[]
 for w,(lo,hi,nframes)in WINDOWS.items():
  win=summary['windows'][w];check('window_identity',win['window_ps']==[lo,hi] and win['frames']==nframes and win['peptide_frames']==32*nframes,rid+'/'+w)
  env=win['actual_box_environment'];check('environment_count',env['counts']=={'Cl':19,'Na':51,'peptides':32,'salt_pairs':19},rid+'/'+w)
  for species,n in [('Cl',19),('Na',51),('peptides',32),('salt_pairs',19)]:close('environment_ratio',env['mean_concentration_mM'][species]/n,env['mean_concentration_mM']['peptides']/32)
  for m,cut in itertools.product(('M2','M3'),('0.55','0.60','0.65')):
   contact=win['mappings'][m]['contacts'][cut];v=contact['means_equal_peptide_within_frame_then_equal_defined_frame']
   close('summary_union',v['n1']+v['n2']-v['I_site'],v['U'])
   close('coverage',contact['O_peptide_frame_coverage'],contact['O_covered_peptide_frames']/(32*nframes))
   check('domains',0<=v['O']<=1 and 0<=v['I_site']<=min(v['n1'],v['n2']) and max(v['n1'],v['n2'])<=v['U']<=31,rid+'/'+w)
   for grid,geom in itertools.product(('primary','sensitivity'),('d','phi_a','phi_b','theta_bbb','d_phi_a','d_phi_b','phi_a_phi_b')):
    stem=f'{w}__{m}__{grid}__{geom}'; contactstem=stem+'__r'+cut.replace('.','p')
    pop=arrays[stem+'__all_count']; covered=arrays[contactstem+'__covered_count'];count=arrays[contactstem+'__site_finite_count'];sums=arrays[contactstem+'__site_sum']
    check('population',int(pop.sum())==32*nframes and int(covered.sum())==contact['O_covered_peptide_frames'],rid+'/'+stem)
    check('coverage_conservation',(covered<=pop).all()and all(np.array_equal(count[:,i],pop)for i in range(5)) and np.array_equal(count[:,5],covered) and np.array_equal(count[:,6],covered),rid+'/'+stem)
    close('array_union',sums[:,0]+sums[:,1]-sums[:,2],sums[:,3],0)
    for i,field in enumerate(FIELDS[:5]):close('independent_endpoint',math.fsum(sums[:,i])/(32*nframes),v[field])
    check('exclusive_nonnegative',(sums[:,0]-sums[:,2]>=0).all()and(sums[:,1]-sums[:,2]>=0).all(),rid+'/'+stem)
   if w=='main':
    for parts in PARTITIONS:
     cc=[summary['windows'][p]['mappings'][m]['contacts'][cut]for p in parts]
     for field in FIELDS:
      weights=[p['defined_frames_by_field'][field]for p in cc]
      close('equal_frame_summary_partition',v[field],math.fsum(p['means_equal_peptide_within_frame_then_equal_defined_frame'][field]*n for p,n in zip(cc,weights))/sum(weights))
   endpoints.append({'run_id':rid,'window':w,'mapping':m,'cutoff':cut,**v,'n1_only':v['n1']-v['I_site'],'n2_only':v['n2']-v['I_site'],'O_coverage':contact['O_peptide_frame_coverage']})
 return endpoints

def main():
 plan=doc(AA/'dispatch/QUEUE_PLAN.json');inventory=[];rows=[]
 for q in plan['runs']:
  d=MIRROR/q['output_scope']/'runs'/q['run_id']; small=d/('SCIENCE'if q['package']=='monomer'else'SCIENCE/SMALL_RESULTS')
  t=(d/'TECHNICAL_COMPLETE.json').exists();summary=doc(small/'RUN_SUMMARY.json')if(small/'RUN_SUMMARY.json').exists()else{}
  f=doc(d/'FAILED.json')if(d/'FAILED.json').exists()else None
  inventory.append({'run_id':q['run_id'],'scope':q['scope'],'technical_local':t,'readout_local':summary.get('readout_complete',False),'historical_FAILED':f,'source_UTC':summary.get('UTC')})
  if q['scope']=='E12' and t and summary.get('readout_complete'): rows.extend(audit_run(q))
 scopes={s:{'planned':sum(x['scope']==s for x in inventory),'technical_local':sum(x['scope']==s and x['technical_local']for x in inventory),'readout_local':sum(x['scope']==s and x['readout_local']for x in inventory)}for s in ('E10','E4','E12','E2','E5')}
 old9=[]
 recovery=C/'RECOVERY_GPU7_20261028';oldq=doc(recovery/'build/QUEUE.json')
 for q in oldq['runs']:
  run=recovery/'COLLECTED/remote'/q['package']/'runs'/q['run_id']
  small=run/('SCIENCE'if q['package']=='bj1'else'SCIENCE/SMALL_RESULTS')
  tech=doc(run/'TECHNICAL_COMPLETE.json')if(run/'TECHNICAL_COMPLETE.json').exists()else None
  summary=doc(small/'RUN_SUMMARY.json')if(small/'RUN_SUMMARY.json').exists()else None
  old9.append({'run_id':q['run_id'],'package':q['package'],'technical_local':tech is not None,'readout_local':bool(summary and summary.get('readout_complete')),'source_UTC':summary.get('UTC')if summary else None})
  if not summary or not tech:continue
  if q['package']=='bj1':
   check('old9_original_target',tech['run']['run_id']==summary['run_id']==q['run_id'] and tech['terminal']=={'step':200000000,'time_ps':400000.,'ns':400.},q['run_id'])
   check('old9_mono_SHA',summary['source_technical_sha256']==sha(run/'TECHNICAL_COMPLETE.json')and summary['array_sha256']==sha(small/'ARRAYS.npz')and summary['chemical_sha256']==sha(small/'CHEMICAL.json'),q['run_id'])
   for name in ('ARRAYS.npz','CHEMICAL.json'):PINS[str((small/name).relative_to(C))]=sha(small/name)
   with np.load(small/'ARRAYS.npz',allow_pickle=False)as a:
    t=a['time_ns'];check('old9_cumulative_grid',len(t)==40001 and np.allclose(t,np.arange(40001)/100,rtol=0,atol=1e-10),q['run_id'])
    for k in a.files:check('old9_finite_arrays',np.isfinite(a[k]).all(),q['run_id']+'/'+k)
    for model,wins in summary['windows'].items():
     for name,w in wins.items():
      mask=(t>=10)&((t<=200)if name=='EARLY'else(t>200)if name=='LATE'else(t<=400))
      check('old9_window_frames',int(mask.sum())==w['frames'],q['run_id']+'/'+model+'/'+name)
      close('old9_d_mean',a[model][mask,0].mean(),w['means']['d'],1e-10)
      close('old9_BBB_mean',a[model][mask,3].mean(),w['means']['theta_BBB'],1e-10)
  else:
   identity=doc(small/'SOURCE_IDENTITY.json');receipt=doc(small/'ARRAY_CHECK.json')
   check('old9_bridge_original_target',tech['target_ns']==300 and tech['terminal_step']==150000000 and tech['XTC_grid']['last_ps']==300000. and identity['run_id']==q['run_id'],q['run_id'])
   check('old9_bridge_receipt_binding',all(identity['inputs'][k]['sha256']==tech['files'][Path(identity['inputs'][k]['path']).name]for k in ('xtc','gro'))and receipt['all_checks_match'],q['run_id'])
   p=small/summary['distributions']['path'];PINS[str(p.relative_to(C))]=sha(p);check('old9_bridge_NPZ_SHA',sha(p)==summary['distributions']['sha256'],q['run_id'])
 acceptance=[]
 for rel in ('AA_REMAINING_20261025/E10_SCIENTIFIC_ACCEPTANCE_20261027/ROOT_ACCEPTANCE.json','AA_REMAINING_20261025/E4_AB24_SCIENTIFIC_INTEGRATION_20261029/ROOT_ACCEPTANCE.json','E3_G6_CG_N32_LOW36/ROOT_COMPLETE36_SCIENCE_ACCEPTANCE.json','E11_G6_CG_N32_HIGH24/SCIENTIFIC_ACCEPTANCE_20261026.json','E9_G4_CG_N32_HIGH24/SCIENTIFIC_ACCEPTANCE_20261025.json'):
  a=doc(C/rel);acceptance.append({'file':rel,'status':a.get('status'),'UTC':a.get('UTC'),'keys':list(a),'source_sha256':sha(C/rel)})
  if 'AA_REMAINING' in rel:
   for n,digest in a.get('files_sha256',a.get('pinned_files_sha256',{})).items():
    if n.lower().startswith(('readme','doc_')):continue
    p=(C/rel).parent/n;PINS[str(p.relative_to(C))]=sha(p);check('accepted_scientific_file_SHA',sha(p)==digest,str(p.relative_to(C)))
 for rel,digest in list(PINS.items()):check('source_unchanged',sha(C/rel)==digest,rel)
 result={'audit_UTC':datetime.now(timezone.utc).isoformat(),'mode':'LOCAL_ONLY_NO_ROOT_GRANT','local_mirror_not_live':True,'scope_counts':scopes,'inventory':inventory,'old9_local':old9,'accepted_evidence':acceptance,'new_E12_candidate_run_ids':sorted({r['run_id']for r in rows}),'E12_rows':rows,'checks':dict(CHECKS),'check_total':sum(CHECKS.values()),'failures':FAILURES,'source_pins':PINS,'limitations':['O endpoint source and partition checks are independent, but pooled NPZ cannot reconstruct original equal-frame O exactly.','No raw coordinate decoding, remote access, MD changes, sampling upgrade or new ROOT acceptance.','Local absent files do not establish remote unstarted state.']}
 (HERE/'LOCAL_AUDIT.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps({k:result[k]for k in ('audit_UTC','scope_counts','new_E12_candidate_run_ids','check_total','failures')},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
