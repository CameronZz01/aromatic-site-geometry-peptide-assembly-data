#!/usr/bin/env python3
"""Integrate the original mixed24 under READING_NOTE ef383b68, without new gates.

One preselected target per run. Opportunity-normalized endpoint layout entry;
equal-defined-frame O and equal-defined-time-pair R. Paired design blocks, A/B
separate, both windows/lags; pooled six blocks supplementary only. No predictor,
new sampling gate, significance test, trajectory read, or MD dispatch.
"""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import csv,hashlib,json,math
import numpy as np

HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
LAY={'commonP1':5,'commonP2':10,'same_order':9,'cross_order':6,
     'missing_T1P1':14,'missing_T1P2':13,'missing_T2P1':11,'missing_T2P2':7,'four_edges':15}
SINGLE=[1,2,3,4,8,12];SHARED=list(LAY.values());P=[5,10];THREE=[7,11,13,14]
STATE=np.array([0 if v==0 else 1 if not(v>>2) else 3 if not(v&3) else 2 for v in range(16)])
WINDOWS={'primary':(0,300),'late':(300,600)}
CONTRASTS={'target_in_KWW':{'WKW|KWW':1,'KWW|KWW':-1},
 'target_in_WKW':{'WKW|WKW':1,'KWW|WKW':-1},
 'background_for_KWW':{'KWW|WKW':1,'KWW|KWW':-1},
 'background_for_WKW':{'WKW|WKW':1,'WKW|KWW':-1},
 'interaction':{'WKW|WKW':1,'KWW|WKW':-1,'WKW|KWW':-1,'KWW|KWW':1}}
checks=0;maxerr=0.0

def need(ok,why):
 global checks
 checks+=1
 if not bool(ok):raise AssertionError(why)
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(Path(p).read_text())
def safe(x):
 if isinstance(x,dict):return {str(k):safe(v) for k,v in x.items()}
 if isinstance(x,(list,tuple,np.ndarray)):return [safe(v) for v in x]
 if isinstance(x,(np.integer,)):return int(x)
 if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
 if isinstance(x,(bool,np.bool_)):return bool(x)
 return x
def save(p,x):Path(p).write_text(json.dumps(safe(x),ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def mean(x):
 a=np.asarray(x,float);a=a[np.isfinite(a)];return float(a.mean()) if len(a) else None
def ratio(a,b):return float(a/b) if b else None
def close(a,b,why):
 global maxerr
 aa,bb=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
 need(aa.shape==bb.shape and np.array_equal(np.isfinite(aa),np.isfinite(bb)),why+':shape/finite')
 if np.isfinite(aa).any():
  e=float(np.max(np.abs(aa[np.isfinite(aa)]-bb[np.isfinite(bb)])));maxerr=max(maxerr,e);need(e<1e-12,why)
def tsv(path,rows):
 keys=list(dict.fromkeys(k for row in rows for k in row))
 with Path(path).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys,delimiter='\t');w.writeheader()
  for r in rows:w.writerow({k:('' if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v) for k,v in safe(r).items()})
def summary(vals):
 valid=[v for v in vals if v is not None and math.isfinite(v)]
 return {'values':vals,'n_valid':len(valid),'mean':mean(valid),'min':min(valid) if valid else None,'max':max(valid) if valid else None}
def fmt(x):return 'NA' if x is None else f'{x:.6f}'

def main():
 need(not (HERE/'RESULTS.json').exists(),'existing_result_retained_no_silent_recompute')
 lock=load(ROOT/'READING_LOCK.json');queue=load(ROOT/'package/QUEUE.json')
 need(sha(ROOT/'READING_NOTE.md')==lock['reading_note_sha256'],'reading_lock')
 need(sha(ROOT/'package/QUEUE.json')==lock['queue_sha256'] and len(queue['runs'])==24,'queue_lock')
 prep=load(HERE/'NATIVE_PREPARATION.json')
 members=[];static_rows=[];event_rows=[];layout_rows=[];count_arrays={};pins={}
 for row in queue['runs']:
  rid=row['run_id'];base=ROOT/'COLLECTED/runs'/rid;sci=base/'science'
  s=load(sci/'RUN_SUMMARY.json');comp=load(sci/'COMPLETE.json');native=load(base/'native/MD_RECEIPT.json')
  need(s['run_identity']==row and comp['run_id']==rid,'identity:'+rid)
  need(comp['summary_sha256']==sha(sci/'RUN_SUMMARY.json'),'summary_pin:'+rid)
  need(native['status']=='TECHNICALLY_COMPLETE' and native['mdrun']['returncode']==0,'native_complete:'+rid)
  need(native['trajectory']['frames']==30001 and native['trajectory']['last_time_ps']==600000,'native_grid:'+rid)
  need(comp['science_frames']==600 and not s['ROOT_acceptance'],'read_layer:'+rid)
  pins[rid]={p.relative_to(base).as_posix():sha(p) for p in [sci/'RUN_SUMMARY.json',sci/'COMPLETE.json',base/'native/MD_RECEIPT.json']}
  for name,h in s['arrays_sha256'].items():need(sha(sci/name)==h,'array_pin:'+rid+name);pins[rid]['science/'+name]=h
  with np.load(sci/'TARGET_FRAMES.npz',allow_pickle=False) as z:
   fields=z['fields'].tolist();v=z['values'];tp=z['time_ps'];keys=z['residue_keys'];off=z['residue_key_offsets']
  need(np.array_equal(tp,np.arange(500,600000,1000)) and v.shape==(600,13),'sample_grid:'+rid)
  frames=np.repeat(np.arange(600),np.diff(off));left,right=keys//400,keys%400;take=left<2
  full=np.zeros((600,200),np.uint8)
  np.bitwise_or.at(full,(frames[take],right[take]//2),(1<<(2*left[take]+right[take]%2)).astype(np.uint8))
  need(not full[:,0].any(),'no_self:'+rid);L=full[:,1:];state=STATE[L]
  bits=np.stack([(L&3)!=0,(L>>2)!=0],axis=1)
  n1,n2=bits.sum(axis=2).T;I=(state==2).sum(1);U=(state!=0).sum(1)
  close(np.column_stack([n1,n2,I,U,(np.unpackbits(full[:,:,None],axis=2)[:,:,4:]).sum((1,2)),np.divide(I,U,out=np.full(600,np.nan),where=U>0),n1-I,n2-I]),v[:,[fields.index(k) for k in ['n1','n2','I_site','U','A','O','n1_only','n2_only']]],'static_key_replay:'+rid)
  with np.load(sci/'TARGET_EVENTS.npz',allow_pickle=False) as z:events={k:z[k].copy() for k in z.files}
  need(np.array_equal(state,events['partner_states']),'partner_states:'+rid)
  with np.load(sci/'WHOLE_BOX_FRAMES.npz',allow_pickle=False) as z:
   env=z['environment'];envfields=z['environment_fields'].tolist();whole=z['values'];wholefields=z['fields'].tolist()
  fac=1000/(.602214076*env[:,0]);close(env,np.column_stack([env[:,0],fac*200,fac*241,fac*441,fac*241,fac*200]),'environment:'+rid)
  pr=prep['runs'][rid];em=pr['EM_RECEIPT.json']['content'];npt=pr['NPT_RECEIPT.json']['content']
  need(em['Fmax']<10 and em['nominal_steps']<=30000,'EM_qualification:'+rid)
  need(pr['MD_GROMPP.json']['content']['tpr_sha256']==native['sha256']['md.tpr'],'native_TPR_chain:'+rid)
  counts=pr['PREPARED.json']['content']['system']['residue_atom_counts'];need(counts['NA']==241 and counts['CL']==441,'ions:'+rid)
  member={'run_id':rid,'target':row['target_sequence'],'background':row['partner_sequence'],'cell':row['target_sequence']+'|'+row['partner_sequence'],
          'block':row['common_id'],'batch':row['common_id'][0],'static':{},'events':{},'EM_Fmax':em['Fmax'],'EM_steps':em['nominal_steps'],
          'NPT_end_box_nm':npt['coordinates']['box_nm'],'water_beads':counts['W'],'natoms':pr['PREPARED.json']['content']['system']['natoms']}
  for win,(a,b) in WINDOWS.items():
   st={k:mean(v[a:b,fields.index(k)]) for k in ['d','n1','n2','I_site','U','A','O','n1_only','n2_only']}
   st['O_coverage_fraction']=float(np.isfinite(v[a:b,fields.index('O')]).mean())
   st.update({k:mean(env[a:b,j]) for j,k in enumerate(envfields)})
   member['static'][win]=st
   for k,x in st.items():static_rows.append(dict(run_id=rid,cell=member['cell'],block=member['block'],window=win,metric=k,value=x))
   for k in ['O','d','U','I_site','n1_only','n2_only']:close(st[k],s['windows'][win]['target_run_mean'][k],'summary_static:'+rid+win+k)
   for lag in [1,10]:
    io=np.arange(a,b-lag);old,new=L[io],L[io+lag]
    C=np.bincount((16*old.astype(np.int64)+new).ravel(),minlength=256).reshape(16,16)
    need(C.sum()==len(io)*199,'endpoint_count:'+rid)
    tag=f'tau{lag*1000}ps';evmask=(events[tag+'__time_old_ps']>=tp[a])&(events[tag+'__time_new_ps']<=tp[b-1])
    tr=np.zeros((4,4),np.int64)
    for x in range(16):
     for y in range(16):tr[STATE[x],STATE[y]]+=C[x,y]
    need(np.array_equal(tr,events[tag+'__state_transitions'][evmask].sum(0)),'transition_replay:'+rid+win+tag)
    ML=int(C[SINGLE].sum());MC=int(C[SHARED].sum());entry=C[SINGLE].sum(0);hold=C[SHARED].sum(0)
    ep={'single_opportunities':ML,'shared_opportunities':MC,'time_pairs':len(io),
        'single_origin_coverage':float(np.any(np.isin(old,SINGLE),axis=1).mean()),
        'shared_origin_coverage':float(np.any(np.isin(old,SHARED),axis=1).mean()),
        'single_to_shared':ratio(entry[SHARED].sum(),ML),'entry_commonP':ratio(entry[P].sum(),ML),'entry_three_edges':ratio(entry[THREE].sum(),ML),
        'shared_to_shared':ratio(hold[SHARED].sum(),MC),'shared_to_none':ratio(hold[0],MC),
        'shared_to_site1_only':ratio(hold[[1,2,3]].sum(),MC),'shared_to_site2_only':ratio(hold[[4,8,12]].sum(),MC)}
    for name,mask in LAY.items():
     ep['entry_'+name]=ratio(entry[mask],ML)
     layout_rows.append(dict(run_id=rid,cell=member['cell'],block=member['block'],window=win,lag_ns=lag,layout=name,mask=mask,
       entry_count=int(entry[mask]),single_opportunities=ML,entry_probability=ep['entry_'+name],shared_origin_count=int(C[mask].sum()),shared_opportunities=MC,
       shared_origin_fraction=ratio(C[mask].sum(),MC),layout_to_shared=ratio(C[mask,SHARED].sum(),C[mask].sum())))
    for role in ['site1','site2','union']:
     oldb,newb=(bits[io,0],bits[io+lag,0]) if role=='site1' else (bits[io,1],bits[io+lag,1]) if role=='site2' else ((old!=0),(new!=0))
     on,nn=oldb.sum(1),newb.sum(1);ret=(oldb&newb).sum(1);g=nn-ret;lost=on-ret
     rr=np.divide(ret,on,out=np.full(len(io),np.nan),where=on>0)
     lens=np.divide(g+lost,on+nn,out=np.full(len(io),np.nan),where=on+nn>0)
     jj=np.divide(ret,on+nn-ret,out=np.full(len(io),np.nan),where=on+nn-ret>0)
     re=np.column_stack([on,nn,ret,g,lost,rr,lens,jj]);close(re,events[tag+'__'+role+'__events'][evmask],'identity_replay:'+rid+role+win+tag)
     ep['R_'+role]=mean(rr);ep['R_coverage_'+role]=float(np.isfinite(rr).mean())
     if role=='union':ep['LENS_union']=mean(lens);ep['J_union']=mean(jj)
    ref=s['identity_window_lag_reports'][tag]['union'][win]
    for k in ['R','LENS','J']:close(ep[k+'_union'],ref['metrics'][k]['equal_time_pair_mean'],'identity_summary:'+rid+win+k+tag)
    need(len(io)==(299 if lag==1 else 290),'within_window_pairs')
    member['events'][f'{win}|{lag}']=ep
    for k,x in ep.items():event_rows.append(dict(run_id=rid,cell=member['cell'],block=member['block'],window=win,lag_ns=lag,metric=k,value=x))
    count_arrays[rid+'|'+win+'|'+str(lag)]=C
  members.append(member)
 by={(r['cell'],r['block']):r for r in members};need(len(by)==24,'four_cells_six_blocks')
 contrasts=[];group=[];corner=[]
 for domain in ['static','events']:
  keys=list(members[0][domain])
  for key in keys:
   win=key.split('|')[0];lag=int(key.split('|')[1]) if domain=='events' else None
   for metric in members[0][domain][key]:
    if domain=='events' and (metric.endswith('opportunities') or metric=='time_pairs'):continue
    for cn,weights in CONTRASTS.items():
     for block in ['A1','A2','A3','B1','B2','B3']:
      vs={cell:by[(cell,block)][domain][key][metric] for cell in weights}
      value=sum(weights[c]*v for c,v in vs.items()) if all(v is not None for v in vs.values()) else None
      contrasts.append(dict(domain=domain,contrast=cn,block=block,batch=block[0],window=win,lag_ns=lag,metric=metric,value=value))
     for batch,blocks in [('A',['A1','A2','A3']),('B',['B1','B2','B3']),('AB_supplement',['A1','A2','A3','B1','B2','B3'])]:
      vv=[next(x['value'] for x in contrasts if x['domain']==domain and x['contrast']==cn and x['block']==b and x['window']==win and x['lag_ns']==lag and x['metric']==metric) for b in blocks]
      full=all(x is not None for x in vv);positive=sum(x>0 for x in vv if x is not None);negative=sum(x<0 for x in vv if x is not None)
      if cn=='interaction':
       ref=[by[('WKW|KWW',b)][domain][key][metric]-by[('KWW|KWW',b)][domain][key][metric] if all(by[(c,b)][domain][key][metric] is not None for c in ['WKW|KWW','KWW|KWW']) else None for b in blocks]
       alt=[by[('WKW|WKW',b)][domain][key][metric]-by[('KWW|WKW',b)][domain][key][metric] if all(by[(c,b)][domain][key][metric] is not None for c in ['WKW|WKW','KWW|WKW']) else None for b in blocks]
      else:
       ref=[by[(next(c for c,w in weights.items() if w==-1),b)][domain][key][metric] for b in blocks]
       alt=[by[(next(c for c,w in weights.items() if w==1),b)][domain][key][metric] for b in blocks]
      relation='not_estimable' if not full else 'alt_above_ref_ranges' if min(alt)>max(ref) else 'alt_below_ref_ranges' if max(alt)<min(ref) else 'overlap'
      group.append(dict(domain=domain,contrast=cn,batch=batch,window=win,lag_ns=lag,metric=metric,paired_values=vv,
                        mean_difference=mean(vv) if full else None,positive=positive,negative=negative,n_valid=sum(x is not None for x in vv),
                        reference=summary(ref),alternative=summary(alt),range_relation=relation,descriptive_only=True))
    for cell in ['KWW|KWW','WKW|KWW','KWW|WKW','WKW|WKW']:
     for batch,blocks in [('A',['A1','A2','A3']),('B',['B1','B2','B3'])]:
      vv=[by[(cell,b)][domain][key][metric] for b in blocks];corner.append(dict(domain=domain,cell=cell,batch=batch,window=win,lag_ns=lag,metric=metric,**summary(vv)))
 predictions=[dict(prediction=label,**row) for label,contrast,metric in [('P1_target_to_commonP','target_in_KWW','entry_commonP'),('P2_background_to_three_edges','background_for_KWW','entry_three_edges')]
              for row in group if row['domain']=='events' and row['contrast']==contrast and row['metric']==metric and row['batch']!='AB_supplement']
 result={'status':'COMPUTED_SCIENTIFIC_INTEGRATION_CANDIDATE_PENDING_ROOT','UTC':datetime.now(timezone.utc).isoformat(),
   'reading_note_sha256':lock['reading_note_sha256'],'queue_sha256':lock['queue_sha256'],'analysis_sha256':sha(__file__),
   'source_files_sha256':pins,'preparation_snapshot_sha256':sha(HERE/'NATIVE_PREPARATION.json'),
   'members':members,'paired_contrasts':contrasts,'group_contrasts':group,'corner_summaries':corner,'predictions':predictions,
   'checks':checks,'max_regression_abs_difference':maxerr,'physical_runs':24,'independent_blocks':6,'target_per_run':1,
   'sampling_status':'NOT_ASSESSED','AA_CG_compatibility':'UNKNOWN','ROOT_acceptance':False,
   'interpretation':'Original prospective descriptive contrasts; no new predictor or binary success gate; views are not independent repeats.'}
 np.savez_compressed(HERE/'LAYOUT_COUNTS.npz',**count_arrays)
 result['layout_counts_sha256']=sha(HERE/'LAYOUT_COUNTS.npz')
 save(HERE/'RESULTS.json',result);tsv(HERE/'STATIC_RUN_VALUES.tsv',static_rows);tsv(HERE/'ENDPOINT_RUN_VALUES.tsv',event_rows)
 tsv(HERE/'LAYOUT_RUN_VALUES.tsv',layout_rows);tsv(HERE/'PAIRED_CONTRASTS.tsv',contrasts);tsv(HERE/'GROUP_CONTRASTS.tsv',group)
 lines=['# Mixed-sequence four-cell: results under the original pre-read note','',
  'The target is molecule 0; all A, N200, M3 mapping, 0.60nm. A/B each have three common design blocks. The differences in the tables below are the means of three per-block differences; the range relation is between the raw value ranges of the two groups, not a confidence interval.',
  'Common P is mask5+10, three-edge is 7+11+13+14; the denominator is all start opportunities of the six single-site classes, not divided by the number that had already entered the common state.',
  'Multiple windows/multiple lags are not counted as independent repeats; no η/30ns or new binary PASS gate is introduced.','']
 for label in ['P1_target_to_commonP','P2_background_to_three_edges']:
  lines+=['## '+label,'','| Window | Lag ns | Batch | Reference mean | Mean after replacement | Paired difference | Per-block differences | Positive/negative | Raw value range |','|---|---:|---|---:|---:|---:|---|---|---|']
  for r in predictions:
   if r['prediction']!=label:continue
   lines.append('| '+ ' | '.join([r['window'],str(r['lag_ns']),r['batch'],fmt(r['reference']['mean']),fmt(r['alternative']['mean']),fmt(r['mean_difference']),', '.join(fmt(x) for x in r['paired_values']),f"{r['positive']}/{r['negative']}",r['range_relation']])+' |')
  lines.append('')
 lines+=['## Data and boundaries','',f'Complete data for 24 runs; {checks} regression checks, maximum floating-point difference {maxerr:.3g}. Still a scientific candidate pending ROOT; sampling and the AA–CG relation are not upgraded.',
  'Per-run static values, opportunity counts, layout entry, common retention, R, all four-cell differences and differences-in-differences are in the TSVs and RESULTS.json. Pooling of the six blocks is only in AB_supplement.',
  'Concentration is computed per frame from the actual volume; NPT_end_box_nm is the last equilibration frame and is not passed off as a whole-window mean. Angles are not given a simple-mean mechanistic interpretation here; no new geometry-conditioned predictor was run.']
 (HERE/'RESULTS.md').write_text('\n'.join(lines)+'\n')
 print(json.dumps({'runs':24,'checks':checks,'maxerr':maxerr,'predictions':[{'P':r['prediction'],'w':r['window'],'lag':r['lag_ns'],'b':r['batch'],'d':r['mean_difference'],'pos':r['positive'],'neg':r['negative']} for r in predictions]}))

if __name__=='__main__':main()
