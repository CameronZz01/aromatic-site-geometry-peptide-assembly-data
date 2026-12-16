"""Independent saved-array review; no MD or trajectory decoding."""
from pathlib import Path
from decimal import Decimal
import ast,datetime,hashlib,importlib.util,json,shlex,subprocess
import numpy as np
HERE=Path(__file__).resolve().parent;PKG=HERE.parent;DATA=PKG/'COLLECTED/remote'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_bytes())
def save(n,v):
 with(HERE/n).open('x')as f:json.dump(v,f,indent=2,ensure_ascii=False);f.write('\n')
def same(a,b):assert np.allclose(a,b,rtol=0,atol=2e-12),(np.max(np.abs(np.asarray(a)-np.asarray(b))))
spec=importlib.util.spec_from_file_location('collector',PKG/'collect_penta.py');c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
known=c.known_files(PKG/'COLLECTED');payload=c.fetch(known)
assert payload['plan_sha256']==c.plan_identity() and not payload['remote_writes'] and not payload['XTC_read_or_transferred']
for rel,r in payload['files'].items():
 if r['present']:assert 'data_b64' not in r and known[rel]==r['sha256'],rel
save('SOURCE_SNAPSHOT.json',payload)
code=next(ast.literal_eval(n.value) for n in ast.parse((PKG/'capture_live.py').read_text()).body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name)and t.id=='CODE'for t in n.targets))
cp=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','Gromacs-bj1',c.PYTHON+' -B -'],input=code,text=True,capture_output=True,timeout=60)
assert cp.returncode==0,cp.stderr;live=json.loads(cp.stdout);save('LIVE_STATUS.json',live)
assert live['status']['state']=='COMPLETE' and live['status']['failure'] is None and not live['processes']
assert all(live['source_manifest_checks'].values()) and all(x['mother_ITP_unchanged']and x['TPR_unchanged'] for x in live['builds'])
GRIDS={'primary':(0.,.05,40,0.,.10,20,-180.,30.,12,0.,10.,18),'sensitivity':(.025,.10,20,.05,.20,10,-165.,60.,6,5.,20.,9)}
NAMES=('d','phi_a','phi_b','theta_bbb','d_phi_a','d_phi_b','phi_a_phi_b')
EXTRAS=('orientation_1_2','orientation_2_3','orientation_3_4','orientation_4_5','BBB_1_2_3','BBB_2_3_4','BBB_3_4_5','B_nm','S_nm','R_nm','B_dot_S_nm2','cos_B_S')
def linear(x,o,w,n):
 a=np.floor((x-o)/w).astype(int)+1;a[x<o]=0;a[x>o+w*n]=n+1;a[x==o+w*n]=n
 near=np.abs((x-o)/w-np.rint((x-o)/w))<1e-10
 for i in np.flatnonzero(near):
  v=Decimal(str(float(x[i])));origin=Decimal(str(o));width=Decimal(str(w));upper=origin+width*n
  a[i]=0 if v<origin else n+1 if v>upper else n if v==upper else int((v-origin)//width)+1
 return a
def periodic(x,o,w,n):
 a=np.floor(np.mod(x-o,w*n)/w).astype(int)
 near=np.abs((x-o)/w-np.rint((x-o)/w))<1e-10
 for i in np.flatnonzero(near):
  rel=(Decimal(str(float(x[i])))-Decimal(str(o)))%(Decimal(str(w))*n)
  if rel<0:rel+=Decimal(str(w))*n
  a[i]=int(rel//Decimal(str(w)))
 return a
def hist(v,g):
 do,dw,dn,jo,jw,jn,po,pw,pn,to,tw,tn=GRIDS[g]
 d=linear(v[:,0],do,dw,dn);dj=linear(v[:,0],jo,jw,jn);a=periodic(v[:,1],po,pw,pn);b=periodic(v[:,2],po,pw,pn);t=linear(v[:,3],to,tw,tn)
 return {k:np.bincount(x,minlength=n)/len(v)for k,x,n in zip(NAMES,(d,a,b,t,dj*pn+a,dj*pn+b,a*pn+b),(dn+2,pn,pn,tn+2,(jn+2)*pn,(jn+2)*pn,pn*pn))}
def tvd(a,b):return float(np.abs(np.asarray(a)-np.asarray(b)).sum()/2)
windows={'analysis_50_200':slice(2500,None),'half_50_125':slice(2500,6250),'half_125_200':slice(6250,None),'block_50_100':slice(2500,5000),'block_100_150':slice(5000,7500),'block_150_200':slice(7500,None)}
groups={};audit=[]
for rid in c.RUNS:
 root=DATA/'runs'/rid;read=load(root/'SCIENCE/READ_COMPLETE.json');report=load(root/'SCIENCE/READOUT.json');tech=load(root/'TECHNICAL_COMPLETE.json');build=load(root/'BUILD_RECEIPT.json')
 assert read['run_id']==rid==tech['run_id']==build['run_id'] and tech['ns']==200
 assert read['source_sha256']['TECHNICAL_COMPLETE.json']==sha(root/'TECHNICAL_COMPLETE.json') and read['source_sha256']['BUILD_RECEIPT.json']==sha(root/'BUILD_RECEIPT.json')
 assert tech['files']['BUILD_RECEIPT.json']['sha256']==sha(root/'BUILD_RECEIPT.json')
 for f,h in read['output_sha256'].items():assert sha(root/'SCIENCE'/f)==h
 assert read['reader_sha256']==sha(PKG/'read_penta.py') and read['frames']==10001 and read['analysis_frames']==7501
 assert read['physical_26_image_all_frames']['checked_frames']==10001 and read['physical_26_image_all_frames']['minimum_nm']>read['physical_26_image_all_frames']['strict_threshold_nm']
 with np.load(root/'SCIENCE/geometry.npz',allow_pickle=False)as arr:
  v=arr['geometry'].copy();e=arr['extra'].copy();bs=arr['BS_vectors'].copy();vol=arr['volume_nm3'].copy();times=arr['time_ns'].copy()
 assert v.shape==(10001,4) and e.shape==(10001,12)and bs.shape==(10001,9)and np.array_equal(times,np.arange(10001)*.02)
 assert np.isfinite(v).all()and np.isfinite(e).all()and np.isfinite(bs).all()and np.all(vol>0)
 same(bs[:,:3]+bs[:,3:6],bs[:,6:]);same(np.linalg.norm(bs[:,6:],axis=1),v[:,0]);same(e[:,7],np.linalg.norm(bs[:,:3],axis=1));same(e[:,8],np.linalg.norm(bs[:,3:6],axis=1));same(e[:,9],v[:,0]);same(e[:,10],np.sum(bs[:,:3]*bs[:,3:6],axis=1))
 computed={}
 for w,sl in windows.items():
  x=v[sl];ex=e[sl];target=report['windows'][w];assert target['n_frames']==len(x)
  means={'d':float(x[:,0].mean()),'phi_a':float(np.degrees(np.arctan2(np.sin(np.radians(x[:,1])).mean(),np.cos(np.radians(x[:,1])).mean()))),'phi_b':float(np.degrees(np.arctan2(np.sin(np.radians(x[:,2])).mean(),np.cos(np.radians(x[:,2])).mean()))),'theta_BBB':float(x[:,3].mean())}
  for k,val in means.items():same(val,target['means'][k])
  for j,k in enumerate(EXTRAS):
   val=float(np.degrees(np.arctan2(np.sin(np.radians(ex[:,j])).mean(),np.cos(np.radians(ex[:,j])).mean()))) if j<4 else float(ex[:,j].mean());same(val,target['extra_means'][k])
  computed[w]={g:hist(x,g)for g in GRIDS}
  for g in GRIDS:
   for k,h in computed[w][g].items():same(h,target['histograms'][g][k])
 for pair,entry in report['drift'].items():
  a,b=pair.split('__')
  for g in GRIDS:
   for k,val in entry[g].items():same(val,tvd(computed[a][g][k],computed[b][g][k]))
 group=read['sequence']+'__'+read['model'];groups.setdefault(group,[]).append((rid,report,computed,read,vol))
 audit.append({'run_id':rid,'status':'SAVED_ARRAY_ARITHMETIC_HISTOGRAM_BS_AND_PROVENANCE_PASS','minimum_image_nm':read['physical_26_image_all_frames']['minimum_nm'],
   'd_mean_nm':report['windows']['analysis_50_200']['means']['d'],'half_d_drift_nm':report['windows']['half_125_200']['means']['d']-report['windows']['half_50_125']['means']['d'],
   'salt_mean_mM':float(np.mean(8/vol[2500:]/0.602214076*1000))})
summaries={}
for key,rows in groups.items():
 rows.sort(key=lambda r:r[0]);u=load(DATA/'SCIENCE'/str(key+'.json'));assert len(rows)==6 and not u['sampling_PASS']
 assert {r['run_id']for r in u['source_runs']}=={r[0]for r in rows}
 for ref in u['source_runs']:
  root=DATA/'runs'/ref['run_id']/'SCIENCE';assert ref['READ_COMPLETE_sha256']==sha(root/'READ_COMPLETE.json')and ref['geometry_sha256']==sha(root/'geometry.npz')
 for i,r in enumerate(rows):
  for k,v in r[1]['windows']['analysis_50_200']['means'].items():same(v,u['run_means'][i][k])
 for g in GRIDS:
  for k,entry in u['grids'][g].items():
   hs=np.array([r[2]['analysis_50_200'][g][k]for r in rows]);same(hs,entry['run_histograms']);same(hs.mean(axis=0),entry['equal_run_histogram']);same(tvd(hs[:3].mean(axis=0),hs[3:].mean(axis=0)),entry['fixed_three_vs_three_TVD'])
   block=[np.mean([r[2][name][g][k]for r in rows],axis=0)for name in ('block_50_100','block_100_150','block_150_200')];same(block,entry['three_block_histograms'])
   for pair,val in entry['block_pair_TVD'].items():i,j=[int(x)-1 for x in pair.split('_')];same(tvd(block[i],block[j]),val)
 means=[r['d']for r in u['run_means']];summaries[key]={'d_mean':float(np.mean(means)),'d_six_start_range':[min(means),max(means)],
  'primary_fixed_three_vs_three_TVD':{k:v['fixed_three_vs_three_TVD']for k,v in u['grids']['primary'].items()},
  'primary_max_block_pair_TVD':{k:max(v['block_pair_TVD'].values())for k,v in u['grids']['primary'].items()}}
contrasts=load(DATA/'SCIENCE/CONTRASTS.json')
for name,x in contrasts['comparisons'].items():
 model=x['model'];adj=x['direction'].split('minus-')[1];a=load(DATA/'SCIENCE'/('SWKWS__'+model+'.json'));b=load(DATA/'SCIENCE'/(adj+'__'+model+'.json'))
 for k,row in x['mean_contrasts'].items():
  av=[r[k]for r in a['run_means']];bv=[r[k]for r in b['run_means']];same(row['difference_of_equal_run_means'],np.mean(av)-np.mean(bv));same(row['all_cross_run_difference_range'],[min(av)-max(bv),max(av)-min(bv)])
 for g in GRIDS:
  for k,val in x['distribution_TVD'][g].items():same(val,tvd(a['grids'][g][k]['equal_run_histogram'],b['grids'][g][k]['equal_run_histogram']))
for key,h in contrasts['source_units'].items():assert sha(DATA/'SCIENCE'/(key+'.json'))==h
save('INDEPENDENT_ARRAY_REVIEW.json',{'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS_SAVED_ARRAYS_AND_CURRENT_SOURCES_NOT_EQUILIBRIUM_CERTIFICATION',
 'runs':audit,'units':summaries,'contrasts':contrasts['comparisons'],'new_XTC_decode':False,'all_saved_geometry_frames':360036,'analysis_frames':270036,
 'source_payload_files_checked':sum(x['present']for x in payload['files'].values()),'remote_deployment_files_checked':len(live['source_manifest_checks']),
 'budget':live['budget'],'sampling_PASS':False,'AA_CG_compatibility':'NOT_ASSESSED'})
print(json.dumps({'runs':len(audit),'units':summaries,'contrasts':{k:v['mean_contrasts']['d']for k,v in contrasts['comparisons'].items()},'budget':live['budget']},ensure_ascii=False))
