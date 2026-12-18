"""Single-process, single-thread, local P1 replay. Import the archived measurement functions."""
import os,sys,io,json,hashlib,csv,struct,zipfile,itertools,signal
from pathlib import Path
for v in 'OMP_NUM_THREADS VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS'.split():os.environ[v]='1'
D=Path(__file__).resolve().parent;P=D.parent/'paper2_P0_network_organization_and_P1_plan_20261217'
M=D.parent/'paper2_P1a_continuation_and_P1b_strength_20261217'
F=D.parent.parent/'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
G=F/'G6_SINGLE_TERM6_20261024'
sys.path[:0]=list(map(str,[P,G,F/'ORGANIZATION_INTEGRATION_20261111/arrays_G4']))
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,csgraph
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
import replay as r,read_single as rs,org_arrays_extract as geom
N=600
L=r.kernel(P/'graph.dylib');r.selftest(L)
k=rs.load_math()
Z=D/'cache'
def get(p):return json.loads(p.read_text())
def need(ok,key):
 if not ok:raise ValueError(key)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mapping(seq):
 if seq=='WFD':return 12,([1,2,3,4,5],[7,8,9]),(1,0,6,7),-167.7
 return 15,([4,5,6,7,8],[10,11,12,13,14]),(4,3,9,10),-163.5
def data_for(n):
 result={}
 for node in ('bjb1','bjb2'):
  root=M/'archive'/node
  for key,record in get(root/'archive.json')['files'].items():
   part,name=key.split('_',1)
   if n!=name:continue
   meta=get(M/'receipts'/node/'checked_v2'/(key+'.json'))
   path,=[root/key/f for f,h in record['sha256'].items() if f.endswith('.xtc') and h==meta['xtc']['sha256']]
   need(path.stat().st_size==meta['xtc']['bytes'],path)
   result[part]=(path,meta)
 return result
def read_xtc(n):
 # Scalar absolute grid. Off-grid checkpoints do not reset the sampling phase.
 offset=0 if '_k' in n else 350
 targets=set(range(offset*50000+25000,(offset+350)*50000,50000))
 seen=[]
 for p,info in sorted(data_for(n).values(),key=lambda x:x[1]['xtc']['first_step']):
  sel=[]
  with p.open('rb') as f:
   for i in range(info['xtc']['frames']):
    pos=f.tell();raw=f.read(92)
    magic,na,st,ps=struct.unpack_from('>iiif',raw,0)
    size=struct.unpack_from('>i',raw,88)[0]
    need(magic==1995 and na==info['xtc']['natoms'] and size>0 and ps==st*.02,(n,st))
    if st in targets:sel.append((pos,st))
    f.seek((size+3)//4*4,1)
   need(f.tell()==info['xtc']['bytes'],n)
  with XTCFile(str(p),'r') as tr:
   for pos,st in sel:
    tr._bytes_seek(pos);u=tr.read()
    need(st==u.step and st*.02==u.time and np.isfinite(u.x).all(),(n,st))
    b=u.box.astype(float);need(np.all(b==np.diag(np.diag(b))) and np.diag(b).min()>10,n)
    seen.append(st)
    yield u.time,u.x[:N*mapping(n[:3])[0]].astype(float),np.diag(b)
 need(seen==sorted(targets),n)
def edges(x,b,nb,site):
 per=x.reshape(N,nb,3)
 off=per-per[:,:1];off-=b*np.rint(off/b)
 need(4*np.abs(off).max()+1.2<b.min(),'multiple images')
 w=x%b
 u,v=cKDTree(w,boxsize=b).query_pairs(.6000000001,output_type='ndarray').T
 delta=w[u]-w[v];delta-=np.rint(delta/b)*b
 ok=(u//nb!=v//nb)&((delta**2).sum(1)<=.36)
 u=u[ok];v=v[ok]
 need(np.all(u<v),'pair order')
 code=u//nb*N+v//nb
 order=code.argsort();sortedkey=code[order]
 ix=np.r_[0,np.flatnonzero(np.diff(sortedkey))+1]
 # A two-edge matching exists iff both parts have >=2 distinct incident vertices.
 def multi(a):return np.maximum.reduceat(a[order],ix)!=np.minimum.reduceat(a[order],ix)
 e=sortedkey[ix[multi(u)&multi(v)]].astype(np.int32)
 su=site[u%nb];sv=site[v%nb]
 ok=(su>=0)&(sv>=0)
 ks=np.r_[code[ok]*2+su[ok],(v[ok]//nb*N+u[ok]//nb)*2+sv[ok]]
 keys,c=np.unique(np.unique(ks)//2,return_counts=True)
 den=np.bincount(keys//N,minlength=N);num=np.bincount(keys[c==2]//N,minlength=N)
 return e,np.mean(num[den>0]/den[den>0]),den,num
def analyse(n):
 nb,sites,quad,ref=mapping(n[:3]);site=np.full(nb,-1)
 for i,a in enumerate(sites):site[a]=i
 counts=tuple(map(len,sites));sel=np.where(site>=0)[0]
 rows=[];times=[];es=[];O=[];ds=[];phis=[];UU=[];II=[]
 for idx,(time,x,b) in enumerate(read_xtc(n)):
  e,o,den,num=edges(x,b,nb,site);times.append(time);es.append(e);O.append(o)
  unit=x.reshape(N,nb,3);coords=unit[:,sel].reshape(-1,3)
  ds.append(k.site_center_distances(coords,b,N,counts).astype(np.float32))
  phis.append(geom.dihedrals_deg(np,unit,b,[quad])[:,0].astype(np.float32))
  UU.append(den);II.append(num)
  a=csr_matrix((np.ones(len(e),dtype=np.int32),(e//N,e%N)),shape=(N,N));a=a+a.T
  nc,l=csgraph.connected_components(a,directed=False)
  sizes=np.sort(np.bincount(l))[::-1];degree=a.sum(axis=1).A1
  rows.append((sizes[0],sizes[1] if nc>=2 else 0,nc,(degree==0).sum(),degree@(degree-1)//2,(a@a).multiply(a).sum()//2))
  if idx in (0,50,149,249,349):
   _,_,part=k.site_partner_sets(coords,b,N,counts)
   need(all(len(a|b)==den[m] and len(a&b)==num[m] for m,(a,b) in enumerate(part)),'site masks')
 need(len(rows)==350,n)
 orig=r.ingest
 try:
  r.ingest=lambda item:(600,np.array(times),es,None,np.array(rows)[:,0]/N,O)
  f,s,_=r.runone(L,(n,'std'))
 finally:r.ingest=orig
 need(np.array_equal(f[['largest','second','components','isolates','wedges','closed']].values,rows),n)
 f['i']=f.t_ns.astype(int);s['i']+=int(f.i.min())
 if n.startswith('WFD') and '_k' not in n:
  with zipfile.ZipFile(M/'receipts/P1a_WFD_review.zip') as z:
   prev=pd.read_csv(z.open(n+'.f.tsv'),sep='\t')
   need(np.allclose(f[r.scalars],prev[r.scalars],rtol=0,atol=1e-10,equal_nan=True),n+' WFD replay')
 out=Z/(n+'.npz')
 np.savez_compressed(out,time_ps=times,d_nm=ds,phi=phis,arom_U=np.array(UU,dtype=np.uint16),arom_I=np.array(II,dtype=np.uint16),e=np.concatenate(es),ptr=np.r_[0,np.cumsum([len(e) for e in es])])
 f.to_csv(Z/(n+'.f.tsv'),sep='\t',index=False)
 s.to_csv(Z/(n+'.s.tsv'),sep='\t',index=False)
 print('verified',n,len(f),int(min(times)),int(max(times)),flush=True)
def original():
 g=pd.read_csv(P/'results/frames.tsv',sep='\t')
 g=g.loc[(g.grid=='std')&g.arm.isin(['A','H'])&g.seq.isin(['KWW','WFD'])].copy()
 need(len(g)==4200,'base count')
 _,m=r.matching(g)
 need(list(m[(m.gate=='primary')&(m.seq=='WFD')].matched)==[217,223,194],'P0 matching')
 need(list(m[(m.gate=='primary')&(m.seq=='KWW')].matched)==[0,0,0],'P0 KWW')
 for seq,old in [('KWW',[.8184,.3102]),('WFD',[.8043,.4107])]:
  need(np.allclose(g[(g.seq==seq)&(g.i>=50)].groupby('arm').lcc.mean().values,old,atol=.0001),'original')
 print('old unadjusted and matching OK',flush=True)
 return g
if __name__=='__main__':
 signal.alarm(1800)
 need(sha(D/'READ_PLAN.md')=='5ff5023caea240e281ee691ea2450f2ee83dd0e8a6473e5d5f91eb5886180bf1','read plan')
 need(get(M/'TECHNICAL_COMPLETE.json')['n']==18 and get(M/'acceptance.json')['local_archive']=='PASS','technical')
 original()
 Z.mkdir(exist_ok=True)
 runs=sorted(pd.read_csv(M/'acceptance.tsv',sep='\t').run)
 need(len(set(runs))==18,'runs')
 for n in runs:
  if not (Z/(n+'.s.tsv')).exists():analyse(n)

