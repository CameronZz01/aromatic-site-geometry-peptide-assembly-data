"""Primary replay. Same sets, periodic metric and order of averages as P1/extract.py."""
from setup_io import *
import numpy as np, scipy, MDAnalysis as mda
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,csgraph
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from concurrent.futures import ProcessPoolExecutor
N=600
site=np.array([-1,0,0,0,0,0,-1,1,1,1,-1,-1])
C=D/'core'
def frame(x,b):
 per=x.reshape(N,12,3)
 dz=per-per[:,:1];dz-=b*np.rint(dz/b)
 need(4*np.abs(dz).max()+1.2<b.min(),'multiple images')
 w=x%b
 u,v=cKDTree(w,boxsize=b).query_pairs(.6000000001,output_type='ndarray').T
 d=w[u]-w[v];d-=np.rint(d/b)*b
 z=(u//12!=v//12)&((d**2).sum(1)<=.36)
 u=u[z];v=v[z]
 need(np.all(u<v) and len(u)>0,'pair order')
 ij=u//12*N+v//12
 order=ij.argsort(); keys=ij[order]
 starts=np.r_[0,np.flatnonzero(np.diff(keys))+1]
 def multi(x):
  return np.maximum.reduceat(x[order],starts)!=np.minimum.reduceat(x[order],starts)
 good=multi(u)&multi(v)
 e=keys[starts[good]]
 counts=np.diff(np.r_[starts,len(u)])[good]
 a=site[u%12];q=site[v%12]
 rr=(a>=0)&(q>=0)
 arom=np.logical_or.reduceat(rr[order],starts)[good]
 # O on the independent aromatic partner graph, before imposing two disjoint all-bead hits.
 codes=np.r_[ij[rr]*2+a[rr],(v[rr]//12*N+u[rr]//12)*2+q[rr]]
 unique,n=np.unique(np.unique(codes)//2,return_counts=True)
 U=np.bincount(unique//N,minlength=N);I=np.bincount(unique[n==2]//N,minlength=N)
 need(np.all(I<=U) and np.any(U>0) and max(n)<=2,'I,U')
 i,j=divmod(e,N)
 g=csr_matrix((np.ones(len(e),dtype=np.int32),(i,j)),shape=(N,N));g=g+g.T
 nc,l=csgraph.connected_components(g,directed=False)
 low=np.full(nc,N);np.minimum.at(low,l,np.arange(N))
 sizes=np.sort(np.bincount(l))[::-1]
 deg=g.sum(axis=1).A1
 wedges=deg@(deg-1)//2;closed=(g@g).multiply(g).sum()//2
 return (np.column_stack([i,j,arom]),counts,low[l],I,U,np.mean(I[U>0]/U[U>0]),sizes[0]/N,
      (sizes[1] if nc>1 else 0)/N,deg.mean(),closed/wedges,nc,int((deg==0).sum()),wedges,closed)
def single(a):
 start=now()
 ind=[(50500+1000*h)//20 for h in range(300)]
 rows=[];edges=[];hits=[]
 file=path(a)/'md.xtc'
 need(arms[a]['traj_sha']==sha(file),'XTC')
 with XTCFile(str(file),'r') as src:
  need(len(src)==17501,a)
  for h,j in enumerate(ind):
   src.seek(j);f=src.read()
   need(f.time==j*20 and f.step==j*1000 and f.x.shape==(7200,3) and np.isfinite(f.x).all(),a)
   box=f.box.astype(float);b=np.diag(box)
   need(np.all(box==np.diag(b)) and b.min()>10,'box')
   e,c,*row=frame(f.x.astype(float),b)
   edges.append(np.column_stack([np.full(len(e),h),e]))
   hits.append(c)
   rows.append(row)
 labels=['comp','I','U','O','G','second','degree','closure','components','isolates','wedges','closed']
 data={k:np.asarray(v,dtype=np.int16 if k in ['comp','I','U'] else None) for k,v in zip(labels,zip(*rows))}
 out=C/(a+'.npz')
 with out.open('xb') as fp:
  np.savez_compressed(fp,**data,edge=np.concatenate(edges).astype(np.int16),hits=np.concatenate(hits).astype(np.int16),time_ps=np.array(ind)*20)
 return dict(arm=a,source=arms[a]['traj_sha'],digest=sha(out),started=start,finished=now())
if __name__=='__main__':
 need(set(js(D/'preflight.json')['checked'])==set(arms),'check')
 C.mkdir(exist_ok=True)
 with ProcessPoolExecutor(6) as pool:
  records=[]
  for rec in pool.map(single,sorted(arms)):
   records.append(rec);print(now(),rec['arm'],flush=True)
 record(C/'checks.json',dict(sources=records,measurer=sha(Path(__file__)),versions=[sys.version,np.__version__,scipy.__version__,mda.__version__]))
