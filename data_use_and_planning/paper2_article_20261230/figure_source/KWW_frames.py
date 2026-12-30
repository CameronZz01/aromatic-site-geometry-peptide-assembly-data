import pandas as pd, numpy as np, hashlib
from pathlib import Path
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
import sys
base=Path(sys.argv[1])
runs=pd.read_csv(base/"sources.tsv",sep="\t")
frames=pd.read_csv(base/"frames.tsv",sep="\t")
res=[]
check={'A1':(112707,56118,11175),'A2':(150885,22841,6274),'A3':(178344,0,1656),
       'H1':(54331,59207,66462),'H2':(70044,80860,29096),'H3':(43139,105614,31247)}
for i in (1,2,3):
 for mode in ("A","H"):
  name="KWW_slo"+str(i)+"_"+mode
  ref=runs[runs.source.str.endswith("/"+name+".npz")].iloc[0]
  src=Path(sys.argv[2])/ref.source
  assert hashlib.sha256(src.read_bytes()).hexdigest()==ref.sha256
  saved=frames[(frames.run==name)&(frames.grid=="std")].sort_values("t_ns")
  with np.load(src,allow_pickle=False) as d:
   times=d["time_ps"]/1000
   ix=np.flatnonzero((times>=50.5)&(times<=349.5))
   assert np.array_equal(times[ix],np.arange(50.5,350,1))
   u,v,ptr=d["eg_u"],d["eg_v"],d["eg_ptr"]
   sample=[]
   for j in ix:
    z=slice(ptr[j],ptr[j+1])
    graph=csr_matrix((np.ones(len(u[z])),(u[z],v[z])),shape=(600,600))
    n,l=connected_components(graph,directed=False)
    counts=np.sort(np.bincount(l))[::-1]
    sample.append((counts[0],counts[1] if n>=2 else 0,n,(counts==1).sum(),sum(counts[counts>=60]),sum(counts[1:][counts[1:]>=60])))
   a=np.array(sample)
   assert np.array_equal(a[:,:4],saved[saved.t_ns>=50.5][["largest","second","components","isolates"]].values)
   assert a[:,0].min()>=60
   assert (a[:,0]+a[:,5]==a[:,4]).all()
   assert (a[:,0].sum(),a[:,5].sum(),(600-a[:,4]).sum())==check[mode+str(i)]
   for j,line in enumerate(a):
    res.append(["adapted","KWW",i,mode,j+50,600,*line[:5]])
   print(name,ref.sha256,len(a))
assert len(res)==1800
pd.DataFrame(res,columns="model seq start arm t N first second components isolates n60plus".split()).to_csv("data/KWW_frames.tsv",index=False,sep="\t")
