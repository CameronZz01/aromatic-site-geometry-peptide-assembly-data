"""Analysis cache from local P1 continuations; old contact identities from signed P0 inputs."""
import os,sys,csv,hashlib,io,json
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent
P=D.parent/'paper2_P1_science_readout_20261218'
B=D.parent/'paper2_P0_network_organization_and_P1_plan_20261217'
sys.path.insert(0,str(P))
import extract as orig
N=600
runs=[seq+str(i)+'_'+a for i in [1,2,3] for seq in ['WFD_r','KWW_slo'] for a in ['H','A']]
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def check(ok,msg):
    if not ok:raise RuntimeError(msg)
check(digest(D/'PLAN.md')=='105984cb8440dafe8645cc954a1812b35d6f585e235b82fd532a50cb757c7e74','protocol')
def one_frame(x,b,nb,site):
    w=x%b
    i,j=cKDTree(w,boxsize=b).query_pairs(1.000000001,output_type='ndarray').T
    keep=i//nb!=j//nb
    i,j=i[keep],j[keep]
    dr=w[i]-w[j];dr-=b*np.rint(dr/b)
    r2=(dr**2).sum(axis=1)
    ix=r2<=1.
    i=i[ix];j=j[ix];r2=r2[ix]
    check((i<j).all(),'bead order')
    key=i//nb*N+j//nb
    order=np.argsort(key);key=key[order];i=i[order];j=j[order];r2=r2[order]
    start=np.r_[0,1+np.flatnonzero(np.diff(key))]
    codes=key[start].astype('i4')
    def two(index,hit):
        return np.maximum.reduceat(np.where(hit,index,-1),start)>np.minimum.reduceat(np.where(hit,index,99999),start)
    flag=np.zeros_like(codes,'u1')
    for bit,cut in [(1,.55),(2,.60),(4,.65)]:
        m=r2<=cut**2
        flag[two(i,m)&two(j,m)]|=bit
    a,z=site[i%nb],site[j%nb]
    arom=(r2<=.36)&(a!=0)&(z!=0)
    u,v=[np.bitwise_or.reduceat(np.where(arom,arr,0),start).astype('u1') for arr in (a,z)]
    return codes,flag,u,v,(np.minimum.reduceat(r2,start)<=.8**2).astype('u1')
def verify(arr,edge,U,I):
    c,g,u,v,n=arr
    check(np.array_equal(c[(g&2)!=0],edge),'edge')
    check((np.diff(c)>0).all() and np.all((u==0)==(v==0)) and np.all(c//N<c%N),'order')
    for target,mask in [(U,lambda x:x>0),(I,lambda x:x==3)]:
        val=np.bincount(np.r_[c[mask(u)]//N,c[mask(v)]%N],minlength=N)
        check(np.array_equal(val,target),'U or I')
def save(out,t,rows,provenance):
    ptr=np.r_[0,np.cumsum([len(x[0]) for x in rows])]
    data={key:np.concatenate(xs) for key,xs in zip(['code','g','u','v','near08'],zip(*rows))}
    buf=io.BytesIO()
    np.savez_compressed(buf,t=np.array(t),ptr=ptr,source=json.dumps(provenance,sort_keys=True),**data)
    out.parent.mkdir(exist_ok=True)
    with out.open('xb') as f:f.write(buf.getbuffer())
    print('verified',out.name,len(rows),out.stat().st_size,flush=True)
def late(run):
    out=D/'cache'/(run+'.npz')
    if out.exists():return
    src=P/'cache'/out.name
    nb,sites,_,_=orig.mapping(run[:3]);site=np.zeros(nb,dtype='u1')
    for k,ids in enumerate(sites):site[ids]=1<<k
    with np.load(src) as f:
        edges,ptr,U,I,t=[f[k] for k in ['e','ptr','arom_U','arom_I','time_ps']]
    rows=[]
    for h,(ps,x,b) in enumerate(orig.read_xtc(run)):
        check(ps==t[h]==350500+1000*h,'time')
        arr=one_frame(x,b,nb,site)
        verify(arr,edges[ptr[h]:ptr[h+1]],U[h],I[h]);rows.append(arr)
    check(len(rows)==350,'frames')
    save(out,t/1000,rows,dict(p1cache=digest(src),xtc_receipts=[meta['xtc']['sha256'] for path,meta in orig.data_for(run).values()]))
if __name__=='__main__' and sys.argv[1]=='late':
    for run in runs[int(sys.argv[2])::2]:late(run)
