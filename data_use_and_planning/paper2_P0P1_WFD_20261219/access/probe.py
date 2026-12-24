"""Probe access: open straight approach paths of rigid probe molecules to the aromatic residues."""
import sys,ctypes as ct
from pathlib import Path
Q=Path(__file__).resolve().parent
sys.path.insert(0,str(Q.parents[1]/'paper2_P2_WFD_20261218/science'))
from setup_io import now,arms,need,path,sha,write,record
import numpy as np
from scipy.spatial.transform import Rotation
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from concurrent.futures import ThreadPoolExecutor
kernel=ct.CDLL(str(Q/'sweep.dylib')).run
kernel.argtypes=[ct.c_int]*3+[ct.c_void_p]*6
kernel.restype=None
A=np.array([1,2,3,4,5,7,8,9])
T=(np.arange(600)[:,None]*12+A).ravel().astype(np.int32)
arms_order=sorted(arms)
def probe(x,L,t,u,r):
    need(x.shape[0]%12==0 and L.min()>10 and r.shape==(len(u),12,3),'dimensions')
    need(np.allclose(r[:,0],0) and np.allclose(np.linalg.norm(u,axis=1),1),'anchor')
    y=np.empty((len(t),len(u),4),np.uint8)
    arr=[np.require(z,dtype='d',requirements=['C','A']) for z in (x,L,u,r)]
    t=np.ascontiguousarray(t,dtype=np.int32)
    kernel(len(x),len(t),len(u),*(z.ctypes.data for z in [*arr[:2],t,*arr[2:],y]))
    need(np.all(y[...,[0,2,0,1]]>=y[...,[1,3,2,3]]) and y.max()<=3,'nesting')
    return y

def readarm(a):
    xtc=path(a)/'md.xtc'
    need(sha(xtc)==arms[a]['traj_sha'],a)
    rows=[]
    with XTCFile(str(xtc),'r') as src:
        need(len(src)==17501,'nframes')
        for j in range(30):
            ps=50500+10000*j
            src.seek(ps//20)
            f=src.read()
            need(f.time==ps and f.step==ps*50 and f.x.shape==(7200,3),'frame')
            L=np.diag(f.box).astype(float)
            need(np.all(f.box==np.diag(L)) and L.min()>10 and np.isfinite(f.x).all(),'geometry')
            x=f.x.astype(float)
            d=x.reshape(-1,12,3)
            d=d-d[:,:1]
            d-=L*np.rint(d/L)
            need(np.max(np.abs(d))*2+3.<L.min()/2,'unique image')
            rows.append((x,L))
    return rows

def patterns(data):
    rng=np.random.default_rng(261219)
    lib=[]
    for a in arms_order:
        x,L=data[a][0]
        d=x[:24].reshape(2,12,3)
        d=d-d[:,:1]
        lib.extend(d-L*np.rint(d/L))
    lib=np.array(lib)
    j=np.arange(48)
    z=(2*j+1)/48-1
    theta=np.pi*(3-np.sqrt(5))*j
    p=np.sqrt(1-z*z)
    base=np.column_stack([p*np.cos(theta),p*np.sin(theta),z])
    ans=[]
    for frame in range(30):
        u=Rotation.random(random_state=rng).apply(base)
        anchors=rng.permutation(np.tile(A,6))
        i=rng.permutation(48)
        inds=(anchors[:,None]+np.arange(12))%12
        d=lib[i[:,None],inds]
        r=(d-d[:,:1])@Rotation.random(48,random_state=rng).as_matrix()
        need(np.linalg.norm(r,axis=2).max()+1.50<5,'PBC envelope')
        ans.append((u,r))
    return ans

def measure(a):
    rows=[]
    for j,((x,L),(u,r)) in enumerate(zip(data[a],pat)):
        y=probe(x,L,T,u,r)
        for q in [1,2,3]:
            for p,k in [('bead',0),('WFD',2)]:
                s,b=(y[:,:,k:k+2]>=q).sum(axis=(0,1))
                rows.append(dict(arm=a,j=j,ps=50500+10000*j,cut_nm=(30+q*5)/100,probe=p,
                                 n=len(T)*len(u),self_open=s,all_open=b,extra_blocked=s-b))
    print(now(),a,flush=True)
    return rows
if __name__=='__main__':
    start=now()
    need(sha(Q/'PLAN.md')=='b9986f6a96097fa58407e421bf899e933dc818f9e510a66fe70333d3cad41dd4','plan')
    with ThreadPoolExecutor(3) as pool:
        data=dict(zip(arms_order,pool.map(readarm,arms_order)))
        pat=patterns(data)
        print(now(),'24 XTC verified',flush=True)
        rows=sum(pool.map(measure,arms_order),[])
    need(len(rows)==24*30*6,'all rows')
    write(Q/'frames.tsv',rows)
    record(Q/'audit.json',dict(start=start,finished=now(),source={a:arms[a]['traj_sha'] for a in arms_order},hashes={s:sha(Q/s) for s in ['PLAN.md','sweep.cpp','sweep.dylib','probe.py','frames.tsv']},angular_trials=24*30*600*8*48,threads=3))
