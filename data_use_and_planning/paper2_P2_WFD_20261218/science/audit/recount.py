"""Recount the WFD trajectories with separate code; compile cell.cpp with C++17 and -ffp-contract=off."""
from pathlib import Path
from collections import defaultdict
from datetime import datetime,timezone
import os,ctypes as ct,struct,hashlib,json,csv,sys,math
for var in "VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS".split():os.environ[var]="1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
D=Path(__file__).resolve().parent
S=D.parent
P=S.parent
A=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-001'
L=ct.CDLL(str(D/'cell.dylib'))
ptr=lambda a:ct.c_void_p(a.ctypes.data)
masks=np.array([1,2,3,4,5,7,8,9])
def need(cond,msg):
    if not cond:raise ValueError(msg)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def graph(x,b):
    p=np.require(x,dtype='f4',requirements='C')
    box=np.require(b,dtype='f8',requirements='C')
    need(p.shape==(7200,3) and box.shape==(3,) and box.min()>5 and np.all(np.isfinite(p)),'shape')
    out=np.zeros((3,600),dtype='i4');edges=np.empty(180000,dtype='i4')
    m=L.graph(ptr(box),ptr(p),ptr(edges),ptr(out[0]),ptr(out[1]),ptr(out[2]))
    need(0<=m<=179700 and np.all(out[1]<=out[2]),'graph')
    return out,edges[:m].copy()
def water(x,b):
    p=np.require(x,dtype='f4',requirements='C')
    box=np.require(b,dtype='f8',requirements='C')
    need(p.shape[1]==3 and len(p)>9846 and box.shape==(3,) and box.min()>5 and np.all(np.isfinite(p)),'shape')
    out=np.zeros((600,12),dtype='i4')
    L.water(ptr(box),ptr(p),ct.c_int(len(p)-9846),ptr(out))
    return out
def synthetic():
    from scipy.spatial import cKDTree
    from scipy.sparse.csgraph import connected_components
    rng=np.random.default_rng(213)
    b=np.array([13.,15.,16.])
    x=((rng.random((7200,3))-.4)*b).astype('f4')
    packs,edge=graph(x,b)
    y=x.astype(float)%b
    pairs=cKDTree(y,boxsize=b).query_pairs(.6)
    incident=defaultdict(list);U=[set()for _ in range(600)];V=[set()for _ in range(600)]
    for p,q in pairs:
        i,a=divmod(p,12);j,z=divmod(q,12)
        if i==j:continue
        incident[(i,j)].append((p,q))
        if a in masks and z in masks:
            (U if a<6 else V)[i].add(j);(U if z<6 else V)[j].add(i)
    adj=np.zeros((600,600),bool);e=[]
    for (i,j),h in incident.items():
        if any(a!=c and b0!=d for a,b0 in h for c,d in h):
            e.append((600*i+j)*2+(j in U[i]|V[i]));adj[i,j]=True
    labels=connected_components(adj,directed=False)[1]
    roots=[np.flatnonzero(labels==k)[0]for k in labels]
    need(np.array_equal(edge,sorted(e)),'synthetic edges')
    need(np.array_equal(packs,[roots,[len(u&v)for u,v in zip(U,V)],[len(u|v)for u,v in zip(U,V)]]),'synthetic O/G')
    y=((rng.random((12000,3))-.4)*b).astype('f4')
    y[:7800].reshape(600,13,3)[:,:12]=x.reshape(600,12,3)
    w=cKDTree(y[7800:-2046]%b,boxsize=b).query_ball_point(x%b,.60,return_length=True)
    need(np.array_equal(water(y,b).ravel(),w),'synthetic water')
    print('synthetic OK',flush=True)
def timestamp():return datetime.now(timezone.utc).isoformat()
def raw(arm):
    started=timestamp()
    row=arms[arm]
    dest=D/(arm+'.npz')
    a=A/row['node']/'trr'/arm
    xp=a/'md.xtc';tp=a/'md.trr'
    need(sha(xp)==row['traj_sha'] and sha(tp)==row['trr_sha'],arm+' digests')
    frames=[];edges=[];waters=[];boxes=[]
    with XTCFile(str(xp),'r') as xt:
        for t in range(300):
            ps=50500+t*1000
            xt.seek(ps//20);u=xt.read()
            need(u.time==ps and u.step==ps*50 and np.array_equal(np.diag(np.diag(u.box)),u.box),arm+' XTC')
            box=np.diag(u.box);boxes.append(box)
            v,e=graph(u.x,box);frames.append(v);edges.append(e)
    n=json.loads((P/'validation/thermo'/(arm+'.json')).read_text())['n_atoms']
    size=120+n*12
    need(tp.stat().st_size==size*701 and n>50000,'raw size')
    water_at=timestamp()
    grid=sorted([*range(0,300,10),*range(9,290,10)])
    with tp.open('rb')as f:
        for t in grid:
            ps=50500+t*1000
            f.seek(size*(ps//500))
            data=f.read(size)
            nat,step,nre,time=struct.unpack_from('>iiif',data,64)
            need(nat==n and step==ps*50 and time==ps,arm+' TRR header')
            b=np.frombuffer(data,dtype='>f4',count=9,offset=84).reshape(3,3)
            need(np.array_equal(np.diag(boxes[t]),b),arm+' TRR box')
            w=water(np.frombuffer(data,dtype='>f4',offset=120).reshape(n,3),boxes[t])
            need(w.max()<255,'water overflow')
            waters.append(w.astype('u1'))
    with dest.open('xb')as f:
        np.savez_compressed(f,arm=arm,started=started,water_at=water_at,ended=timestamp(),rows=np.stack(frames).astype('u2'),
            edge=np.concatenate(edges),ix=np.cumsum([0]+[len(e)for e in edges]),counts=waters,grid=grid)
    print(arm,'raw checked',flush=True)
def read():
    rp=P/'validation/receipt.json'
    need(sha(rp)=='01e665130f3616d5bec39d0fa3266b8c2fd479d68e7b2f7808368a3a535cedff','technical receipt')
    r=json.loads(rp.read_text())
    for f in ['PROTOCOL.md','P2A_AUX_PREREAD.md','TRR_ADDENDUM.md','validation/arms.tsv']:
        need(r['sha256'][f]==sha(P/f),f)
    need(r['technical']==r['geometry']=='PASS','receipt')
    with (P/'validation/arms.tsv').open()as f:
        return {a['arm']:a for a in csv.DictReader(f,delimiter='\t')}
arms=read()
if __name__=='__main__':
    synthetic()
    if sys.argv[1]=='raw':
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=2)as ex:
            for _ in ex.map(raw,[a for a in arms if not (D/(a+'.npz')).exists()]):pass
