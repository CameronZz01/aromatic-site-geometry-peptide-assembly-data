"""P2a secondary: count solvent W hits from 13-bead TRR; run with python -B."""
from pathlib import Path
import datetime as dt, csv, os, sys, struct, hashlib, json
from concurrent.futures import ProcessPoolExecutor
for var in "OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[var]="1"
D=Path(__file__).resolve().parent
P=D.parents[1]
V=P/'validation'
sys.path[:0]=[str(V),str(P/'surface')]
import numpy as np,scipy
from scipy.spatial import cKDTree
from restraint_check import need,topology,RAW,ARMS
from surface import sample
import MDAnalysis
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def j(p):return json.loads(p.read_text())
def now():return dt.datetime.now(dt.timezone.utc).isoformat()
pins={'validation/receipt.json':'01e665130f3616d5bec39d0fa3266b8c2fd479d68e7b2f7808368a3a535cedff',
      'surface/PLAN.md':'bf444d6c86074d93b0e84db9f68f9e5a2d19b6b7da0385731727aa9d8fe352d3',
      'surface/surface.py':'351d11018d381ca0f70b94a9d8ac1cdd585505f3d60c97044822e4c6ef2b16c0',
      'validation/restraint_check.py':'5087d1dab8b226706e1b5ca357e76295b8fcac439080bf8d9010faeb73ab1ec3',
      'P2A_AUX_PREREAD.md':'df5a7ca41ba3bb7255b0d82dc92131ed46fd0503ba49bbe6e56908cf506ceb79'}
for path,key in pins.items():need(sha(P/path)==key,path)
receipt=j(V/'receipt.json')
need(receipt["technical"]==receipt["geometry"]=="PASS" and not receipt['geometry_failed'],'not accepted')
need(__debug__,'do not run with -O')
I=np.array(sorted(set(range(0,300,10))|set(range(9,299,10))))
T=50500+I*1000
need(len(T)==59 and T[-1]==340500,'grid')
R=np.array([.55,.60,.65])
AR=[1,2,3,4,5,7,8,9]
def count(x,b,water,i):
    # Periodic sparse matrix of distinct peptide-bead/W pairs.
    w=cKDTree(water%b,boxsize=b)
    y=cKDTree(x%b,boxsize=b)
    pairs=y.sparse_distance_matrix(w,.65,output_type="ndarray")
    c=np.array([np.bincount(pairs["i"][pairs['v']<=r],minlength=7200) for r in R])
    need(c.max()<255 and np.all(c[1:]>=c[:-1]),'count range')
    for idx in (0,1,3,7,11,7199,(i*779+123)%7200):
        d=water-x[idx]
        d-=b*np.rint(d/b)
        need(np.array_equal(c[:,idx],(np.sum(d*d,1)[None,:]<=R[:,None]**2).sum(1)),f'brute check {idx}')
    return c.reshape(3,600,12).astype('u1')
def frames(p,n):
    digest=hashlib.sha256()
    starts=set(T)
    with p.open('rb') as f:
        for ps in range(0,350001,500):
            z=f.read(120+12*n)
            need(len(z)==120+12*n,'TRR length')
            digest.update(z)
            h=struct.unpack_from('>3i12s13i2f',z)
            need(h[:15]==(1993,13,12,b'GMX_trn_file',0,0,36,0,0,0,0,12*n,0,0,n) and h[15]==ps*50 and h[17]==ps,'TRR identity')
            if ps in starts:
                m=np.frombuffer(z,dtype='>f4',count=9,offset=84).astype(float).reshape(3,3)
                b=m.diagonal()
                need(np.array_equal(m,np.diag(b)) and b.min()>10 and np.isfinite(b).all(),'box')
                arr=np.frombuffer(z,dtype='>f4',count=3*n,offset=120).astype(float).reshape(n,3)
                need(np.isfinite(arr).all(),'TRR coordinates')
                x=arr[:7800].reshape(600,13,3)[:,:12].reshape(7200,3)
                water=arr[7800:-2046]
                yield ps,x,b,water
        need(not f.read(1),'trailing TRR')
    yield digest.hexdigest()
def read(arm):
    d=RAW/('westc' if int(arm[1])%2 else 'weste')/'trr'/arm
    m=V/'restraint'/(arm+'.json')
    need(receipt['sha256'][str(m.relative_to(P))]==sha(m),'binding')
    meta=j(m)
    need(meta['arm']==arm and sha(d/'md.tpr')==meta['sha256']['md.tpr'],'TPR')
    n,_,_=topology(d/'md.tpr',arm)
    nw=n-9846
    need(nw>50000,'water count')
    t0=now()
    f=frames(d/'md.trr',n)
    c=[]
    for i,ps in enumerate(T):
        stamp,x,b,water=next(f)
        need(stamp==ps and len(water)==nw,'selected frame')
        row=count(x,b,water,i)
        if i in (0,29,58):
            old,_=sample(np.vstack((x,water)),b,nw,i)
            need(np.array_equal(old,row),'replay P1b counts')
        c.append(row)
    need(next(f)==meta['sha256']['md.trr'],'TRR identity')
    c=np.array(c)
    need(c.shape==(59,3,600,12),'frame array')
    a=c[:,1][:,:,AR]
    w=(a>0).mean(2)
    neighbors=a.mean(2)
    out=D/(arm+'.npz')
    with out.open('xb') as dest:
        np.savez_compressed(dest,i=I,w=w,n=neighbors,t_ps=T,r_nm=R,water_count=c)
    result=dict(arm=arm,first_read=t0,end=now(),nw=nw,sha256=sha(out),trr=meta['sha256']['md.trr'],tpr=meta['sha256']['md.tpr'],
                direct_checks=59*7,replay_of_old_count_frames=3,script=sha(Path(__file__)))
    with (D/(arm+'.json')).open('x') as f:json.dump(result,f,indent=2)
    print('verified',arm,flush=True)
    return result
def run():
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(read,ARMS))
    with (D/'extraction.json').open('x') as f:
        json.dump(dict(inputs=pins,arms=rows,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,MDAnalysis=MDAnalysis.__version__),f,indent=2)
def test():
    rng=np.random.default_rng(178)
    b=np.array([20.,21.,22.])
    x=rng.random((7200,3))*b
    w=rng.random((55555,3))*b
    x[0]=[0.,0.,0.]
    w[:5]=[[.55,0.,0.],[.60,0.,0.],[.65,0.,0.],[19.5,0.,0.],[.8,0.,0.]]
    m=count(x,b,w,1)
    old,_=sample(np.vstack((x,w)),b,len(w),1)
    need(np.array_equal(m,old),'synthetic PBC')
    print('synthetic pass')
if __name__=='__main__':
    {'--read':run,'--test':test}[sys.argv[1]]()
