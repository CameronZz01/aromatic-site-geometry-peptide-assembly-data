"""P1-N only. Run with python -B; --read needs a technical receipt."""
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import sys
from concurrent.futures import ProcessPoolExecutor

for key in 'OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS VECLIB_MAXIMUM_THREADS'.split():
    os.environ[key]='1'
sys.dont_write_bytecode=True
import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
import numpy as np
import scipy
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,csgraph

D=Path(__file__).resolve().parent
P=D.parents[1]
RAW=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-004'
V=P/'validation'
TECH=V/'native.json'
OLD=P.parent/'paper2_P1_science_readout_20261218'
P2=P.parent/'paper2_P2_WFD_20261218'
BASE=P.parent.parent/'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
G6=BASE/'G6_SINGLE_TERM6_20261024'
G4=BASE/'ORGANIZATION_INTEGRATION_20261111/arrays_G4'
PINS={
    P/'PLAN.md':'50535382a5a0a668e7f8e561b14bb71e371a40ec0c2ab29527e4c49b6922e66f',
    OLD/'READ_PLAN.md':'5ff5023caea240e281ee691ea2450f2ee83dd0e8a6473e5d5f91eb5886180bf1',
    OLD/'results/frames.tsv':'6d64e807dea08b41c8a2752f794eb0f44f26da13a5724d278936416b821ffafa',
    OLD/'results/run_windows.tsv':'9e25ae83e64130ccd08c2b4f7d25dd2eb2ef83a6b9f979d8b2b43e674e0099b1',
    P2/'science/measure.py':'db7d24cd04cc4a6f54089cb49ac42855987876a1a4e958180120ddeff7282904',
    P2/'science/setup_io.py':'4cd82d6f9fbd027759810074405f8e18384f7b312db86b353421654a1a5655dc',
    P2/'surface/surface.py':'351d11018d381ca0f70b94a9d8ac1cdd585505f3d60c97044822e4c6ef2b16c0',
    G6/'read_single.py':'ccbd76aad0f4df4c2e7a668bb7fbdb4cbae9c2e44d9de71deb8ac538e5ad4096',
    G4/'org_arrays_extract.py':'210afb70242c4e7485147d6c40107434d73bb035feca8abb5b0b19a84ae02bcd',
}

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def need(flag,reason):
    if not flag:
        raise ValueError(reason)

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def write_json(p,data):
    with p.open('x') as dest:
        json.dump(data,dest,ensure_ascii=False,allow_nan=False,indent=2)
        dest.write('\n')

def check_inputs():
    for p,h in PINS.items():
        need(sha(p)==h,p)
    need(__debug__,'do not use -O')

def legacy():
    check_inputs()
    sys.path[:0]=[str(d) for d in [G4,G6,P2/'surface',P2/'science']]
    import measure, surface, org_arrays_extract, read_single
    return read_single.load_math(),org_arrays_extract.dihedrals_deg,measure.frame,surface.sample

N=600
AR=[1,2,3,4,5,7,8,9]
SITE=np.array([-1,0,0,0,0,0,-1,1,1,1,-1,-1])
R=np.array([.55,.60,.65])
TIMES=np.arange(500,350000,1000)
ARMS=[f'r{r}_{a}' for r in range(1,4) for a in 'AH']
NW={1:53672,2:53747,3:53622}
CHECKS={0,50,149,249,349}

def folder(name):
    need(name in ARMS,name)
    return RAW/('weste' if name[1]=='2' else 'westc')/'native'/name

def engine(p):
    return re.search(r'^GROMACS version:\s+(\S+)',p.read_text(errors='replace'),re.M)[1]

def inspect(name,receipt):
    """Check the ordered full-system grid against final GRO and technical manifest."""
    d=folder(name)
    for f in ('md.tpr','md.gro','md.log'):
        need(sha(d/f)==receipt['files'][str((d/f).relative_to(RAW))],(name,f))
    nw=NW[int(name[1])]
    atoms='BB SC1 SC2 SC3 SC4 SC5 BB SC1 SC2 SC3 BB SC1'.split()*N+['W']*nw+['NA']*1323+['CL']*723
    gro=(d/'md.gro').read_text().splitlines()
    need(int(gro[1])==len(atoms) and [line[10:15].strip() for line in gro[2:-1]]==atoms,name+' final order')
    path=V/'grid'/(name+'.xtc')
    need(sha(path)==receipt['grid'][name],name+' grid sha')
    with path.open('rb') as f:
        for t in np.r_[0,TIMES,350000]:
            raw=f.read(92)
            magic,n,step,ps=struct.unpack_from('>iiif',raw)
            nn,prec=struct.unpack_from('>if',raw,52)
            size,=struct.unpack_from('>i',raw,88)
            need((magic,n,nn,step,ps,prec)==(1995,len(atoms),len(atoms),50*t,t,1000)
                 and 0<size<16*n,(name,t))
            f.seek((size+3)//4*4,1)
        need(f.tell()==path.stat().st_size,name+' EOF')
    return dict(name=name,engine=engine(d/'md.log'),grid_sha=receipt['grid'][name],grid_frames=352,
                read_frames=350,first_ps=500,last_ps=349500,natoms=len(atoms),water=nw,precision_per_nm=1000)

def contacts(x,b):
    """P2a measure.frame generalised to all radii using a single candidate search."""
    per=x.reshape(N,12,3)
    d=per-per[:,:1]
    d-=b*np.rint(d/b)
    need(4*np.abs(d).max()+2*R[-1]<b.min(),'multiple images')
    w=x%b
    a,z=cKDTree(w,boxsize=b).query_pairs(R[-1]+1e-10,output_type='ndarray').T
    cross=a//12!=z//12
    a,z=a[cross],z[cross]
    d=w[a]-w[z]
    d-=b*np.rint(d/b)
    d2=(d*d).sum(1)
    for r in R:
        hit=d2<=r*r
        u,v=a[hit],z[hit]
        need(len(u)>0 and np.all(u<v),'pair order')
        ij=u//12*N+v//12
        order=ij.argsort()
        keys=ij[order]
        ix=np.r_[0,np.flatnonzero(np.diff(keys))+1]
        # Two disjoint contacts exist iff each side has at least two incident beads.
        def multi(a):
            return np.maximum.reduceat(a[order],ix)!=np.minimum.reduceat(a[order],ix)
        edges=keys[ix[multi(u)&multi(v)]]
        # Same-partner sharing does not require a qualified all-bead edge.
        p,q=SITE[u%12],SITE[v%12]
        m=(p>=0)&(q>=0)
        codes=np.r_[ij[m]*2+p[m],(v[m]//12*N+u[m]//12)*2+q[m]]
        unique,n=np.unique(np.unique(codes)//2,return_counts=True)
        U=np.bincount(unique//N,minlength=N)
        I=np.bincount(unique[n==2]//N,minlength=N)
        need(np.any(U>0) and np.all(I<=U) and max(n)<=2,'I and U')
        i,j=divmod(edges,N)
        g=csr_matrix((np.ones(len(i),dtype=np.int32),(i,j)),shape=(N,N))
        g=g+g.T
        nc,l=csgraph.connected_components(g,directed=False)
        sizes=np.sort(np.bincount(l))[::-1]
        deg=g.sum(axis=1).A1
        wedges=deg@(deg-1)//2
        closed=(g@g).multiply(g).sum()//2
        need(wedges>0 and closed<=wedges,'transitivity')
        graph=[np.mean(I[U>0]/U[U>0]),sizes[0]/N,(sizes[1] if nc>1 else 0)/N,
               deg.mean(),closed/wedges,nc,(deg==0).sum(),wedges,closed,len(edges)]
        yield edges,I,U,graph

GRAPH=['O','G','second','degree','closure','components','isolates','wedges','closed','edges']

def water_counts(x,b,water):
    """P2a read_water.count; use one sparse search, preserve bead x W counts."""
    pairs=cKDTree(x%b,boxsize=b).sparse_distance_matrix(
        cKDTree(water%b,boxsize=b),R[-1],output_type='ndarray')
    c=np.array([np.bincount(pairs['i'][pairs['v']<=r],minlength=7200) for r in R])
    need(c.max()<255 and np.all(c[1:]>=c[:-1]),'water counts')
    return c.reshape(3,N,12).astype('u1')

def measure_frame(x,b,i,funcs):
    kernel,dihedrals,frame0,sample0=funcs
    y=x[:7200]
    per=y.reshape(N,12,3)
    arom=per[:,AR].reshape(-1,3)
    d=kernel.site_center_distances(arom,b,N,(5,3))
    phi=dihedrals(np,per,b,[(1,0,6,7),(7,6,10,11)])
    need(np.isfinite(phi).all() and np.isfinite(d).all(),'geometry')
    wc=water_counts(y,b,x[7200:-2046])
    out=list(contacts(y,b))
    for low,high in zip(out,out[1:]):
        need(np.isin(low[0],high[0]).all() and (low[1]<=high[1]).all() and (low[2]<=high[2]).all(),'nested sets')
    if i in CHECKS:
        e,I,U,g=out[1]
        pairs,_,_,I0,U0,*g0=frame0(y,b)
        need(np.array_equal(pairs[:,0]*N+pairs[:,1],e) and np.array_equal(g[:-1],g0),'P2a graph')
        need(np.array_equal(I,I0) and np.array_equal(U,U0),'P2a partners')
        _,_,sets=kernel.site_partner_sets(arom,b,N,(5,3))
        need(all(len(p&q)==I[j] and len(p|q)==U[j] for j,(p,q) in enumerate(sets)),'P1 sets')
        oldwc,ang=sample0(x,b,len(x)-9246,i)
        need(np.array_equal(wc,oldwc) and np.allclose(ang,phi[:,0],atol=1e-8,rtol=0),'P1b W and angle')
    return dict(d_nm=d.astype('f4'),phi=phi.astype('f4'),water_count=wc,
                I=np.array([a[1] for a in out],dtype='u2'),U=np.array([a[2] for a in out],dtype='u2'),
                graph=np.array([a[3] for a in out]))

def single(meta):
    name=meta['name']
    start=now()
    funcs=legacy()
    data=[]
    grid=V/'grid'/(name+'.xtc')
    with XTCFile(str(grid),'r') as src:
        need(len(src)==352,'grid frames')
        for j,ps in enumerate(np.r_[0,TIMES,350000]):
            f=src.read()
            box=f.box.astype(float)
            b=box.diagonal()
            need(ps==f.time and f.step==ps*50 and f.x.shape==(meta['natoms'],3)
                 and np.isfinite(f.x).all(),(name,ps))
            need(np.array_equal(np.diag(b),box) and np.isfinite(box).all() and min(b)>10,'box')
            if 1<=j<=350:
                data.append(measure_frame(f.x.astype(float),b,j-1,funcs))
    need(len(data)==350 and sha(grid)==meta['grid_sha'],'grid changed')
    arr={k:np.asarray([row[k] for row in data]) for k in data[0]}
    dest=D/(name+'.npz')
    with dest.open('xb') as f:
        np.savez_compressed(f,t_ps=TIMES,r_nm=R,graph_keys=GRAPH,**arr)
    result=dict(**meta,sha256=sha(dest),started=start,finished=now(),crosscheck_ps=TIMES[sorted(CHECKS)].tolist())
    print('measured',name,flush=True)
    return result

def extract():
    check_inputs()
    bind=sha(TECH)
    receipt=json.loads(TECH.read_text())
    need(receipt['status']=='passed' and set(receipt['grid'])==set(ARMS),'acceptance')
    meta=[inspect(name,receipt) for name in ARMS]
    print('six grids verified',flush=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(single,meta))
    need(sha(TECH)==bind,'acceptance changed')
    write_json(D/'extraction.json',dict(technical=bind,inputs={os.path.relpath(p,D):h for p,h in PINS.items()},
               script=sha(Path(__file__)),rows=rows,python=sys.version,MDAnalysis=MDAnalysis.__version__,
               scipy=scipy.__version__,numpy=np.__version__))

if __name__=='__main__':
    if sys.argv[1:]==['--read']:
        extract()
    else:
        raise SystemExit('requires --read and technical acceptance')
