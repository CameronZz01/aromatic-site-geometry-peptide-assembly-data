"""Offline Fig.1 audit. Use /opt/anaconda3/bin/python3 -B read.py. No remote access."""
from pathlib import Path
import csv, hashlib, json, os, sys, platform
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csgraph
import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from concurrent.futures import ProcessPoolExecutor

if not __debug__:
    raise RuntimeError('Assertions required')
HERE=Path(__file__).resolve().parent
DATA=HERE.parent
ROOT=DATA.parent
REV=DATA/'paper2_manuscript_v0.24.2'/'revision'
BASE=DATA/'paper2_P0P1_WFD_20261219'
N=600
T=np.arange(500,350000,1000)
PINS={}
def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def pin(p,h=None):
    key=str(p.relative_to(ROOT))
    val=digest(p)
    if h is not None: assert val==h, key
    PINS[key]=val
    return p

def inputs():
    pin(HERE/'PLAN.md','e69ee943e92330df3e936c3af877a80ca72fcf79085f4d69f8245795dea8d805')
    pin(HERE/'read.py')
    prov=pin(REV/'edge_overlap/provenance.json','72c0c62291662fe884bcb501c10630723cc4c7675aa7b6fa11308cf8e1645b67')
    refs=json.loads(prov.read_text())['inputs_sha256']
    def get(suffix):
        p,=[pin(ROOT/path,h) for path,h in refs.items() if path.endswith(suffix)]
        return p
    a=json.loads(get('science/native/extraction.json').read_text())
    assert get('validation/native.json') and json.loads((BASE/'validation/native.json').read_text())['status']=='passed'
    jobs=[]
    for no in range(1,4):
        for arm in 'AH':
            name=f'r{no}_{arm}'
            z=get(f'science/native/{name}.npz')
            x=get(f'grid/{name}.xtc')
            row,=[r for r in a['rows'] if r['name']==name]
            assert row['sha256']==digest(z) and row['grid_sha']==digest(x)
            jobs.append(('native',no,arm,z,x,row['natoms']))
            cache=get(f'out_cache_all/WFD_{name}.npz')
            info=get(f'out_cache_all/WFD_{name}.json')
            jobs.append(('adapted',no,arm,cache,info,None))
    return jobs

def largest(e):
    u,v=divmod(e,N)
    assert np.all((u>=0)&(u<v)&(v<N)) and np.all(np.diff(e)>0)
    mat=csr_matrix((np.ones(len(u),np.uint8),(u,v)),shape=(N,N))
    comp=csgraph.connected_components(mat,directed=False)[1]
    return int(np.bincount(comp).max())

def native_edges(x,box):
    xyz=x[:12*N].astype(np.float64)%box
    i,j=cKDTree(xyz,boxsize=box).query_pairs(.650000001,output_type='ndarray').T
    dx=xyz[i]-xyz[j]
    dx-=box*np.rint(dx/box)
    d2=(dx*dx).sum(1)
    s=np.array([-1,0,0,0,0,0,-1,1,1,1,-1,-1])
    for r in (.55,.60,.65):
        take=(i//12!=j//12)&(d2<=r*r)
        a,b=i[take],j[take]
        assert (a<b).all()
        pair=a//12*N+b//12
        sort=pair.argsort()
        rows=pair[sort]
        ix=np.r_[0,1+np.flatnonzero(np.diff(rows))]
        def two(v):
            v=v[sort]
            return np.minimum.reduceat(v,ix)!=np.maximum.reduceat(v,ix)
        # A bipartite edge set with no two disjoint edges is a single star.
        edges=rows[ix[two(a)&two(b)]]
        sa,sb=s[a%12],s[b%12]
        ok=(sa>=0)&(sb>=0)
        yield r,edges,np.unique(((2*(a//12)+sa)*(2*N)+2*(b//12)+sb)[ok])

def measure(model,no,arm,t,r,e,s,refI,refU,refG):
    a,b=divmod(s,2*N)
    i,j=a//2,b//2
    assert ((i<j)&(j<N)&(i>=0)).all()
    w=np.unique(np.r_[(i*N+j)[a%2==0],(j*N+i)[b%2==0]])
    f=np.unique(np.r_[(i*N+j)[a%2==1],(j*N+i)[b%2==1]])
    both=np.intersect1d(w,f,assume_unique=True)
    union=np.union1d(w,f)
    def cnt(v):return np.bincount(v//N,minlength=N)
    u,h=cnt(union),cnt(both)
    assert np.array_equal(u,refU) and np.array_equal(h,refI)
    assert np.array_equal(cnt(w)+cnt(f),u+h)
    ar=union[union//N<union%N]
    assert len(ar)*2==len(union)
    Lall=largest(e)
    Lar=largest(ar)
    assert abs(Lall/N-refG)<1e-7
    links=np.r_[e,(e%N)*N+e//N]
    hlink=len(np.intersect1d(both,links,assume_unique=True))
    alink=len(np.intersect1d(ar,e,assume_unique=True))
    row=dict(model=model,start=no,arm=arm,r_nm=r,t_ps=int(t),nW=len(w),nF=len(f),
        I=len(both),U=len(union),L_ar=Lar,L_all=Lall,E_ar=len(ar),E_all=len(e),
        E_common=alink,dir_shared_on_link=hlink,O_pct=100*np.mean(h[u>0]/u[u>0]),
        n_zero=int(sum(u==0)))
    return row

def run(job):
    model,no,arm,z,extra,natoms=job
    rows=[]
    with np.load(z,allow_pickle=False) as data:
        if model=='native':
            assert np.array_equal(data['t_ps'],T)
            assert np.allclose(data['r_nm'],[.55,.6,.65],rtol=0,atol=1e-12)
            assert list(data['graph_keys'][[1,-1]])==['G','edges']
            G,I,U=(data[k] for k in ('graph','I','U'))
            with XTCFile(str(extra),'r') as tr:
                assert len(tr)==352
                for ii,t in enumerate(np.r_[0,T,350000]):
                    fr=tr.read()
                    assert fr.time==t and fr.step==t*50 and fr.x.shape==(natoms,3)
                    if ii in (0,351):continue
                    b=fr.box.diagonal().astype(float)
                    assert (b>10).all() and np.array_equal(fr.box,np.diag(b))
                    idx=ii-1
                    for j,(r,e,s) in enumerate(native_edges(fr.x,b)):
                        assert len(e)==G[idx,j,-1]
                        rows.append(measure(model,no,arm,t,r,e,s,I[idx,j],U[idx,j],G[idx,j,1]))
        else:
            info=json.loads(extra.read_text())
            assert info['site_order']==['TRP1','PHE2'] and info['run']==f'WFD_r{no}_{arm}'
            assert np.array_equal(data['time_ps'],T)
            edges=data['eg_u'].astype(int)*N+data['eg_v']
            s=data['sk_key'].astype(int)
            ep,sp=data['eg_ptr'],data['sk_ptr']
            W,F,I,G=[data[k].astype(float) for k in ('n_site0','n_site1','n_shared','lcc')]
            for ix,t in enumerate(T):
                e=edges[ep[ix]:ep[ix+1]]
                rs=s[sp[ix]:sp[ix+1]]
                row=measure(model,no,arm,t,.6,e,rs,I[ix],W[ix]+F[ix]-I[ix],G[ix])
                assert row['nW']==W[ix].sum() and row['nF']==F[ix].sum()
                assert row['E_common']==info['crosslayer_rows'][ix]['I']
                rows.append(row)
    print(model,no,arm,len(rows),flush=True)
    return rows

def main():
    jobs=inputs()
    print('verified pinned inputs',len(PINS),flush=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=[r for group in pool.map(run,jobs) for r in group]
    assert len(rows)==8400
    res=HERE/'readout'
    res.mkdir(exist_ok=True)
    with (res/'frames.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    meta=dict(inputs=PINS,frames_sha256=digest(res/'frames.tsv'),python=sys.version,
        platform=platform.platform(),MDAnalysis=MDAnalysis.__version__,numpy=np.__version__,
        scipy=scipy.__version__,records=len(rows))
    (res/'source.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n')
    print('PASS: all denominators, frame identities, G, intersections and unions')
if __name__=='__main__':main()
