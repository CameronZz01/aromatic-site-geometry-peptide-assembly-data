"""Partner count, cluster size, degree and clear paths of every peptide-frame from the sampled coordinates."""
from pathlib import Path
import importlib.util, sys, os, csv, ctypes as ct, tempfile, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

D=Path(__file__).resolve().parent
R=D.parents[1]/'paper2_mixed_beads_surface_and_probe_20261223/reproduce/probe'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def check(ok,name):
    if not ok:raise ValueError(name)
spec=importlib.util.spec_from_file_location('frozen',R/'replay.py')
p=importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)
p.np=np
p.Rotation=Rotation
p.A=np.array([1,2,3,4,5,7,8,9])
T=(np.arange(600)[:,None]*12+p.A).ravel().astype(np.int32)
pat=p.patterns({a:[tuple(v.astype(float) for v in p.frame_set(a)[0])] for a in p.arms_order})
refs={(r['arm'],int(r['j'])):r for r in read(R/'counts.tsv')}
check(len(refs)==720 and len(p.arms_order)==24,'coverage')

def graphs(x,b):
    coord=x.astype(float)%b.astype(float)
    u,v=cKDTree(coord,boxsize=b).query_pairs(.6000000001,output_type='ndarray').T
    diff=coord[u]-coord[v]
    diff-=b*np.rint(diff/b)
    take=(u//12!=v//12)&(np.sum(diff**2,1)<=.36)
    u,v=u[take],v[take]
    both=np.isin(u%12,p.A)&np.isin(v%12,p.A)
    aromatic=np.unique(600*(u[both]//12)+v[both]//12)
    U=np.bincount(np.r_[aromatic//600,aromatic%600],minlength=600)
    group,iv=np.unique(600*(u//12)+v//12,return_inverse=True)
    iv=iv.ravel()
    valid=np.ones(len(group),bool)
    for endpoints in (u,v):
        n=np.unique(12*iv+endpoints%12)
        valid &= np.bincount(n//12,minlength=len(group))>=2
    a,z=np.divmod(group[valid],600)
    graph=csr_matrix((np.ones(len(a)),(a,z)),shape=(600,600))
    _,c=connected_components(graph,directed=False)
    degree=np.bincount(np.r_[a,z],minlength=600)
    return U, np.bincount(c)[c],degree

def one(arm):
    rec=[]
    for j,((x,b),(u,r)) in enumerate(zip(p.frame_set(arm),pat,strict=True)):
        y=p.probe(x,b,T,u,r)
        s,a=(y[:,:,2:]>=2).reshape(600,8,48,2).sum((1,2)).T
        ref=refs[arm,j]
        check([s.sum(),a.sum(),s.sum()-a.sum(),50500+j*10000,230400]==
              [int(ref[key]) for key in ['self_open','all_open','extra_blocked','ps','n']],(arm,j))
        check(np.all((a>=0)&(a<=s)&(s<=384)),(arm,j))
        rec.append(np.column_stack([*graphs(x,b),s,a]))
    print('replayed',arm,flush=True)
    return np.stack(rec).astype('int16')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as td:
        lib=Path(td)/'p.so'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off','-fPIC',
            '-dynamiclib' if sys.platform=='darwin' else '-shared',str(R/'sweep.cpp'),'-o',str(lib)],check=True)
        p.kernel=ct.CDLL(str(lib)).run
        p.kernel.argtypes=[ct.c_int]*3+[ct.c_void_p]*6
        p.kernel.restype=None
        with ThreadPoolExecutor(max_workers=3) as pool:
            data=dict(zip(p.arms_order,pool.map(one,p.arms_order),strict=True))
    np.savez_compressed(D/'peptide_frames.npz',**data)
    print('PASS: 720 S,A,E totals; axes snapshot, peptide, (U,size,degree,self,all)')
