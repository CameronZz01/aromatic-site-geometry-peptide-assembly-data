"""Which peptides stop a path: neighbours in the aromatic contact list, other peptides, or both (Section S57)."""
from pathlib import Path
import ctypes as C, sys, os, tempfile, subprocess, argparse, importlib.util
from concurrent.futures import ThreadPoolExecutor
for name in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.spatial import cKDTree

D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
from tables import emit,require
R=D.parent/'section_S55'
spec=importlib.util.spec_from_file_location('original',R/'replay_joint.py')
orig=importlib.util.module_from_spec(spec)
spec.loader.exec_module(orig)
with np.load(R/'peptide_frames.npz',allow_pickle=False) as joint:
    cache={a:joint[a] for a in orig.p.arms_order}
def partners(x,L):
    z=x[orig.T]%L
    h,k=cKDTree(z,boxsize=L).query_pairs(.6000000001,output_type='ndarray').T
    v=z[h]-z[k]
    v-=L*np.rint(v/L)
    filt=(h//8!=k//8)&(np.sum(v*v,axis=1)<=.36)
    a,b=h[filt]//8,k[filt]//8
    matrix=np.zeros((600,600),dtype='u1')
    matrix[a,b]=matrix[b,a]=1
    return matrix
def brute(x,L,target,u,r):
    off=x[orig.T].reshape(600,8,1,3)-x[orig.T.reshape(600,8)[target//12]]
    off-=L*np.rint(off/L)
    near=(np.linalg.norm(off,axis=-1)<=.60).any(axis=(1,2))
    near[target//12]=False
    bits=np.where(near,1,2)
    bits[target//12]=4
    result=[]
    for j in range(48):
        v=x[None,:,:]-x[target]-.55*u[j]-r[j,:,None,:]
        v-=L*np.rint(v/L)
        v-=np.clip(np.sum(v*u[j],axis=-1),0,.5)[:,:,None]*u[j]
        bad=(np.sum(v*v,axis=-1)<.4**2).reshape(12,600,12).any(axis=(0,2))
        result.append(4 if bad[target//12] else np.bitwise_or.reduce(bits[bad],initial=0))
    return near,result
def work(arm):
    result=[]
    for j,((xyz,box),(u,r)) in enumerate(zip(orig.p.frame_set(arm),orig.pat,strict=True)):
        x,L,u,r=[np.ascontiguousarray(z,dtype='d') for z in (xyz,box,u,r)]
        mat=partners(x,L)
        ref=cache[arm][j]
        require(np.array_equal(mat.sum(1),ref[:,0]),(arm,j,'U'))
        y=np.empty((4800,48),dtype='u1')
        kernel(4800,*(v.ctypes.data for v in (x,L,orig.T,u,r,mat,y)))
        h=np.stack([(y.reshape(600,384)==k).sum(1) for k in range(5)],axis=1)
        require(np.all(h.sum(1)==384) and np.array_equal(h[:,0],ref[:,4])
                and np.array_equal(384-h[:,4],ref[:,3]),(arm,j,'per peptide'))
        f=orig.refs[arm,j]
        require(int(f['self_open'])==ref[:,3].sum() and int(f['all_open'])==ref[:,4].sum(),(arm,j))
        if j==int(arm[1])*4:
            it=(int(arm[1])*491+int(arm[-1]=='N')*5+int('k25' in arm)*2)%4800
            check,samples=brute(x,L,orig.T[it],u,r)
            require(np.array_equal(check,mat[it//8]) and np.array_equal(samples,y[it]),(arm,j,'brute'))
        result.append(h.astype(np.uint16))
    print('verified',arm,flush=True)
    return arm,np.stack(result)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    require(not args.out.exists(),'choose unused output directory')
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/'classify.so'
        subprocess.run(['c++','-std=c++17','-O3','-ffp-contract=off','-fPIC',
                        '-dynamiclib' if sys.platform=='darwin' else '-shared','-I',str(orig.R),
                        str(D/'obstacles.cpp'),'-o',str(lib)],check=True)
        kernel=C.CDLL(str(lib)).classify
        kernel.argtypes=[C.c_int]+[C.c_void_p]*7
        kernel.restype=None
        with ThreadPoolExecutor(3) as pool:
            data=dict(pool.map(work,orig.p.arms_order))
    emit(data,args.out)
    np.savez_compressed(args.out/'counts_by_peptide.npz',**data)
