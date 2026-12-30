"""Open paths for a common rigid WFD probe and for probes of the same sequence in 60 unrestrained runs.

python3 -B probe.py FOLDER [--sequence KWW]    FOLDER holds the unpacked cg_reduced__cg_collective_term_operation__*
archives; the counts are compared with frames.tsv."""
import argparse, csv, ctypes as ct, hashlib, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from scipy.spatial.transform import Rotation

D=Path(__file__).resolve().parent
P=D.parents[1]
KERNEL=D.parent/'trajectory_recount'


def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def inputs(folder,seqs):
    archived={r['run_id']:r for r in read(P.parent/'docs/RUNS.tsv') if r['path_in_archive'].startswith('cg_collective_term_operation/')}
    system={r['uid'].split('_')[0]:(r['roles'].split(','),int(r['n'])) for r in read(P/'paper2_mixed_beads_surface_and_probe_20261223/sasa/topology.tsv')}
    jobs={}
    for uid in sorted({r['uid'] for r in read(D/'frames.tsv')}):
        seq,rep,mode=uid.split('_')
        path=folder/archived[uid]['path_in_archive']/archived[uid]['main_trajectory_file']
        if seqs and seq not in seqs or not path.exists():continue
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==archived[uid]['main_trajectory_sha256'],uid
        jobs[seq,mode,int(rep[-1])]=(uid,path,*system[seq])
    return jobs


def read_frame(f,j,n,roles):
    f.seek(j*10+51)
    frame=f.read()
    assert frame.time==50500+10000*j and np.array_equal(frame.box,np.diag(np.diag(frame.box)))
    b=np.diag(frame.box).astype(float)
    x=frame.x.astype(float)
    assert x.shape==(n*len(roles),3) and np.isfinite(x).all() and b.min()>10 and len(roles)<=15
    q=x.reshape(n,len(roles),3)
    d=q-q[:,:1]
    d-=b*np.rint(d/b)
    bb=np.flatnonzero(np.array(roles)=='BB')
    assert np.linalg.norm(np.diff(d[:,bb],axis=1),axis=2).max()<.70
    assert np.linalg.norm(d[:,bb+1]-d[:,bb],axis=2).max()<.70
    for k in bb:
        if roles[k+1]=='W':
            assert np.linalg.norm(d[:,k+3]-d[:,k+np.array([1,2,4,5])].mean(1),axis=1).max()<.003
    return x,b


def own_lib(seq):
    L=[]
    for mode in ['A','OFF']:
        for start in (1,2,3):
            uid,path,roles,n=jobs[seq,mode,start]
            nb=len(roles)
            with XTCFile(str(path)) as f:x,b=read_frame(f,0,n,roles)
            q=x[:8*nb].reshape(8,nb,3)
            d=q-q[:,:1];L.extend(d-b*np.rint(d/b))
    L=np.array(L)
    rng=np.random.default_rng(261226)
    ix=np.flatnonzero(np.isin(roles,['W','F']))
    counts=np.zeros(nb,int);A=[]
    for j,(u,_) in enumerate(orig):
        anchor=rng.permutation(ix[np.arange(j*48,(j+1)*48)%len(ix)])
        counts+=np.bincount(anchor,minlength=nb)
        offsets=L[rng.permutation(48)[:,None],(anchor[:,None]+np.arange(nb))%nb]
        r=(offsets-offsets[:,:1])@Rotation.random(48,random_state=rng).as_matrix()
        assert r.shape==(48,nb,3) and np.linalg.norm(r,axis=2).max()+1.5<5
        A.append((u,r))
    assert (counts[ix]==1440//len(ix)).all()
    return A


def calculate(x,b,targets,u,r,nb):
    N=len(targets);npb=r.shape[1]
    arr=[np.require(z,dtype='d',requirements=['C','A']) for z in [x,b,u,r]]
    t=np.ascontiguousarray(targets,dtype=np.int32)
    out=np.empty((N,48,4),np.uint8)
    assert (0<=t).all() and (t<len(x)).all() and len(x)%nb==0 and r.shape==(48,npb,3) and np.allclose(r[:,0],0)
    kernel(len(x),N,48,nb,npb,*(z.ctypes.data for z in [*arr[:2],t,*arr[2:],out]))
    assert np.all(out[:,:,[0,2,0,1]]>=out[:,:,[1,3,2,3]]) and out.max()<=3
    return out


def brute(x,b,target,u,r,nb):
    # Compute all possible blockers, including periodic replicas via minimum image.
    result=[]
    for j in (1,18,34,47):
        hits=[]
        for probe in (r[j,:1],r[j]):
            v=x[None,:,:]-x[target]-probe[:,None,:]-.55*u[j]
            v-=b*np.rint(v/b)
            v-=np.clip(v@u[j],0,.5)[:,:,None]*u[j]
            d=np.linalg.norm(v,axis=2)
            for low in [d[:,target//nb*nb:(target//nb+1)*nb].min(),d.min()]:
                hits.append(sum(int(low>=t) for t in (.35,.40,.45)))
        result.append(hits)
    return result


def test_unit(seq):
    uid,path,roles,n=jobs[seq,'A',1]
    nb=len(roles)
    with XTCFile(str(path)) as f:x,b=read_frame(f,15,n,roles)
    t=(np.arange(n)[:,None]*nb+np.flatnonzero(np.isin(roles,['W','F']))).ravel()
    for lib in [orig]+([own[seq]] if seq in own else []):
        u,r=lib[15]
        for target in t[[0,len(t)//3,-1]]:
            pred=calculate(x,b,[target],u,r,nb)[0,[1,18,34,47]]
            assert np.array_equal(pred,brute(x,b,target,u,r,nb)),(seq,target)


def run(key):
    seq,mode,start=key
    uid,path,roles,n=jobs[key]
    nb=len(roles)
    targets=(np.arange(n)[:,None]*nb+np.flatnonzero(np.isin(roles,['W','F']))).ravel()
    counts=[]
    with XTCFile(str(path)) as f:
        assert len(f.offsets)==352
        for j in range(30):
            x,b=read_frame(f,j,n,roles)
            for typ,library in [('fixed_WFD',orig)]+[('own',own.get(seq))]*(seq in own):
                u,r=library[j]
                y=calculate(x,b,targets,u,r,nb)
                if typ=='fixed_WFD':ref=y[:,:,:2].copy()
                else:assert np.array_equal(ref,y[:,:,:2])
                for col,name in ((0,'bead'),(2,typ)):
                    if col==0 and typ=='own':continue
                    hits=np.array([np.bincount(y[:,:,i].ravel(),minlength=4) for i in (col,col+1)])[:,1:]
                    for c,(s,a) in zip([.45,.40,.35],hits[:,::-1].cumsum(1).T,strict=True):
                        counts.append(dict(uid=uid,seq=seq,mode=mode,start=start,j=j,ps=50500+j*10000,probe=name,cut_nm=c,n=n,nt=len(targets),trials=len(targets)*48,s=s,a=a))
    print('completed',uid,flush=True)
    return counts


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--sequence',action='append')
    a=ap.parse_args()
    jobs=inputs(a.folder,a.sequence)
    assert jobs,'no trajectory found'
    seqs=sorted({s for s,m,i in jobs})
    with np.load(KERNEL/'frozen_probes.npz') as z:orig=list(zip(z['WFD_u'],z['WFD_r']))
    own={s:own_lib(s) for s in seqs if all((s,m,i) in jobs for m in ('A','OFF') for i in (1,2,3))}
    reference={(r['uid'],int(r['j']),r['probe'],float(r['cut_nm'])):(int(r['trials']),int(r['s']),int(r['a'])) for r in read(D/'frames.tsv')}
    with tempfile.TemporaryDirectory() as td:
        lib=Path(td)/'multi.so'
        subprocess.run(['c++','-O3','-std=c++17','-ffp-contract=off','-fPIC','-dynamiclib' if sys.platform=='darwin' else '-shared',str(KERNEL/'sweep_multi.cpp'),'-o',str(lib)],check=True)
        kernel=ct.CDLL(str(lib)).run
        kernel.argtypes=[ct.c_int]*5+[ct.c_void_p]*6
        kernel.restype=None
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(test_unit,[s for s in seqs if (s,'A',1) in jobs]))
            result=sum(pool.map(run,sorted(jobs)),[])
    for r in result:
        assert reference[r['uid'],r['j'],r['probe'],r['cut_nm']]==(r['trials'],r['s'],r['a']),r
    print(len(jobs),'runs,',len(result),'rows equal to frames.tsv; own-sequence probes:',' '.join(own) or 'none')
