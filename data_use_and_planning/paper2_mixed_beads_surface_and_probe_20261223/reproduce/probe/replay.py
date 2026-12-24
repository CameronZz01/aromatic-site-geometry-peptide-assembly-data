"""Figure 4b from peptide coordinates and instantaneous periodic boxes. No project imports."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import argparse, csv, ctypes as ct, hashlib, math, statistics, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT=Path(__file__).resolve().parent
def need(ok,what):
    if not ok:raise ValueError(what)
def table(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f,delimiter="\t"))
arms_order=sorted(r["run_id"][4:] for r in table("runs.tsv"))
def probe(x,L,t,u,r):
    need(x.shape[0]%12==0 and L.min()>10 and r.shape==(len(u),12,3),'dimensions')
    need(np.allclose(r[:,0],0) and np.allclose(np.linalg.norm(u,axis=1),1),'anchor')
    y=np.empty((len(t),len(u),4),np.uint8)
    arr=[np.require(z,dtype='d',requirements=['C','A']) for z in (x,L,u,r)]
    t=np.ascontiguousarray(t,dtype=np.int32)
    kernel(len(x),len(t),len(u),*(z.ctypes.data for z in [*arr[:2],t,*arr[2:],y]))
    need(np.all(y[...,[0,2,0,1]]>=y[...,[1,3,2,3]]) and y.max()<=3,'nesting')
    return y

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


def frame_set(arm):
    with np.load(ROOT/"snapshots"/(arm+".npz"),allow_pickle=False) as z:
        x,L,t=z["xyz"],z["box"],z["ps"]
        need(np.array_equal(t,np.arange(50500,340501,10000)),arm)
        need(x.shape==(30,7200,3) and x.dtype==np.float32 and np.all(np.isfinite(x)),arm)
        need(L.shape==(30,3,3) and np.all(np.isfinite(L)),arm)
        for h in L:need(np.array_equal(np.diag(np.diag(h)),h) and np.diag(h).min()>10,arm)
        return [(xx,np.diag(h)) for xx,h in zip(x,L)]

def measure(arm):
    rows=frame_set(arm)
    counts=[]
    for j,((x,L),(u,r)) in enumerate(zip(rows,pat,strict=True)):
        y=probe(x,L,T,u,r)
        s,b=(y[:,:,2:]>=2).sum(axis=(0,1))
        counts.append((int(s),int(b),int(s-b)))
    return counts

def verify():
    global kernel,pat
    first_frames={a:[tuple(v.astype(float) for v in frame_set(a)[0])] for a in arms_order}
    pat=patterns(first_frames)
    with tempfile.TemporaryDirectory(dir=ROOT) as td:
        lib=Path(td)/"kernel.so"
        mode="-dynamiclib" if sys.platform=="darwin" else "-shared"
        subprocess.run([os.getenv("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off","-fPIC",mode,
                        str(ROOT/"sweep.cpp"),"-o",str(lib)],cwd=td,check=True)
        kernel=ct.CDLL(str(lib)).run
        kernel.argtypes=[ct.c_int]*3+[ct.c_void_p]*6
        kernel.restype=None
        with ThreadPoolExecutor(max_workers=3) as pool:
            for arm,values in zip(arms_order,pool.map(measure,arms_order),strict=True):
                for j,v in enumerate(values):
                    need(v==reference[arm,j],(arm,j,v,reference[arm,j]))
                print("coordinate counts matched",arm,flush=True)
    print("PASS: 720 frames, 165888000 rigid-body paths; all integer S/A/E counts exact")

def near(a,b):
    need(math.isclose(a,float(b),rel_tol=0,abs_tol=1e-10),(a,b))

def summarize():
    need(len(set(arms_order))==len(arms_order)==24 and len(reference)==720,"coverage")
    values={}
    for arm in arms_order:
        for k,metric in enumerate("SAE"):
            values[arm,metric]=100*sum(reference[arm,j][k] for j in range(30))/(30*230400)
    keys={"RF":("F25","F5"),"RN":("N25","N5"),"D25":("F25","N25"),"D5":("F5","N5")}
    changes={}
    for row in table("deltas.tsv"):
        contrast=row["contrast"];i=int(row["packing"])
        first,second=keys[contrast]
        need([first,second]==[row["first"],row["second"]],"contrast assignment")
        for m in "SAE":
            def level(c):return values[f"s{i}_k{c[1:]}_{c[0]}",m]
            difference=level(second)-level(first)
            near(difference,row[m])
            changes[contrast,i,m]=difference
    need(len(changes)==72,"deltas")
    fig=table("figure4b.tsv")
    need({(r["contrast"],r["stat"]) for r in fig}=={(c,m) for c in keys for m in "SA"},"panel")
    print("contrast metric  mean_pp   min_pp   max_pp")
    for row in fig:
        c,m=row["contrast"],row["stat"]
        v=[changes[c,i,m] for i in range(1,7)]
        summary=(statistics.mean(v),min(v),max(v))
        for key,x in zip(("mean","lo","hi"),summary):near(x,row[key])
        print(c,m,*[round(x,7) for x in summary])
    print("PASS: 24 paired contrasts (S,A,E); 8 plotted means and packing ranges")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--counts-only",action="store_true")
    args=p.parse_args()
    reference={}
    for r in table("counts.tsv"):
        arm=r["arm"];j=int(r["j"])
        need(int(r["ps"])==50500+10000*j and int(r["n"])==230400 and
             r["probe"]=="WFD" and float(r["cut_nm"])==.40 and (arm,j) not in reference,"frame identity")
        s,a,e=(int(r[k]) for k in ("self_open","all_open","extra_blocked"))
        need(0<=a<=s<=230400 and s-a==e,"count balance")
        reference[arm,j]=(s,a,e)
    if not args.counts_only:
        import numpy as np
        from scipy.spatial.transform import Rotation
        A=np.array([1,2,3,4,5,7,8,9])
        T=(np.arange(600)[:,None]*12+A).ravel().astype(np.int32)
        verify()
    summarize()
