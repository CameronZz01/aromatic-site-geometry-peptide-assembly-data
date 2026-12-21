"""Read-only independent audit: /opt/anaconda3/bin/python3 -B independent.py

Uses integer component snapshots, not the means computed by the simulator;
does not invoke the rewiring program or import either production script.
"""
import csv
from collections import Counter
from hashlib import file_digest
from math import fsum
import os
from pathlib import Path

for var in "OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[var] = "1"
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

if not __debug__:
    raise ValueError("require checks")
R = Path(__file__).resolve().parents[1]
frames = range(50, 350)
times = range(50, 350, 25)
blocks = range(50, 350, 50)
arm = "model seq start arm".split()
ints = "N m first second components isolates n2to7 n8to59 n60plus".split()
seeds = set()


def sha(path):
    with (R / path).open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def read(path, keys):
    data = {}
    with (R / path).open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        for row in rows:
            k = tuple(row.pop(i) for i in keys)
            assert k not in data
            data[k] = row
    return data


def avg(rows):
    return {k:fsum(r[k] for r in rows)/len(rows) for k in rows[0]}


def diff(h, a):
    return {k:h[k]-a[k] for k in h}


def verify(path, keys, expected):
    saved = read(path, keys)
    assert saved.keys() == expected.keys(), path
    errors = []
    for k,r in expected.items():
        assert r.keys() == saved[k].keys(), (path,k)
        for c,v in r.items():
            e = abs(v-float(saved[k][c]))
            assert e < 6e-9, (path,k,c,e)
            errors.append(e)
    print(path, "rows",len(saved),"cells",len(errors),"max_abs",format(max(errors),".6g"))


def originals():
    data = {}
    with (R / "input/graphs.txt").open("rb") as f:
        for line in f:
            *id_, ns, ms, rest = line.split(b' ',7)
            k = tuple(s.decode() for s in id_)
            n,m = int(ns),int(ms)
            assert k not in data and n == (600 if k[1]=="WFD" else 1200)
            u,v,a,b = np.fromstring(rest,dtype=np.int32,sep=' ').reshape(m,4).T
            assert np.all((u>=0)&(u<v)&(v<n)) and len(np.unique(u*n+v))==m
            if n == 600:
                assert np.all((a>=0)&(a<=2)&(b>=0)&(b<=2)&((a==0)==(b==0)))
            else:
                assert np.all((a==-1)&(b==-1))
            mat = coo_matrix((np.ones(m,np.int8),(u,v)),shape=(n,n))
            nc, lab = connected_components(mat,directed=False)
            sizes = np.sort(np.bincount(lab))[::-1]
            first,second = int(sizes[0]),int(sizes[1]) if nc>1 else 0
            hist = np.histogram(sizes,[1,2,8,60,n+1],weights=sizes)[0]
            data[k] = (n,m,first,second,nc,*map(int,hist))
    assert len(data) == 7200
    return data


def snapshot(k, r, scale, role, stats):
    assert tuple(int(r[x]) for x in ints)==raw[k]
    n,m,first,second,nc,iso,*_ = raw[k]
    mult = 100/n
    val = {name:mult*int(r[name]) for name in ints if name not in ["N","m","components"]}
    val.update(components=nc,degree=2*m/n)
    largest, seconds, accept, remains = [],[],[],[]
    model,seq,start,treat,t = k
    group = {("native","WFD"):1, ("adapted","WFD"):0, ("adapted","KFF"):2, ("adapted","FFK"):3}[model,seq]
    for s in (0,1):
        key = 2026122100000000 + 10**7*role + 10**6*scale + 10**5*group + 10000*int(start) + 5000*(treat=="H") + 2*int(t)+s
        assert key not in seeds
        seeds.add(key)
        chain = []
        for step in (10,13,16):
            col = f"{s}_{step*scale}"
            g,h,c = [int(r[x+col]) for x in ("g","second","components")]
            assert 2 <= g <= n-iso and 0<=h<=g and g+h<=n and iso+1<=c<=iso+(n-iso)//2
            assert h == (0 if c==1 else 1) if c==iso+1 else h>=2
            ret = float(r["retained"+col])
            assert 0<=ret<=1 and abs(ret*m-round(ret*m))<1e-6
            chain.append(g)
            seconds.append(h)
        largest.append(chain)
        assert abs(sum(chain)/(3*n)-float(r[f"avg{s}"]))<6e-12
        success = float(r[f"accepted{s}"])
        assert 0.05<success<=1
        accept.append(success)
        remains.append(ret)
    stats.extend(zip(accept,remains))
    ref = (sum(largest[0])+sum(largest[1]))*mult/6
    val.update(ref=ref,gap=(n-iso)*mult-ref,resid=first*mult-ref,
               stream=(sum(largest[0])-sum(largest[1]))*mult/3,
               drift=sum(g[0]-g[2] for g in largest)*mult/2,
               accept=sum(accept)/2,remain=sum(remains)/2,refsecond=sum(seconds)*mult/6)
    return val


def check(role):
    p = "role" if role else "degree"
    group = {(m,q) for m,q,_,_,_ in raw if not role or q=="WFD"}
    runs = {g+(s,b) for g in group for s in "123" for b in "AH"}
    assert len(runs)==(12 if role else 24)
    pilot = read(f"mode{role}_1_1.tsv",arm+["t"])
    assert pilot.keys()=={r+(t,) for r in runs for t in ("50","200","349")}
    sets = []
    for scale, ts in [(1,frames),(3,times)]:
        saved = read(f"mode{role}_{scale}_0.tsv",arm+["t"])
        assert saved.keys()=={r+(str(t),) for r in runs for t in ts}
        if scale==1:
            assert all(v==saved[k] for k,v in pilot.items())
        diag = []
        table = {k:snapshot(k,v,scale,role,diag) for k,v in saved.items()}
        sets.append(table)
        print(p, "scale",scale, "frames",len(table),"min accept",min(x for x,y in diag),
              "max last retained",max(y for x,y in diag))
    main,long = sets
    by_run, by_block = {},{}
    for run in runs:
        arm_vals = avg([main[run+(str(t),)] for t in frames])
        arm_vals["longgap"] = fsum(main[run+(str(t),)]["ref"]-long[run+(str(t),)]["ref"] for t in times)/len(times)
        assert abs(arm_vals["stream"])<=1 and abs(arm_vals["drift"])<=1 and abs(arm_vals["longgap"])<=2
        assert abs(arm_vals["degree"]-float(prior[run]["degree"]))<1e-10
        assert abs(arm_vals["first"]-100*float(prior[run]["G"]))<1e-10
        by_run[run] = arm_vals
        for lower in blocks:
            by_block[run+(str(lower),)] = avg([main[run+(str(t),)] for t in range(lower,lower+50)])
    print(p,"arm maxima", {col:max(abs(v[col]) for v in by_run.values()) for col in ("stream","drift","longgap","remain")})
    pairs = {g+(s,):diff(by_run[g+(s,"H")],by_run[g+(s,"A")]) for g in group for s in "123"}
    pb = {k+(str(t),):diff(by_block[k+("H",str(t))],by_block[k+("A",str(t))]) for k in pairs for t in blocks}
    means = {g:avg([pairs[g+(s,)] for s in "123"]) for g in group}
    for label,keys,expected in [
        ("arms",arm,by_run),("pairs",arm[:3],pairs),("means",arm[:2],means),
        ("blocks",arm+["block"],by_block),("pairblocks",arm[:3]+["block"],pb)]:
        verify(f"{p}_{label}.tsv",keys,expected)
    for g in sorted(group):
        delta = ["first","ref","resid"]
        print(p,*g,"mean",[round(means[g][c],6) for c in delta])
        for s in "123":
            row = pairs[g+(s,)]
            print("packing",s,"delta",[round(row[c],6) for c in delta],
                  "gap A/H",[round(by_run[g+(s,b)]["gap"],6) for b in "AH"])
        for c in delta:
            v = [x[c] for k,x in pb.items() if k[:2]==g]
            print(c,"18 block signs",Counter("+" if x>1e-10 else "-" if x < -1e-10 else "0" for x in v),
                  "min/max",round(min(v),6),round(max(v),6))
        for b in "AH":
            gaps = [by_run[g+(s,b)]["gap"] for s in "123"]
            print(b, "ceiling cases", sum(x<1 for x in gaps), "mean gap",round(sum(gaps)/3,6))
            for i in range(3):
                assert (gaps[i] < 1) == (g[0]=="adapted")


if __name__ == "__main__":
    assert sha("input/graphs.txt") == "892f2d24533692de84dade4639955b371246ed51fa2776042e8fe114030a051b"
    assert sha("input/checks.tsv") == "3d5ec8cddabc6e65912c4f8f2488adbf141bcb471a74f75da989ca3030925d2c"
    assert sha("PLAN.md") == "45810d642a725283ec03d5d779277db29e7174fff737022db0b2d383f94da4c3"
    assert sha("rewire.cpp") == "427bc0336fdd1c69b3671bb108235e1f20759d2a8f74fd3413d42dd063d6bb03"
    assert sha("analyze.py") == "8eeb288327fbe878ed555ace4ff1031b5de597d97a8bf52d52a17797fd2494fb"
    files = sorted(p for p in R.glob("*.tsv") if p.stem.startswith(("mode","role_","degree_")))
    print("TSV input sha256s")
    for path in files:
        print(path.name,sha(path))
    prior = read("input/checks.tsv",arm)
    raw = originals()
    for role in (0,1):
        check(role)
    assert len(seeds) == 2*(7200+3600+288+144)
    print("PASS",len(seeds),"distinct seed indices, including long chains but excluding repeated pilot")
