"""Rebuild the direct occupancy from integer counts and exact rational weights."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import csv
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BRANCH = HERE.parent / "branch"
technical = ROOT / "validation/short.json"
readout = BRANCH / "readout.json"
source = ROOT / "short/manifest.json"
S = [f"s{i}" for i in range(1, 7)]
K = (5, 25)
B = ("N", "F")
V = (1, 2)
WIN = {"all": range(20,25001,20), "first":range(20,1001,20), "later":range(1020,25001,20)}
STRATA = {"all":(K,B), "N":(K,("N",)), "F":(K,("F",))}
for k in K:
    STRATA[f"k{k}"] = ((k,),B)
    for b in B:
        STRATA[f"k{k}_{b}"] = ((k,),(b,))
digests = {}
errors = {}


def require(ok, name):
    if not ok:
        raise ValueError(name)


def sha(p):
    val = hashlib.sha256(p.read_bytes()).hexdigest()
    digests[str(p.relative_to(ROOT))] = val
    return val


def rows(table):
    path = BRANCH / (table + ".tsv")
    require(sha(path) == receipt["files"][path.name], path)
    with path.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r.get("metric","occupancy") == "occupancy":
                yield r


def tcritical():
    # Integrate the t_5 density with x=sqrt(5)*tan(u); invert the CDF.
    lo, hi = 0., math.pi/2
    for _ in range(60):
        u = (lo+hi)/2
        p = .5+(u+2*math.sin(2*u)/3+math.sin(4*u)/12)/math.pi
        if p < .975:
            lo = u
        else:
            hi = u
    return math.sqrt(5)*math.tan((lo+hi)/2)


def mean_triples(triples):
    return tuple(sum(column)/len(triples) for column in zip(*triples))


def check(table, keyfields, expected, fields):
    maxerr = 0.
    seen = set()
    for row in rows(table):
        key = tuple(row[f] for f in keyfields.split())
        require(key not in seen, (table,key))
        seen.add(key)
        for field, x in zip(fields.split(),expected[key],strict=True):
            delta = abs(float(row[field])-float(x))
            require(delta < 1.e-10, (table,key,field,row[field],float(x)))
            maxerr = max(maxerr,delta)
    require(set(expected) == seen,table)
    errors[table] = {"rows":len(seen),"max_abs_error":maxerr}


for path in (technical,readout,source,Path(__file__).resolve()):
    sha(path)
require(json.loads(technical.read_text())["status"]=="passed","technical")
receipt = json.loads(readout.read_text())
manifest = json.loads(source.read_text())
direct = defaultdict(dict)
for row in rows("frames"):
    arm, ps, event = row["name"], int(row["ps"]), int(row["direct"])
    require(event in (0,1) and ps not in direct[arm],(arm,ps,event))
    direct[arm][ps] = event
require(set(direct) == set(manifest) and len(direct)==96,"arm inventory")
counts = {}
for arm in direct:
    require(sorted(direct[arm]) == list(range(0,25001,20)),arm)
    for win, times in WIN.items():
        total = sum(direct[arm][ps] for ps in times)
        counts[arm,win] = (len(times),total,Fraction(total,len(times)))
check("windows","name window",counts,"frames occupied occupancy")
check("arms","name",{(a,):counts[a,"all"] for a in direct},"frames occupied occupancy")
pairs, mothers, packings, contrasts = {}, {}, {}, {}
seeds = set()
critical = tcritical()
for win in WIN:
    for s,k,b in product(S,K,B):
        mother = f"{s}_k{k}_{b}"
        for v in V:
            names = [f"{mother}_v{v}_to{z}" for z in K]
            seeds2 = {manifest[n]["seed"] for n in names}
            require(len(seeds2)==1 and [manifest[n]["k"] for n in names] == list(K), names)
            require(all(manifest[n]["arm"]==mother for n in names), names)
            seeds.update(seeds2)
            x,y = [counts[n,win][2] for n in names]
            pairs[win,mother,str(v)] = (x,y,x-y)
        mothers[win,mother] = mean_triples([pairs[win,mother,str(v)] for v in V])
    for stratum, (ks,bs) in STRATA.items():
        for s in S:
            group = [mothers[win,f"{s}_k{k}_{b}"] for k,b in product(ks,bs)]
            packings[win,stratum,s] = mean_triples(group)
        six = [packings[win,stratum,s] for s in S]
        x,y,d = mean_triples(six)
        diffs = [t[2] for t in six]
        require(d == x-y, (win,stratum))
        half = critical * math.sqrt(sum((q-d)**2 for q in diffs)/(5*6))
        contrasts[win,stratum] = (x,y,d,float(d)-half,float(d)+half,6,5,*diffs)
require(len(seeds)==48,"distinct seeds")
check("paired","window mother v",pairs,"k5 k25 delta")
check("mothers","window mother",mothers,"k5 k25 delta")
check("packings","window stratum start",packings,"k5 k25 delta")
keys = "k5 k25 delta low95 high95 n_packs df s1 s2 s3 s4 s5 s6"
check("contrasts","window stratum",contrasts,keys)
levels = {}
for target in K:
    selected = [name for name in direct if manifest[name]["k"]==target]
    total = sum(counts[name,"all"][1] for name in selected)
    require(len(selected)==48 and Fraction(total,60000)==contrasts["all","all"][K.index(target)],target)
    levels[f"k{target}"] = dict(occupied=total, positive_ps_frames=60000,
                              t0_excluded=len(selected), never=sum(counts[n,"all"][1]==0 for n in selected))
report = dict(scope="Direct column, 20..25000 ps, k5-k25 within each seed, equal seeds and mothers per packing, t(5) on six packing differences.",
              t975=critical, count_check=levels, comparison=errors, sha256=digests,
              estimates={w:{s:dict(zip(keys.split(),map(float,contrasts[w,s]))) for s in STRATA} for w in WIN})
with (HERE / "short_occupancy.json").open("x") as out:
    json.dump(report,out,indent=2)
    out.write("\n")
print(errors)
print(levels)
for s in ("all","k5","k25","N","F"):
    print(s, report["estimates"]["all"][s])
