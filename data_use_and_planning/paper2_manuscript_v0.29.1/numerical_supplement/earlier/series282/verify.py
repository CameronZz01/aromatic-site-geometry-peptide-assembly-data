"""Offline audit of the WFD numerical package. No graphical or MD software required."""
import csv, gzip, hashlib, json, math, shutil, statistics, subprocess, sys, tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np

D=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions required. Run without -O.")

def read(key):
    with (D/(key+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def eq(x,y,tol=1e-10):
    x,y=float(x),float(y)
    assert (math.isnan(x) and math.isnan(y)) or abs(x-y)<=tol,(x,y)

def integrity():
    inventory={}
    for row in (D/"SHA256SUMS").read_text().splitlines():
        sha,name=row.split("  ")
        assert name not in inventory
        inventory[name]=sha
    paths={str(p.relative_to(D)):p for p in D.rglob("*") if p.is_file() and p!=D/"SHA256SUMS"}
    assert inventory.keys()==paths.keys(),inventory.keys() ^ paths.keys()
    for name,p in paths.items():
        with p.open("rb") as f:
            assert not p.is_symlink() and hashlib.file_digest(f,"sha256").hexdigest()==inventory[name],name
    print("PASS: SHA-256 of",len(paths),"package members",flush=True)

def task(path,quiet=False):
    result=subprocess.run([sys.executable,"-E","-s","-B",path.name],cwd=path.parent,
        stdout=subprocess.PIPE if quiet else None,check=True,text=True)
    if quiet: print(result.stdout.splitlines()[0])

def surface():
    with tempfile.TemporaryDirectory() as td:
        dest=Path(td)/"surface"
        shutil.copytree(D/"surface",dest)
        task(dest/"summarize.py",True)
        task(dest/"check_tables.py")
        for name in ("runs.tsv","pairs.tsv","summary.tsv","gate.tsv"):
            with (dest/name).open() as f:
                calculated=list(csv.DictReader(f,delimiter="\t"))
            frozen=read("surface/"+Path(name).stem)
            for a,b in zip(calculated,frozen,strict=True):
                assert a.keys()==b.keys()
                for key in a:
                    if a[key]!=b[key]: eq(a[key],b[key])
    print("PASS: 66 SASA arrays to all four frozen tables")

def waters():
    groups=dict(aromatic=[1,2,3,4,5,7,8,9],BB=[0,6,10],Asp=[11],Trp=[1,2,3,4,5],
                Phe=[7,8,9],without_Trp4=[1,2,4,5,7,8,9],all=list(range(12)))
    values={}
    for row in read("water/arm"):
        arm=row["arm"]
        with np.load(D/"water"/(arm+".npz"),allow_pickle=False) as z:
            i=z["i"]
            assert np.array_equal(i,sorted([*range(0,300,10),*range(9,290,10)]))
            assert np.array_equal(z["t_ps"],50500+1000*i)
            assert np.allclose(z["r_nm"],[.55,.6,.65])
            counts=z["water_count"]
            assert counts.shape==(59,3,600,12) and counts.dtype==np.uint8
        for j,r in enumerate((.55,.60,.65)):
            for g,beads in groups.items():
                c=counts[i%10==0,j][:,:,beads]
                v=np.array([(c>0).mean(),c.mean()])
                values[arm,g,r]=v
                for m,x in zip(("W","n"),v):
                    eq(x,row[f"{g}_{m}_{round(r*100)}"])
    assert len(values)==504
    deltas={}
    for row in read("water/sensitivity_pairs"):
        s,g,r,k=row["start"],row["group"],float(row["r_nm"]),row["contrast"]
        a,b,c,d=[values[f"s{s}_k{h}",g,r] for h in ("5_N","5_F","25_N","25_F")]
        v={"N:k5-k25":a-c,"F:k5-k25":b-d,"k5:N-F":a-b,"k25:N-F":c-d,"mean:N-F":(a-b+c-d)/2}[k]
        eq(v[0]*100,row["W_pp"]);eq(v[1],row["n"])
        deltas[s,g,r,k]=v[1]
    assert len(deltas)==630
    print("PASS: 24 water arrays, 504 arm/group/cutoff and 630 sensitivity rows")
    return deltas

def branches():
    members=json.loads((D/"branch/members.json").read_text())
    arms=json.loads((D/"branch/arms.json").read_text())
    assert len(members)==24 and len(arms)==96
    for r in read("branch/selected"):
        a=members[r["arm"]]
        assert a["ps"]==int(r["t_ps"]) and set(a["a"]).isdisjoint(a["b"])
        b=b";".join(np.asarray(a[k],dtype="<i4").tobytes() for k in ("a","b"))
        assert hashlib.sha256(b).hexdigest()==r["xtc_members_sha"]==r["trr_members_sha"]
    assert members["s3_k25_F"]["ps"]==98500
    direct=defaultdict(list); water=defaultdict(list)
    with gzip.open(D/"branch/frames.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            key=r["name"]; t=int(r["ps"])
            assert t==20*len(direct[key])
            hit=int(r["direct"])
            assert hit==int(int(r["n_links"])>0)
            direct[key].append(hit)
            assert bool(r["w_ab"])==(t%500==0)
            if t%500==0:
                eq((float(r["w_a"])+float(r["w_b"]))/2,r["w_ab"])
                water[key].append(float(r["w_ab"]))
    assert direct.keys()==water.keys()==arms.keys()
    means=defaultdict(list); seeds=defaultdict(set)
    for key,r in arms.items():
        assert len(direct[key])==1251 and len(water[key])==51
        mother=r["arm"]
        assert r["ps"]==members[mother]["ps"]
        v,target=key[len(mother)+1:].split("_to")
        assert int(target)==r["k"] and v in ("v1","v2")
        seeds[mother,v].add((r["seed"],r["ld"]))
        s,_,group=mother.split("_")
        for m,data in (("occupancy",direct),("w_ab",water)):
            for stratum in ("all",group):
                means[s,stratum,m,target].append(statistics.mean(data[key][1:]))
    assert len(seeds)==48 and all(len(v)==1 for v in seeds.values())
    paired={}
    for row in read("branch/matched_branches"):
        key=row["start"],row["stratum"],row["metric"]
        x,y=[means[key+(k,)] for k in ("5","25")]
        assert len(x)==len(y)==2*int(row["n_mothers"])
        a,b=statistics.mean(x),statistics.mean(y)
        eq(a,row["k5"]);eq(b,row["k25"]);eq(a-b,row["delta"])
        paired[key]=a-b
    assert len(paired)==36
    print("PASS: 24 mother lists, 48 velocity pairs, 120096 frame rows, 36 packing contrasts")
    return paired

def panels(water,branch):
    surf={(r["seq"],r["difference"],r["start"]):r for r in read("surface/pairs") if r["probe_nm"]=="0.14"}
    rows=read("panels/figure5")+read("panels/figure6_branches")
    assert len(rows)==28
    for r in rows:
        p,g,k,n=r["panel"],r["group"],r["contrast"],int(r["n"])
        values=[]
        for i in range(1,n+1):
            if p=="5a": a=water[str(i),g,.6,k]
            elif p=="6e": a=branch["s"+str(i),"all",g]
            else: a=float(surf["WFD" if p=="5b" else g,k,str(i)][r["field"]])
            v=float(r["multiplier"])*a
            eq(v,r["packing"+str(i)])
            values.append(v)
        mean=statistics.mean(values)
        eq(mean,r["mean"])
        if p in ("5a","6e"):
            assert n==6 and r["interval"]=="paired t 95%"
            hw=2.570581835636305*statistics.stdev(values)/math.sqrt(n)
            lo,hi=mean-hw,mean+hw
        else:
            assert r["interval"]=="min-max"
            lo,hi=min(values),max(values)
        eq(lo,r["low"]); eq(hi,r["high"])
    lookup={}
    for r in read("events/fig6cd"):
        for arm,suffix in (("retained","before"),("removed","after")):
            k=("6bc" if r["size_limit"]=="5%" else "6d",r["beads"],r["sequence"],r["packing"],arm)
            lookup[k]=(r["followed_"+suffix],100*float(r["kept_"+suffix]))
    assert len(lookup)==36
    for r in read("panels/figure6_connectivity"):
        n,value=lookup.pop(tuple(r[k] for k in ("panel","beads","seq","packing","arm")))
        eq(n,r["complete"]); eq(value,r["mean_connected_pct"])
    assert not lookup
    s17=read("panels/S17_all")
    assert [r for r in s17 if r["in_r"]=="True"]==read("events/S17a")
    extra=[r for r in s17 if r["in_r"]=="False"]
    assert len(extra)==4
    for r in extra:
        base="|".join(r[k] for k in ("beads","peptides","sequence","arm"))
        records=[x for x in read("events/runs") if x["archive"]=="cco6" and x["run_id"].rsplit("|",1)[0]==base]
        assert len(records)==3
        eq(100*statistics.mean(float(x["connected_fraction"]) for x in records),r["kept_pct"])
    print("PASS: Fig. 5a-c, 6b-e panel targets; 4 extra S17 connectivity values outside r")

def extra_panels():
    sites={(r["arm"],r["start"]):r for r in read("panels/sites")}
    assert len(sites)==24
    delta=read("panels/crossed")
    for r,d in zip(delta,read("probe/deltas"),strict=True):
        assert all(r[k]==d[k] for k in ("contrast","packing","first","second"))
        a,b=[sites[r[t],r["packing"]] for t in ("first","second")]
        for k in "IUGO":
            eq((float(b[k])-float(a[k]))*(100 if k in "GO" else 1),r[k])
        for k in "SAE": eq(r[k],d[k])
    ranges=read("panels/crossed_means_ranges")
    assert len(ranges)==20
    for r in ranges:
        values=[float(t[r["stat"]]) for t in delta if t["contrast"]==r["contrast"]]
        assert len(values)==6
        eq(statistics.mean(values),r["mean"]);eq(min(values),r["lo"]);eq(max(values),r["hi"])
    data={}
    for r in read("aa/observations"):
        total=int(r["total"])
        assert total==24*2891==sum(int(r[k]) for k in "none one_site single_shared disjoint shared_plus_other".split())
        for k in ("shared_plus_other","single_shared"):
            data["WFD/WDF",r["config"],r["start"],r["arm"],k]=100*int(r[k])/total
    for r in read("aa/contacts"):
        a,b,c,d,e,f=[int(r[k]) for k in "single strict_X strict_Y disjoint three four".split()]
        joint=d+e+f
        total=a+b+c+joint
        assert 0<total<=24*8*2891
        for k,v in zip(("restrained","partner","both"),(b+joint,c+joint,joint)):
            data[r["pair"],r["config"],r["start"],r["arm"],k]=100*v/total
    paired=read("aa/paired")
    assert len(data)==192 and len(paired)==16
    for r in paired:
        pair,model,metric=r["mixture"],r["config"],r["measure"]
        arms=("near","far") if pair=="WFD/WDF" else ("short","mid")
        vals=[]
        for s in ("A1","A2","A3","B1","B2","B3"):
            x,y=[data[pair,model,s,arm,metric] for arm in arms]
            vals.append(x-y);eq(x-y,r[s])
        m=statistics.mean(vals); h=2.570581835636305*statistics.stdev(vals)/math.sqrt(6)
        eq(m,r["mean_pp"]);eq(m-h,r["lo95"]);eq(m+h,r["hi95"])
    print("PASS: Fig. 4 all 20 means/ranges; Fig. 7 all 16 paired contrasts with separate denominators")

def context():
    rows=read("context/isomers")
    assert len(rows)==68
    for r in rows:
        for w in ("main","late"):
            d=float(r["d_"+w]);o=float(r["O_"+w])
            assert d*o!=0
            eq(o*(100 if d<0 else -100),r["closer_minus_farther_"+w+"_pp"])
    assert sum(float(r["closer_minus_farther_main_pp"])<0 for r in rows)==8
    def compare(r,x,y):
        assert len(x)==len(y)==3
        eq(statistics.mean(x)-statistics.mean(y),r["center"])
        eq(min(x)-max(y),r["lo"]); eq(max(x)-min(y),r["hi"])
    for r in read("context/spring_distance"):
        for k in ("B","d"):
            eq(float(r[k+"_removed_nm"])-float(r[k+"_retained_nm"]),r["delta_"+k+"_nm"])
    for r in read("context/spring_order"):
        compare(r,*[[float(t["value"]) for t in read("context/spring_runs")
                    if t["sequence"]==s and t["metric"]==r["metric"] and t["arm"]==r["arm"]]
                    for s in ("SWKWS","SKWWS")])
    for r in read("context/kww_percent"):
        x=[100*int(t[r["event"]+"_count"])/int(t["peptide_frames"])
           for t in read("context/kww_runs") if t["model"]==r["model"]]
        assert len(x)==6
        eq(statistics.mean(x),r["center"]);eq(min(x),r["lo"]);eq(max(x),r["hi"])
    for r in read("context/wfd_contrasts"):
        scale=100 if r["units"]=="pp" else 1
        compare(r,*[[scale*float(t[r["metric"]]) for t in read("context/wfd_runs")
                    if t["sequence"]==s and t["configuration"]==r["configuration"]
                    and t["batch"]==r["batch"] and t["nominal_peptide_mM"]==r["nominal_mM"]]
                    for s in ("WFD","WDF")])
    print("PASS: Fig. 8 sign transforms, spring differences and Fig. 9 pure-box summaries")

def thresholds():
    rows=read("mixed/threshold_crosscheck")
    assert len(rows)==12
    events={(r["cell"],r["packing"],r["arm"]):r for r in read("mixed/events") if r["minimum"]=="30"}
    for r in rows:
        assert all(r[k]=="True" for k in ("risk_same","contact_same","together20_same"))
        _,q,b,s,a=r["arm"].split("_")
        item=events[q+"_"+b,s[1:],a]
        for k in ("opportunities","contacts","per1000","complete","kept_pct"):
            eq(r["direct30_"+k],r["via6_"+k]);eq(r["direct30_"+k],item[k])
    print("PASS: 12 reported direct vs filtered threshold summaries")

if __name__=="__main__":
    integrity()
    for name in ("events/verify.py","probe/check.py","mixed/check.py","time/verify.py"):
        task(D/name)
    thresholds()
    extra_panels()
    context()
    surface()
    panels(waters(),branches())
    print("PASS: numeric audit only")

