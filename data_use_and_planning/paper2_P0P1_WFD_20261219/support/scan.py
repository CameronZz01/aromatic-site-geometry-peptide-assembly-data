"""Scan the starting frames for candidate pairs and their geometric capacity."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv

OUT = Path(__file__).resolve().parent
P2 = OUT.parents[1] / "paper2_P2_WFD_20261218"
sys.path.insert(0, str(P2/"science"))
import setup_io as io
from setup_io import need, js, sha, now
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

CORE = P2/"science/core"
checks = {r["arm"]:r for r in js(CORE/"checks.json")["sources"]}
need(set(checks)==set(io.arms), "incomplete arm grid")

def write(name, rows, fields=None):
    with (OUT/name).open("x",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=fields or list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def top(c):
    ids,counts=np.unique(c,return_counts=True)
    ids=ids[np.lexsort((ids,-counts))]
    return [np.flatnonzero(c==k) for k in ids[:2]]+[np.array([],dtype=int)]*(len(ids)==1)

def mindist(x,box,a,b):
    x=x.reshape(600,12,3)
    l,r=[x[idx].reshape(-1,3)%box for idx in (a,b)]
    d,i=cKDTree(l,boxsize=box).query(r,workers=1)
    j=int(d.argmin())
    dv=l[i[j]]-r[j]
    exact=float(np.linalg.norm(dv-box*np.rint(dv/box)))
    need(abs(exact-d[j])<1e-10,"minimum image")
    return exact

def scan(arm):
    start,k,band=arm.split("_")
    f=CORE/(arm+".npz")
    meta=js(P2/"validation/thermo"/(arm+".json"))
    xtc=io.path(arm)/"md.xtc"
    need(checks[arm]["digest"]==sha(f) and checks[arm]["source"]==io.arms[arm]["traj_sha"]==
         meta["sha256"]["md.xtc"] and xtc.stat().st_size==meta["sizes"]["md.xtc"],arm)
    graph_at=now()
    with np.load(f,allow_pickle=False) as z:
        need(np.array_equal(z["time_ps"],np.arange(50500,350000,1000)),arm)
        lab=z["comp"][:275]
        need(lab.shape==(275,600),arm)
    rows=[]
    seg=0
    last=-1
    xtc_at=now()
    with XTCFile(str(xtc),"r") as src:
        need(len(src)==17501,arm)
        for h,c in enumerate(lab):
            ps=50500+1000*h
            a,b=top(c)
            r=dict(arm=arm,start=start,k=int(k[1:]),band=band,t_ps=ps,mother=f"{arm}:{ps}",
                   n1=len(a),n2=len(b),other=600-len(a)-len(b),eligible=int(len(b)>=60),
                   min_nm="",near08=0,near10=0,segment="")
            if len(b)>=60:
                src.seek(ps//20)
                u=src.read()
                box=np.diag(u.box.astype(float))
                need(u.time==ps and u.step==ps*50 and u.x.shape==(7200,3) and np.isfinite(u.x).all()
                     and min(box)>10 and np.array_equal(np.diag(box),u.box),arm)
                d=mindist(u.x.astype(float),box,a,b)
                r.update(min_nm=d,near08=int(d<=.8),near10=int(d<=1.0))
                if d<=.8:
                    if last!=ps-1000:
                        seg+=1
                    r["segment"]=f"{arm}:seg{seg}"
                    last=ps
            rows.append(r)
    return rows,dict(arm=arm,graph_at=graph_at,xtc_at=xtc_at,finished=now(),graph=checks[arm]["digest"],
                     expected_xtc=checks[arm]["source"])

def match(a,b):
    result=[]
    for x in a:
        if not x["eligible"]: continue
        for y in b:
            if not y["eligible"] or abs(x["t_ps"]-y["t_ps"])>5000: continue
            n,m=[abs(x[f]-y[f]) for f in ("n1","n2")]
            result.append((x,y,n,m))
    return result

def capacity(pairs):
    if not pairs: return 0
    a,b=zip(*[(x["t_ps"]//1000-50,y["t_ps"]//1000-50) for x,y,*_ in pairs])
    graph=coo_matrix((np.ones(len(pairs)),(a,b)),shape=(275,275)).tocsr()
    return int(np.sum(maximum_bipartite_matching(graph,perm_type="column")>=0))

def summarize(byarm):
    support=[]; pairs=[]; partners={}
    for start in [f"s{i}" for i in range(1,7)]:
        for band in "NF":
            a,b=[byarm[f"{start}_k{k}_{band}"] for k in (5,25)]
            comb=match(a,b)
            for dt in (0,5):
                q=[p for p in comb if abs(p[0]["t_ps"]-p[1]["t_ps"])<=1000*dt]
                size=[p for p in q if max(p[2:])<=30]
                near=[p for p in q if p[0]["near08"] and p[1]["near08"]]
                keep=[p for p in near if max(p[2:])<=30]
                r=dict(start=start,band=band,dt_ns=dt,both=len(q),both_size=len(size),
                       both_near08=len(near),both_near10=sum(x["near10"] and y["near10"] for x,y,*_ in q),
                       common=len(keep),unique5=len({p[0]["mother"] for p in keep}),
                       unique25=len({p[1]["mother"] for p in keep}),max_disjoint=capacity(keep))
                support.append(r)
                if dt:
                    for x,y,d1,d2 in keep:
                        pairs.append(dict(start=start,band=band,mother5=x["mother"],mother25=y["mother"],
                            t5_ps=x["t_ps"],t25_ps=y["t_ps"],dt_ps=x["t_ps"]-y["t_ps"],
                            abs_diff1=d1,abs_diff2=d2,min5_nm=x["min_nm"],min25_nm=y["min_nm"]))
                        for p in (x,y):
                            partners[p["mother"]]=partners.get(p["mother"],0)+1
    frames=[r for arm in sorted(byarm) for r in byarm[arm]]
    mothers=[dict(r,partners=partners.get(r["mother"],0)) for r in frames if r["near08"]]
    sources=[]
    for arm,rows in sorted(byarm.items()):
        near=[r for r in rows if r["near08"]]
        matched=[r for r in near if r["mother"] in partners]
        sources.append(dict(arm=arm,start=rows[0]["start"],k=rows[0]["k"],band=rows[0]["band"],
                     grid=len(rows),eligible=sum(r["eligible"] for r in rows),near10=sum(r["near10"] for r in rows),
                     near08=len(near),segments=len({r["segment"] for r in near}),matched=len(matched),
                     matched_segments=len({r["segment"] for r in matched})))
    need(len(frames)==6600 and len({r["mother"] for r in frames})==6600,"grid")
    write("grid.tsv",frames)
    write("sources.tsv",sources)
    write("mothers.tsv",mothers,list(frames[0])+["partners"])
    write("pairs.tsv",pairs,"start band mother5 mother25 t5_ps t25_ps dt_ps abs_diff1 abs_diff2 min5_nm min25_nm".split())
    write("support.tsv",support)
    print("near frames",len(mothers),"common",len(pairs),"unique",len(partners))
    for r in support:
        if r["dt_ns"]==5: print(r)
    for band in "NF":
        for k in (5,25):
            print(band,k,[r["near08"] for r in sources if r["band"]==band and r["k"]==k])

if __name__=="__main__":
    files=[OUT/"SCOPE.md",OUT/"scan.py",CORE/"checks.json",P2/"science/measure.py",
           P2/"science/setup_io.py",P2/"b1_support/SCOPE.md",P2/"b1_support/support.py",
           P2/"validation/receipt.json",P2/"validation/arms.tsv"]
    pins={str(p.relative_to(OUT.parents[1])):sha(p) for p in files}
    io.record(OUT/"start.json",dict(utc=now(),sha256=pins))
    with ThreadPoolExecutor(max_workers=3) as pool:
        data=list(pool.map(scan,sorted(io.arms)))
    summarize({meta["arm"]:rows for rows,meta in data})
    io.record(OUT/"scan.json",dict(utc=now(),inputs=[meta for rows,meta in data],start_sha=sha(OUT/"start.json")))
