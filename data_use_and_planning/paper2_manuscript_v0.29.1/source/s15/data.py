"""Check the data of Figure S15 against the matching, run-level, size and time tables."""
import csv
import json
from collections import Counter
from pathlib import Path
from statistics import mean
from math import isclose, isfinite

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
def read(name):
    f = ROOT / "assets/data" / f"cluster_contacts_{name}.tsv"
    with f.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def chosen(r):
    return (r["size_limit"], r["gap_ns"], r["follow_ns"], r["beads"]) == ("5%", "10", "20", "adapted")

def key(r, arm=None):
    return (r["sequence"], int(r["peptides"]), arm or r["change"], r["packing"])

def equal(a, b):
    assert isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-10), (a, b)

seq = [("WFD",600), ("KWW",600), ("KFF",1200), ("FFK",1200)]
small = [("WFD",200), ("KWW",200)]
sep = [("WDF",600), ("WKW",600), ("FKF",1200)]
ret, aro, both = "unmodified", "aromatic term", "both terms"
groups = [
    ("Aromatic only", "All peptides", aro, seq),
    ("Both terms", "All peptides", both, small + seq),
    ("Both terms", "199 of 200", "both terms, the other 199", small),
    ("Both terms", "1 of 200", "both terms, one peptide", small),
    ("Both terms", "All peptides", both, sep),
]
raw = {k:read(k) for k in ("pairs","runs","by_size","curves")}
rlist = [r for r in raw["runs"] if chosen(r)]
runs = {key(r):r for r in rlist}
assert len(runs) == len(rlist)
pairs = [r for r in raw["pairs"] if chosen(r)]
included = {(q,n,term) for _,_,term,items in groups for q,n in items}
plotted = [r for r in pairs if key(r)[:3] in included]
assert len(plotted) == len(set(map(key,plotted))) == 69
controls = Counter(key(r,ret) for r in plotted)
assert Counter(controls.values()) == {1:9,2:12,3:12}
omitted = Counter(r["change"] for r in pairs if key(r)[:3] not in included)
assert omitted == {"other term":6,"5":3,"5 at 0.95 nm":6,"5 at 0.80 nm":6}
audit = {"source_rows": {k:len(v) for k,v in raw.items()}, "filtered_pairs":len(pairs),
         "conditions_not_in_S90":omitted, "plotted_pairs":69, "controls":len(controls),
         "controls_by_number_of_uses":Counter(controls.values()), "rows":[], "groups":[]}
for r in plotted:
    for k,which in [(key(r,ret),"before"),(key(r),"after")]:
        run = runs[k]
        equal(r["kept_"+which], run["kept"])
        equal(r["followed_"+which], run["followed"])
        equal(r["meetings_"+which], run["meetings_per_1000"])
        equal(r["meetings_"+which], 1000 * int(run["contacts"]) / int(run["pair_ns"]))
        assert 0 <= float(run["kept"]) <= 1 and int(run["followed"]) > 0
        assert 0 < float(run["meetings_per_1000"]) < float("inf")
    r["delta"] = 100*(float(r["kept_after"])-float(r["kept_before"]))
    r["ratio"] = float(r["meetings_after"])/float(r["meetings_before"])
    assert (r["delta"]<0)==(r["kept"]=="less")
    assert (r["ratio"]<1)==(r["meetings"]=="less")
cells = []
def counts(rs):
    return [len(rs),sum(r["delta"]<0 for r in rs),sum(r["ratio"]<1 for r in rs)]

for i,(term,who,arm,items) in enumerate(groups):
    block=[]
    for q,n in items:
        rs=sorted([r for r in plotted if key(r)[:3]==(q,n,arm)],key=key)
        assert len(rs)==(6 if n==200 else 3)
        cells.append((i,q,n,rs))
        block.extend(rs)
        audit["rows"].append([q,n,arm,*counts(rs)])
    audit["groups"].append([term,who,items,*counts(block)])
assert [g[-3:] for g in audit["groups"]] == [[12,12,12],[24,23,22],[12,11,12],[12,8,2],[9,1,1]]
with (HERE/"paired.tsv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=plotted[0].keys(), delimiter="\t")
    w.writeheader()
    w.writerows([r for _,_,_,rows in cells for r in rows])

bins = ["5-10","10-20","20-50"]
size_rows = raw["by_size"]
assert len(size_rows)==48
pool = {(q,n,t) for q,n in small+seq for t in ([ret,both] if n==200 else [ret,aro,both])}
used = [r for k,r in runs.items() if k[:3] in pool]
assert len(used)==60 and sum(r["change"]==ret for r in used)==24
def weighted(rs,w):
    total=sum(int(r[w]) for r in rs)
    return sum(float(r["kept"])*int(r[w]) for r in rs)/total,total
for k in pool:
    ss = [s for s in size_rows if (s["sequence"],int(s["peptides"]),s["change"])==k]
    rr = [r for r in used if key(r)[:3]==k]
    assert sorted(v["smaller_cluster_pct"] for v in ss)==sorted(bins)
    for a,b in zip(weighted(ss,"contacts"),weighted(rr,"followed")):
        equal(a,b)
size = [[weighted([r for r in size_rows if (r["change"]!=ret)==remove and r["smaller_cluster_pct"]==b],"contacts") for b in bins] for remove in (False,True)]
audit["size_fraction_and_n_retained_removed"] = size
assert [[v[1] for v in row] for row in size]==[[166,69,26],[482,268,101]]

by_time = [r for r in raw["curves"] if r["beads"]=="adapted" and r["size_limit"]=="5%" 
           and key(r)[:2] in seq and r["change"] in [ret,aro]]
assert len(by_time)==480
curves = {}
audit["links"] = {}
for q,n in seq:
    for t in [ret,aro]:
        packs,zeros,events=[],[],[]
        for i in ("1","2","3"):
            k=(q,n,t,i)
            rows=sorted([r for r in by_time if key(r)==k],key=lambda r:int(r["ns_after_contact"]))
            assert [int(r["ns_after_contact"]) for r in rows]==list(range(20))
            assert {r["contacts"] for r in rows}=={runs[k]["followed"]}
            equal(mean(float(r["together"]) for r in rows),runs[k]["kept"])
            packs.append([float(r["links_mean"]) for r in rows])
            assert all(isfinite(x) and 0<=x<44 for x in packs[-1])
            zeros.append(float(rows[-1]["no_link"]))
            events.append(int(rows[-1]["contacts"]))
            equal(zeros[-1]*events[-1],round(zeros[-1]*events[-1]))
        tag=f"{q} {t}"
        curves[q,t]=packs
        audit["links"][tag]={"n":events, "mean":[mean(v) for v in zip(*packs)],
                            "zero_19":zeros, "mean_zero_19":mean(zeros)}
for t,ncomplete,limits in [(ret,144,[6,14]),(aro,294,[41,68])]:
    stats=[audit["links"][f"{q} {t}"] for q,n in seq]
    assert sum(sum(v["n"]) for v in stats)==ncomplete
    vals=[100*v["mean_zero_19"] for v in stats]
    assert [round(min(vals)),round(max(vals))]==limits
(HERE/"data_check.json").write_text(json.dumps(audit,indent=2))
if __name__=="__main__":
    print(audit["groups"],size)
    print({k:round(100*r["mean_zero_19"],2) for k,r in audit["links"].items()})
