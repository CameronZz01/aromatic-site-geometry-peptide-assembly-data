"""Read back the frozen tables and verify their agreement independently of summarize.py."""
from pathlib import Path
from collections import defaultdict
import csv, gzip, math, sys

HERE=Path(__file__).resolve().parent
def table(name):
    path=HERE/(name+".tsv")
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))

def check():
    runs=table("runs")
    by_id={(r["uid"],r["probe_nm"]):r for r in runs}
    by_set={(r["seq"],r["arm"],r["start"],r["probe_nm"]):r for r in runs}
    assert len(by_id)==len(by_set)==len(runs)==(48 if HERE.name=="main" else 132)
    metrics=list(runs[0])[7:]
    vals=defaultdict(lambda:defaultdict(list))
    times=defaultdict(list)
    with gzip.open(HERE/"frames.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            k=r["uid"],r["probe_nm"]
            times[k].append(float(r["time_ns"]))
            for m in metrics:
                if r[m]: vals[k][m].append(float(r[m]))
            for g in ["total","aro","other","BB","K","D","F","W"]:
                if not r[g+"_self"]: continue
                base,area,burial,frac=(float(r[g+"_"+a]) for a in ["self","full","buried","buried_pct"])
                assert 0<=area<=base and 0<=frac<=100 and abs(base-area-burial)<1e-12
                assert abs((1-area/base)*100-frac)<1e-12
            for a in ["self","full","buried"]:
                assert abs(float(r[f"aro_{a}"])-float(r[f"W_{a}"] or 0)-float(r[f"F_{a}"] or 0))<1e-12
                assert abs(float(r[f"other_{a}"])-sum(float(r[g+"_"+a] or 0) for g in ("BB","D","K")))<1e-12
            assert abs(float(r["aro_share_pct"])-100*float(r["aro_full"])/float(r["total_full"]))<1e-12
    errors=[]
    assert vals.keys()==by_id.keys()
    for k,d in vals.items():
        assert times[k]==[50.5+i for i in range(300)]
        assert set(d)=={m for m in metrics if by_id[k][m]}
        for m,v in d.items():
            assert len(v)==300
            errors.append(abs(math.fsum(v)/300-float(by_id[k][m])))
    contrasts=defaultdict(list)
    pairs=table("pairs")
    assert len(pairs)==(48 if HERE.name=="main" else 90)
    for r in pairs:
        seq=r["seq"]; p=r["probe_nm"]; plus,minus=r["difference"].split("-")
        new,old=[by_set[seq,arm,r["start"],p] for arm in (plus,minus)]
        assert old["n"]==new["n"]
        for m in metrics:
            if not new[m]: assert not old[m] and not r[m]; continue
            value=float(new[m])-float(old[m])
            errors.append(abs(value-float(r[m])))
            contrasts[seq,r["difference"],p,m].append(value)
    for r in table("summary"):
        v=contrasts.pop((r["seq"],r["difference"],r["probe_nm"],r["metric"]))
        assert len(v)==int(r["pairs"]) and len(v) in (3,6)
        assert sum(x>0 for x in v)==int(r["n_pos"]) and sum(x<0 for x in v)==int(r["n_neg"])
        assert sum(x==0 for x in v)==int(r["n_zero"])
        for key,value in (("mean",math.fsum(v)/len(v)),("min",min(v)),("max",max(v))):
            errors.append(abs(value-float(r[key])))
    assert not contrasts and max(errors)<1e-12
    print(f"{len(by_id)} run-probes; {len(pairs)} pair-probes; {len(errors)} checks; max error {max(errors):.3g}")

if __name__=="__main__":
    if sys.argv[1:]==["main"]: HERE=HERE/"main"
    check()
