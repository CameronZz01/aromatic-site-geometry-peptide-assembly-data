"""Check the pair set and the maximum capacities with a separate grid and path search."""
from scan import OUT,io,sha,js,need,np,now
from pathlib import Path
from collections import defaultdict

def cardinality(mask):
    right={}
    def augment(i,visited):
        for j in np.flatnonzero(mask[i]):
            if j in visited: continue
            visited.add(j)
            if j not in right or augment(right[j],visited):
                right[j]=i
                return True
        return False
    return sum(augment(i,set()) for i in range(len(mask)))

def main():
    proof=js(OUT/"validation.json")
    for p,h in proof["sha256"].items(): need(sha(OUT.parents[1]/p)==h,p)
    grid=io.read(OUT/"grid.tsv")
    lookup=defaultdict(list)
    for r in grid: lookup[r["arm"]].append(r)
    stats=io.read(OUT/"support.tsv")
    hits=set()
    for r in stats:
        s,b=r["start"],r["band"]
        a,c=[lookup[f"{s}_k{k}_{b}"] for k in (5,25)]
        def arr(rows,k): return np.array([float(q[k] or "inf") for q in rows])
        def dif(k): return np.abs(arr(a,k)[:,None]-arr(c,k))
        def both(k,cmp): return cmp(arr(a,k))[:,None]&cmp(arr(c,k))
        valid=both("n2",lambda z:z>=60)&(dif("t_ps")<=1000*int(r["dt_ns"]))
        size=valid&(dif("n1")<=30)&(dif("n2")<=30)
        near=valid&both("min_nm",lambda z:z<=.8)
        common=near&size
        d=dict(both=valid.sum(),both_size=size.sum(),both_near08=near.sum(),
               both_near10=(valid&both("min_nm",lambda z:z<=1.)).sum(),
               common=common.sum(),unique5=common.any(axis=1).sum(),
               unique25=common.any(axis=0).sum(),max_disjoint=cardinality(common))
        need(all(int(r[k])==v for k,v in d.items()),r)
        if int(r["dt_ns"])==5:
            hits.update((a[i]["mother"],c[j]["mother"]) for i,j in zip(*np.where(common)))
    pairs=io.read(OUT/"pairs.tsv")
    need(len(hits)==len(pairs) and hits=={(r["mother5"],r["mother25"]) for r in pairs},"pairs")
    rebuild={r["mother"]:r for r in io.read(OUT/"rebuild.tsv")}
    summary=[]
    for band in "NF":
        for k in (5,25):
            q=[r for r in grid if r["band"]==band and int(r["k"])==k]
            z=[r for r in q if int(r["near08"])]
            good=[r for r in z if rebuild[r["mother"]]["same_members"]==rebuild[r["mother"]]["trr_pass"]=="1"]
            summary.append(dict(band=band,k=k,grid=len(q),eligible=sum(int(r["eligible"]) for r in q),
                       near08=len(z),segments=len({r["segment"] for r in z}),starts=len({r["start"] for r in z}),
                       identical_pass=len(good),identical_starts=len({r["start"] for r in good})))
    print(summary)
    io.record(OUT/"recount.json",dict(at=now(),summary=summary,n_pairs=len(hits),
                      n_unique=len({m for p in hits for m in p}),n_strata=len(stats),
                      source=sha(OUT/"validation.json"),script=sha(Path(__file__))))
if __name__=="__main__": main()
