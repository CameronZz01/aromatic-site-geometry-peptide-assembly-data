"""Summarize archived frame totals only at the fixed P0-C levels. No fitting or resampling."""
from sasa import HERE, read, dump, sha, np, json, sys, GRID, PROBES, SINGLE, DOUBLE, MAIN, REF, REF_SHA256
import csv, gzip, io, math

CONTRASTS = [("distance_held","WFD","F25","F5",6),("distance_held","WFD","N25","N5",6),
             ("coefficient_held","WFD","F25","N25",6),("coefficient_held","WFD","F5","N5",6)]
CONTRASTS += [("single",seq,"A","H",3) for seq in SINGLE] + [("double",seq,"A","OFF",3) for seq in DOUBLE]
GROUPS = ["total","aro","other","BB","D","K","W","F"]
KPI = [f"{group}_{metric}" for group in GROUPS for metric in ("self","full","buried","buried_pct")]
KPI += ["aro_share_pct","aro_minus_other_buried_pp"]
def frame_area(z,p,n):
    """Group names are indexed directly by the -output selections. No group is inferred from the old S91a table."""
    labels=list(map(str,z["labels"]))
    v={}
    for ext in ("self","full"):
        x=z[f"{ext}_{p}"]
        assert x.shape==(300,len(labels)) and (x>0).all()
        assert (np.abs(x[:,0]-x[:,1:].sum(axis=1))/x[:,0]).max()<1e-4
        a={k:r/n for k,r in zip(labels,x.T)}
        a["aro"]=a.get("W",0)+a.get("F",0)
        a["other"]=a["BB"]+a.get("D",0)+a.get("K",0)
        for k,y in a.items():
            v[f"{k}_{ext}"]=y
    for g in a:
        y=v[f"{g}_self"]-v[f"{g}_full"]
        assert (y>=0).all()
        v[f"{g}_buried"]=y
        v[f"{g}_buried_pct"]=100*y/v[f"{g}_self"]
    v["aro_share_pct"]=100*v["aro_full"]/v["total_full"]
    v["aro_minus_other_buried_pp"]=v["aro_buried_pct"]-v["other_buried_pct"]
    assert set(v)<=set(KPI)
    return v

def summarize(main_only=False):
    # Local verbatim copy of the v0.27.2 aggregation_propensity.tsv table (whole-box reference only).
    assert sha(REF)==REF_SHA256,REF
    top=read(HERE/"topology.tsv")
    ap={(r["sequence"],r["arm"],int(r["start"])):r for r in read(REF) if r["beads"]=="adapted"}
    target=HERE/("main" if main_only else ".")
    target.mkdir(exist_ok=True)
    runmap={}; audits=[]; runrows=[]
    with gzip.GzipFile(filename=str(target/"frames.tsv.gz"),mode="wb",mtime=0) as stream, io.TextIOWrapper(stream) as out:
        out.write("\t".join(["uid","probe_nm","time_ns",*KPI])+"\n")
        for t in top:
            uid=t["uid"]; path=HERE/"areas"/(uid+".npz")
            if main_only and not uid.startswith("s"): continue
            with np.load(path,allow_pickle=False) as z:
                m=json.loads(str(z["meta"])); seq=m["sequence"]; n=m["n"]; s=m["start"]; a=m["arm"]
                assert uid==m["uid"] and t["xtc_sha256"]==m["sha256"] and t["template_sha256"]==m["itp_sha256"]
                assert t["roles"]==m["roles"] and t["types"]==m["types"] and t["radius_nm"]==m["rad_nm"]
                assert np.array_equal(z["times"],GRID) and int(t["n"])==n
                assert list(dict.fromkeys(["total"]+m["roles"].split(",")))==list(z["labels"])
                assert m["self_gap_lower_nm"]>.91 and m["min_box_nm"]>10
                audits.append(dict(**m,area_sha256=sha(path)))
                for p in PROBES:
                    x=frame_area(z,p,n)
                    r={k:y.mean() for k,y in x.items()}
                    ref=float(ap[seq,a,s][f"sasa_window_{p}"])
                    assert abs(r["total_full"]*n/ref-1)<=.01
                    assert abs(r["total_full"]*n/ref-1-m[f"rel_err_{p}"])<1e-12
                    runmap[seq,a,s,p]=r
                    runrows.append(dict(uid=uid,seq=seq,arm=a,start=s,n=n,probe_nm=p,frames=len(GRID),
                                        **{k:r.get(k,"") for k in KPI}))
                    for idx,ns in enumerate(GRID):
                        out.write("\t".join([uid,str(p),str(ns)]+[str(x[k][idx]) if k in x else "" for k in KPI])+"\n")
    assert len(runmap)==len(runrows)==(48 if main_only else 132)
    dump(target/"qc.tsv",audits)
    dump(target/"runs.tsv",runrows)
    pairs=[]; report=[]; gate=[]
    for task,seq,left,right,rep in (CONTRASTS[:4] if main_only else CONTRASTS):
        for p in PROBES:
            ident=dict(operation=task,seq=seq,difference=f"{right}-{left}",probe_nm=p)
            rows=[]
            for s in range(1,rep+1):
                l=runmap[seq,left,s,p]; r=runmap[seq,right,s,p]
                assert l.keys()==r.keys()
                deltas={k:r[k]-l[k] for k in r}
                rows.append(deltas)
                pairs.append(dict(**ident,start=s,**{k:deltas.get(k,"") for k in KPI}))
            for k in KPI:
                if k not in rows[0]: continue
                v=np.array([r[k] for r in rows])
                report.append(dict(**ident,metric=k,unit="pp" if k.endswith(("_pct","_pp")) else "nm2_per_peptide",
                                   pairs=rep,mean=v.mean(),min=v.min(),max=v.max(),n_pos=int((v>0).sum()),
                                   n_neg=int((v<0).sum()),n_zero=int((v==0).sum())))
            key=["total_full","aro_full","aro_self","aro_buried","aro_share_pct","aro_buried_pct","other_buried_pct","aro_minus_other_buried_pp"]
            ok=[r["aro_full"]<0 and r["aro_buried"]>0 and r["aro_minus_other_buried_pp"]>0 for r in rows]
            gate.append(dict(**ident,pairs=rep,**{k:np.mean([r[k] for r in rows]) for k in key},
                             n_aro_full_decrease=sum(int(r["aro_full"]<0) for r in rows),
                             n_aro_buried_increase=sum(int(r["aro_buried"]>0) for r in rows),
                             n_aro_gt_other=sum(int(r["aro_minus_other_buried_pp"]>0) for r in rows),
                             n_joint=sum(ok)))
    dump(target/"pairs.tsv",pairs)
    dump(target/"summary.tsv",report)
    dump(target/"gate.tsv",gate)
    print(len(runrows),"run-probes",len(pairs),"pair-probes; maximum absolute relative S91a error",
          max(abs(m[f"rel_err_{p}"]) for m in audits for p in PROBES))
    print((target/"gate.tsv").read_text())

if __name__=="__main__":
    summarize(main_only=sys.argv[1:]==["main"])
