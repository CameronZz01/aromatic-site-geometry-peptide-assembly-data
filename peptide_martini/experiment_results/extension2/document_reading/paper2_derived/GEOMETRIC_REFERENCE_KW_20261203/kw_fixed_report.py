"""Post-completion reporter; no coordinate access, rotation or file publication here.

The locked wrapper authenticates all input streams and the rectangular chunk set.
All numbers are generated in memory; generate returns (human table, JSON object).
"""
import json
import re
from itertools import product
from pathlib import Path

import numpy as np
from scipy import stats


PARENTS = ("A1", "A2", "A3", "B1", "B2", "B3")
CFGS = ("AA_C", "AA_F")
WINDOWS = ("primary", "shift")
QUANT = ("XmY", "B", "R", "M", "X2", "Y2")
GATED = ("XmY", "B", "R")
SOURCES = ("full", "samp", "ref", "full-ref", "samp-ref", "full-samp")
MASK = {k: np.isin(np.arange(16), v) for k, v in {
    "X2": [5, 6, 7, 9, 10, 11, 13, 14, 15],
    "Y2": [3, 6, 7, 9, 11, 12, 13, 14, 15],
    "B": [5, 7, 10, 11, 13, 14, 15], "BJ": [7, 11, 13, 14, 15],
    "M": [6, 7, 9, 11, 13, 14, 15]
}.items()}


def check(yes, msg):
    if not yes:
        raise ValueError(msg)


def values(p):
    """Probabilities averaged within each record first; p is the equal-record mask mean."""
    if not np.isfinite(p).all():
        return {k: None for k in QUANT}
    z = {k: float(p[v].sum()) for k, v in MASK.items()}
    check(abs(z["X2"]-z["Y2"] - (p[[5,10]].sum()-p[[3,12]].sum())) < 1e-12,
          "direction contrast differs from directly counted strict masks")
    return {k: (z["X2"] - z["Y2"] if k == "XmY" else
                z["BJ"] / z["B"] if k == "R" and z["B"] > 0 else
                None if k == "R" else z[k]) for k in QUANT}


def minus(a, b):
    return None if a is None or b is None else a - b


def onecell(meta, counts, hist, spec, low, threshold):
    """No adaptation to sample outcome. Non-full support can invalidate a full-target contrast."""
    i = 5 if spec == "kw" else 4
    mask = meta[:, i].astype(int)
    n = len(mask)
    h = np.asarray(hist, dtype=float)
    check(h.shape == (16,) and np.all(h >= 0) and np.isfinite(h).all(), "bad full histogram")
    pop = int(h[1:].sum())  # zero bin in frozen KW may include noncontacts
    check(n <= pop and n and np.all((mask >= 1) & (mask <= 15)) and
          np.array_equal(mask, meta[:, i]) and np.array_equal(mask, meta[:, i+1]), "invalid masks/population")
    check(counts.shape == (n, 2, 18) and np.issubdtype(counts.dtype, np.integer) and
          (counts >= 0).all() and np.array_equal(counts[:, :, :16].sum(2), counts[:,:,16]) and
          (counts[:,:,17] >= counts[:,:,16]).all(), "invalid pose-count ledger")
    nc = counts[:, :, 1:16].sum(2)
    keep = (nc >= low).all(axis=1)
    n_ok = int(keep.sum())
    probs = np.zeros((n_ok, 2, 16), float)
    probs[:, :, 1:] = counts[keep, :, 1:16] / nc[keep, :, None]
    p = probs.mean(axis=1)
    by = [values(probs[:, s].mean(axis=0) if n_ok else np.full(16, np.nan)) for s in range(2)]
    full = values(h / pop)
    sample_all = values(np.bincount(mask, minlength=16) / n)
    obsmat = np.eye(16)[mask[keep]]
    obs = values(obsmat.mean(0) if n_ok else np.full(16, np.nan))
    ref = values(p.mean(0) if n_ok else np.full(16, np.nan))
    dev = {k: (None if minus(by[0][k], by[1][k]) is None else
               100 * abs(by[0][k] - by[1][k])) for k in GATED}
    sampse = {}
    if n_ok == n and n > 1:
        # Simple random sample without replacement (hash-order sample). For R use
        # separate ratio influences on each side; MC noise is not subtracted.
        def infl(x, v, k):
            if k == "R":
                return (x[:, MASK["BJ"]].sum(1) - v[k]*x[:, MASK["B"]].sum(1))/x[:, MASK["B"]].sum(1).mean()
            if k == "XmY":
                return x[:, MASK["X2"]].sum(1) - x[:, MASK["Y2"]].sum(1)
            return x[:, MASK[k]].sum(1)
        for k in QUANT:
            co = (1-n/pop)**.5 * 100 / n**.5
            ri = infl(p, ref, k) if ref[k] is not None else None
            oi = infl(obsmat, obs, k) if obs[k] is not None else None
            sampse[k] = {
                "full_minus_ref": None if ri is None else float(co*ri.std(ddof=1)),
                "matched_minus_ref": None if oi is None or ri is None else float(co*(oi-ri).std(ddof=1))}
    low_ids = [dict(t_ps=int(r[2]) if spec=="kw" else 10000+100*int(r[1]),
                    x=int(r[i-2]), y=int(r[i-1]), mask=int(r[i]),
                    valid_contact_poses_per_stream=nc[j].tolist())
               for j,r in enumerate(meta) if not keep[j]]
    gaps={k: (None if minus(full[k],obs[k]) is None else 100*(full[k]-obs[k])) for k in QUANT}
    for k in QUANT:
        if obs[k] is not None and ref[k] is not None and full[k] is not None:
            check(abs((full[k]-ref[k])-(obs[k]-ref[k])-(full[k]-obs[k]))<1e-12,
                  "residual difference does not equal full minus matched observed")
    return dict(n_drawn=n, n_kept=n_ok, low=n-n_ok, low_ids=low_ids, n_contact_pool=pop,
                observed_hard_core_rejections=int((meta[:, i+3] < .8).sum()),
                contact_poses_min_by_stream=nc.min(axis=0).tolist(),
                real_bridges_drawn=int(MASK["B"][mask].sum()),
                real_bridges_retained=int(MASK["B"][mask[keep]].sum()),
                reference_bridge_weight=float(p[:, MASK["B"]].sum()),
                each_stream=by, mc_diff_pp=dev,
                mc_gate={k: (dev[k] is not None and dev[k] <= threshold[k]) for k in GATED},
                sample_se_pp_no_low=sampse, full=full, samp_before_support=sample_all,
                full_minus_samp_pp=gaps, samp=obs, ref=ref)


def get(cell, q, src):
    if src in ("full", "samp", "ref"):
        return cell[src][q]
    a, b = src.split("-")
    return minus(cell[a][q], cell[b][q])


def extract(table, c, aa, p, w, q, src):
    cells = [table[c, arm, p, w] for arm in aa]
    v = [get(cell,q,src) for cell in cells]
    v = v[0] if len(v) == 1 else minus(v[0],v[1])
    supp = not any(cell["low"] for cell in cells)
    gate = not q in GATED or not any(not cell["mc_gate"][q] for cell in cells)
    return (100*v if v is not None else None), supp, gate


def group_data(rows, src):
    # A low-support parent is NOT dropped to report a different "full population".
    blocked = "MIXED_SUPPORT_NO_FULL_TARGET" if src == "full-ref" and any(not x[1] for x in rows.values()) else None
    usable = {k:x[0] for k,x in rows.items() if x[0] is not None}
    if len(usable)<6 and src=="full-ref" and not blocked: blocked="INCOMPLETE_NO_FULL_TARGET"
    if len(usable)<5: blocked=blocked or "SUPPORT_LT5"
    if src=="full-ref" and blocked: usable_summary={}
    else: usable_summary=usable
    desc = blocked or ("DESCRIPTIVE_5_PARENTS" if len(usable)<6 else "SIX_PARENTS")
    if not blocked and src in ("samp","ref","samp-ref","full-samp") and any(not x[1] for x in rows.values()):
        desc += "_RETAINED_SUPPORT"
    if src in ("ref","full-ref","samp-ref") and any(not x[2] for x in rows.values()):
        desc += "_MC_PRECISION_NOT_MET"
    return desc,usable_summary,sorted(set(PARENTS)-set(usable))


def interval(v):
    if len(v)<5: return None
    a=np.asarray(list(v.values()),float)
    mean=float(a.mean()); se=float(a.std(ddof=1)/len(a)**.5)
    h=se*stats.t.ppf(.975,len(a)-1)
    return [mean,float(mean-h),float(mean+h)]


def welch(a,b):
    if min(len(a),len(b))<5: return None
    a,b=(np.asarray(list(x.values()),float) for x in (a,b))
    v,u=a.var(ddof=1)/len(a),b.var(ddof=1)/len(b)
    mean=float(a.mean()-b.mean())
    h=0. if v+u==0 else (v+u)**.5*stats.t.ppf(.975,(v+u)**2/(v*v/(len(a)-1)+u*u/(len(b)-1)))
    return [mean,float(mean-h),float(mean+h)]


def summaries(table,arms):
    expected=set(product(CFGS,arms,PARENTS,WINDOWS))
    check(set(table)==expected,"incomplete arm / parent / window rectangle")
    data={}
    for w in WINDOWS:
        for aa in ((arms[0],),(arms[1],),tuple(arms)):
            name="-".join(aa)
            for q in QUANT:
                for src in SOURCES:
                    groups=[]
                    for c in CFGS:
                        rows={p:extract(table,c,aa,p,w,q,src) for p in PARENTS}
                        status,g,missing=group_data(rows,src)
                        val=interval(g)
                        groups.append((status,g))
                        data["|".join((w,c,name,q,src))] = dict(status=status, mean_ci=val,
                            n_estimable=6-len(missing),missing_ids=missing,
                            positive=(sum(x>0 for x in g.values()) if val is not None else None),
                            parents_pp=({p:x[0] for p,x in rows.items()} if not status.startswith(("MIXED","INCOMPLETE")) else None))
                    (sc,gc),(sf,gf)=groups
                    data["|".join((w,"F-C",name,q,src))]=dict(
                        status=[sc,sf], mean_ci=welch(gf,gc), n_used_AAF_AAC=[len(gf),len(gc)])
    return data


def collect_kw(core,prm,path):
    frozen=json.loads((core.FROZEN/"FROZEN_BATCH_READOUT.json").read_bytes())["integer_windows"]
    cells={}
    for run in core.runs():
        for wi,w in enumerate(WINDOWS):
            names=sorted(Path(path).glob(f"{run['rid']}__w{wi}__r*.npz"))
            a,b=[],[]
            for f in names:
                with np.load(f,allow_pickle=False) as z:
                    a.append(z["meta"]);b.append(z["counts"])
            m=np.concatenate(a);c=np.concatenate(b)
            n=prm["records_per_run_window"]
            check(np.array_equal(np.sort(m[:,1]),np.arange(n)) and np.all(m[:,0]==wi),"KW record ranks")
            cell=onecell(m,c,frozen[run["key"]][w]["0.60"]["hist"],"kw",prm["low_support_min"],prm["gate_points"])
            cells[run["cfg"],run["arm"],run["parent"],w]=cell
    return cells


def collect_wf(core,prm):
    old=json.loads(core.PAIR1_PER_RUN.read_bytes())["runs"];cells={}
    for f in sorted((core.PAIR1/"records").glob("*.npz")):
        g=re.fullmatch(r"ciaa__X24Y08__(AA_[CF])__(NEAR|FAR)__([AB])__p([123])",f.stem)
        check(g is not None,"WF run name")
        cfg,arm,b,k=g.groups()
        with np.load(f,allow_pickle=False) as z: m,c=z["meta"],z["counts"]
        check(len(m)==500 and np.isin(m[:,0],[0,1]).all(),"WF two windows")
        for wi,w in enumerate(WINDOWS):
            row=old[f.stem]["windows"][("main","main_shift300")[wi]]
            n=int(row["D"]["X>Y"]);v=row["q"]["X>Y"]
            spans={"FOCAL2":5, "PARTNER2":3,"E3":7,"E4":15,"SAME":6,"CROSS":9,"E1":1}
            # Only these seven grouped counts are needed; picking one member mask
            # to represent a class here does not infer an aromatic ring identity.
            check(set(v)==set(spans), "WF category names")
            h=np.zeros(16,dtype=int)
            for label,share in v.items():
                val=share*n
                check(abs(round(val)-val)<1e-5,"WF source not an integer count")
                h[spans[label]]=round(val)
            check(h.sum()==n,"WF full count")
            sel=m[:,0]==wi
            check(sel.sum()==250,"WF draw not 250")
            cells[cfg,arm.lower(),b+k,w]=onecell(m[sel],c[sel],h,"wf",prm["low_support_min"],prm["gate_points"])
    return cells


def generate(core,prm,records_dir):
    result=dict(schema="conditional_orientation_reference_v1",units_cells="proportions unless marked pp",
                units_summaries="percentage points",pair1_scope="historical secondary only; no cross-pair ranking",
                primary_source="full-ref only with six complete parents, no sampled low support; assess MC gate",
                summaries={},arm_parent_windows={},precision={})
    pieces=[("pair2",collect_kw(core,prm,records_dir),("short","mid"))]
    if prm["pair1_saved_records"]: pieces.append(("pair1",collect_wf(core,prm),("near","far")))
    lines=["Reference diagnostic (not equivalence). Individual 95% t or Welch intervals; no frame replication.",
           "Arms or changes: full observed / retained sampled observed / randomized reference; all summaries in pp.",
           "full-samp: record selection/retention difference; full-ref not inferred for mixed support.",
           "Five-parent estimates and retained support: descriptive only; an unmet numeric gate precludes scientific interpretation.",
           "pair1 is historical, exploratory and not authorized for manuscript use by this run."]
    for label,cells,arms in pieces:
        res=summaries(cells,arms)
        result["arm_parent_windows"][label]={"|".join(k):v for k,v in sorted(cells.items())}
        result["summaries"][label]=res
        gate={}
        for q in GATED:
            fail=["|".join(k) for k,v in cells.items() if not v["mc_gate"][q]]
            vals=[v["mc_diff_pp"][q] for v in cells.values() if v["mc_diff_pp"][q] is not None]
            gate[q]=dict(passed=not fail,failed=sorted(fail),max_finite_pp=max(vals,default=None))
        result["precision"][label]=gate
        lines.append(label+" numerical precision by metric: "+json.dumps(gate,sort_keys=True))
        for key,rec in res.items():
            val=rec["mean_ci"]
            fmt="NA" if val is None else f"{val[0]:+.3f} [{val[1]:+.3f}, {val[2]:+.3f}]"
            lines.append(f"{label}|{key}   {fmt}   {rec['status']}")
    json.dumps(result,allow_nan=False)
    return "\n".join(lines)+"\n",result
