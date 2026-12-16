"""Independent post-publication KW count/statistics verification, not an XTC reader.

Accepts exactly the atomic full-batch output, its preread audit and the pinned
production technical closeout. No import of any readout/statistical project
module. Does not claim an independent frame decode or grant scientific release.
"""
import argparse
import hashlib
import itertools
import json
import math
import re
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.stats import t, ttest_ind

TECH_SHA="d81743b126d015b91ccbda68170683be6d6f4284eb16c70329a24f89ff2da7df"
LOCK_SHA="54b3709d0542c30de4a01a4cf6ad493023213e2e950f11f1cff24802f1c46e4c"
AUDIT_SHA="d024bd191019d329d851d4f392e2e18518467346ab18bd454e51d356874c1b17"
CONFIG=("AA_C","AA_F")
PARENT=("A1","A2","A3","B1","B2","B3")
ARM=("short","mid")
SLOTS=tuple(itertools.product(CONFIG,PARENT,ARM))
METRICS={"M":"contact/M","S":"opportunity/X2","R":"R_Y"}
N_OP=2891*24*8


def check(ok,msg):
    if not ok: raise ValueError(msg)


def eq(raw,expect,where):
    if expect is None:
        check(raw is None,where+": missing mismatch")
    else:
        check(type(raw) in (int,float) and math.isfinite(raw)
              and abs(raw-float(expect))<=1e-9,where+": numeric mismatch")


def arith(h):
    """Build row/column occupancy from the four individual edge bits."""
    check(isinstance(h,(list,tuple)) and len(h)==16 and all(type(i) is int and i>=0 for i in h),"invalid hist")
    o=sum(h); c=o-h[0]; j=x2=br=rnum=0
    for m,n in enumerate(h):
        E={(x,y) for x in (0,1) for y in (0,1) if m & (1<<(2*x+y))}
        both_x=len({x for x,y in E})==2; both_y=len({y for x,y in E})==2
        bridge=any({(0,y),(1,y)}<=E for y in (0,1))
        x2+=int(both_x)*n; j+=int(both_x and both_y)*n
        br+=int(bridge)*n; rnum+=int(bridge and both_y)*n
    def pct(a,b): return Fraction(100*a,b) if b else None
    return {"M":pct(j,c),"S":pct(x2,o),"R":pct(rnum,br)},(o,c,j)


def contrast(values):
    x=np.asarray([float(v) for v in values],float)
    m=float(np.mean(x)); half=float(t.isf(.025,len(x)-1)*np.std(x,ddof=1)/np.sqrt(len(x)))
    return m,m-half,m+half


def twogroup(f,c):
    a=np.asarray(f,float); b=np.asarray(c,float)
    m=float(np.mean(a)-np.mean(b))
    if np.ptp(a)==np.ptp(b)==0: return m,m,m
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        v=ttest_ind(a,b,equal_var=False).confidence_interval(.95)
    return m,float(v.low),float(v.high)


def label(what,lo,hi):
    if what=="S":
        if lo> -1 and hi<1: return "similar"
        if hi< -1 or lo>1: return "not similar"
        return "unresolved"
    margin=5.5 if what=="D" else 5.0
    if -margin<lo<=hi<margin: return "converged" if what=="D" else "within tolerance"
    if lo>0: return "apart" if what=="D" else "positive response"
    if hi<0: return "reverse"
    return "unresolved"


def verify_math(r,counts):
    """counts supplies independently pinned per-window Boolean technical denominators."""
    check(set(r["integer_windows"])=={"|".join(s) for s in SLOTS},"24 slots required")
    check(set(counts)==set(SLOTS),"24 technical slots required")
    check(set(r["windows"])=={"primary","shift"},"two output windows required")
    report={}
    for w in ("primary","shift"):
        data=r["windows"][w]; ps=data["primary_statistics"]; sec=data["secondary"]
        check(ps["status"]=="closed" and ps["cross"]["status"]=="estimated","open or unreadable batch")
        d={}; output={}
        for c,p,a in SLOTS:
            row=r["integer_windows"]["|".join((c,p,a))]
            check(set(row)=={"primary","shift"},"both integer windows required")
            v=row[w]["0.60"]; x,(o,n,j)=arith(v["hist"])
            check(o==v["opportunities"]==N_OP and v["frames"]==2891 and n==v["contacts"]==counts[c,p,a][w]
                  and j==v["joint"],"different frozen window counts")
            if w=="primary": check(n>0,"primary PASS inconsistent with zero contact")
            by=sec[c]["parents"][p]
            for k,nm in METRICS.items():
                eq(by["arms"][a]["metrics"][nm],x[k],f"{w}/{c}/{p}/{a}/{k}")
                d[c,p,a,k]=x[k]
        for k,nm in METRICS.items():
            groups={}
            for c in CONFIG:
                vals={}; ca=ps["configuration"][c]
                check(ca["status"]=="estimated","configuration not closed")
                for p in PARENT:
                    s,m=(d[c,p,a,k] for a in ARM)
                    val=s-m if s is not None and m is not None else None
                    eq(sec[c]["parents"][p]["paired"][nm],val,"paired secondary/"+k)
                    if val is not None: vals[p]=float(val)
                groups[c]=list(vals.values())
                sc=sec[c]["metrics"][nm]["paired"]
                eq(sc["n"],len(vals),"number of supported paired starts")
                if len(vals)>=5:
                    ci=contrast(vals.values())
                    check(isinstance(sc["ci95"],list) and len(sc["ci95"])==2,"malformed descriptive CI")
                    for orig,ex in zip([sc["mean"],*sc["ci95"]],ci): eq(orig,ex,"descriptive interval/"+k)
                else:
                    check(sc["mean"] is None and sc["ci95"] is None,"unsupported descriptive interval")
                if k=="R": continue
                srow=ca["delta_"+k]
                if len(vals)<6:
                    check(srow["status"]=="not estimable" and "mean" not in srow and "label" not in srow,"empty denominator on primary path")
                    continue
                check(set(srow["by_parent"])==set(PARENT),"wrong set of paired parents")
                for p in PARENT: eq(srow["by_parent"][p],vals[p],"paired primary/"+k)
                for name,vv in zip(("mean","lower","upper"),ci): eq(srow[name],vv,"within configuration/"+k)
                if k=="M" and w=="primary":
                    check(srow["label"]==label("M",*ci[1:]),"configuration label changed")
                else: check("label" not in srow,"unregistered label")
            per=sec["F_minus_C"][nm]; a=groups["AA_F"]; b=groups["AA_C"]
            eq(per["n_F"],len(a),"Welch n_F"); eq(per["n_C"],len(b),"Welch n_C")
            out={"n_F":len(a),"n_C":len(b)}
            if min(len(a),len(b))>=5:
                ci=twogroup(a,b)
                check(isinstance(per["ci95"],list) and len(per["ci95"])==2,"malformed Welch CI")
                for orig,ex in zip([per["mean"],*per["ci95"]],ci): eq(orig,ex,"descriptive Welch/"+k)
                out["F_minus_C"]=ci
            else: check(per["mean"] is None and per["ci95"] is None,"unsupported descriptive Welch")
            if k!="R":
                what="D" if k=="M" else "S"
                v=ps["cross"]["D" if k=="M" else "delta_S_gap"]
                if min(len(a),len(b))<6: check(v=={"status":"not estimable"},"insufficient six-parent support")
                else:
                    for name,x in zip(("mean","lower","upper"),ci): eq(v[name],x,"primary Welch/"+what)
                    if w=="primary":
                        check(v["label"]==label(what,*ci[1:]),"cross-configuration label")
                        out["cross_label"]=v["label"]
                        if what=="D":
                            out["D_CI_entirely_above_plus_5p5"]=ci[1]>5.5
                            out["D_CI_entirely_below_minus_5p5"]=ci[2]<-5.5
                    else: check("label" not in v,"unregistered shifted-window label")
            if k=="M" and w=="primary" and len(a)==len(b)==6:
                check([rr["value_pp"] for rr in r["D_primary_references"]]==[0,9.73,11.01],"fixed D references")
                for rr in r["D_primary_references"]:
                    check(rr["inside_interval"]==(ci[1]<=rr["value_pp"]<=ci[2]),"D reference membership")
            output[k]=out
        report[w]=output
    return report


def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p): return json.loads(p.read_bytes())


def verify_file(p):
    p=p.resolve()
    check(p.name=="FROZEN_BATCH_READOUT.json" and p.is_file(),"full published file required")
    prep=p.parent.parent
    techfile=prep/"KW_BATCH_TECHNICAL_DISPOSITION_20261202.json"
    auditfile=p.parent/"INPUT_AUDIT.json"
    check(digest(techfile)==TECH_SHA and digest(auditfile)==AUDIT_SHA,"unexpected technical report/pre-read audit")
    tdoc=read(techfile); audit=read(auditfile); doc=read(p)
    check(tdoc["D"]=="readable" and tdoc["identity"]["science_lock_sha256"]==LOCK_SHA
          and tdoc["identity"]["rule_status"] and digest(prep.parent/"locks/SCIENCE_LOCK.json")==LOCK_SHA,"lock/technical identity")
    check(doc["status"]=="FROZEN_FULL_BATCH_READOUT_AWAITING_SCIENTIFIC_ACCEPTANCE"
          and doc["source"]=="verified_production_batch","not a complete production run")
    pr=doc["provenance"]
    check(pr["technical_summary_sha"]==audit["technical_summary_sha"]==TECH_SHA and
          pr["science_lock_sha"]==audit["science_lock_sha"]==LOCK_SHA and
          pr["input_audit_sha256"]==digest(auditfile) and
          audit["status"]=="ALL_24_STREAMS_BYTE_VERIFIED" and audit["scientific_layouts_read"] is False,"audit binding")
    names=set("run_kw_frozen_batch.py batch_stream_binding_candidate.py xtc_grid_candidate.py frame_layout_candidate.py window_counts_candidate.py layout_counts_candidate.py joined_report_candidate.py paired_stats_candidate.py secondary_report_candidate.py crowding_candidate.py".split())
    check(set(audit["program_sha256"])==names and pr["program_sha256"]==audit["program_sha256"] and
          all(digest(prep/"verified_batch_runtime"/n)==audit["program_sha256"][n] for n in names),"reader fingerprint mismatch")
    inmap=tdoc["inputs"]; counts={}; runs=set()
    check(len(inmap)==12 and len(audit["input_streams"])==24,"incomplete provenance")
    for c in CONFIG:
        check(tdoc[c]["status"]=="MET" and tdoc[c]["runs_passing"]==tdoc[c]["runs_reported"]==12,"incomplete technical acceptance")
        for parent in PARENT:
            cap=c+"__"+parent[0]+"__p"+parent[1]
            path=prep.parent/"results"/("ACCEPTANCE_"+cap+".json"); h=digest(path); rec=read(path)
            check(inmap[str(path)]==h and rec["capsule"]==cap and rec["mode"]=="production","bad capsule provenance")
            for a in ARM:
                x=rec["arms"][a]; rid=f"kwci__K24W08__{c}__{a.upper()}__{parent[0]}__p{parent[1]}"; runs.add(rid)
                src=audit["input_streams"][rid]
                check(src["run_id"]==rid and src["receipt_sha"]==h and src["archive_sha"]==rec["collection"]["tar_sha256"]
                      and src["tpr_sha"]==x["tpr_sha256"]["planned"]==x["tpr_sha256"]["local"]==x["tpr_sha256"]["remote_listing"]
                      and re.fullmatch("[a-f0-9]{64}",src["xtc_sha"])
                      and x["technical"]==x["geometry"]=="PASS","arm mismatch")
                for w in ("primary","shift"):
                    check(doc["windows"][w]["technical_references"][c][parent]["receipt_sha"]==h,"readout points to another receipt")
                counts[c,parent,a]={w:x["windows"][w]["contact_pair_times"]["n"] for w in ("primary","shift")}
    check(runs==set(audit["input_streams"]),"wrong input roster")
    return dict(status="INDEPENDENT_AGGREGATE_RECOUNT_PASS",scope="M, S, R/arm/paired/t/Welch/primary labels; no independent coordinate decode",
                readout_sha256=digest(p),technical_sha256=TECH_SHA,input_audit_sha256=digest(auditfile),
                verifier_sha256=digest(Path(__file__)),arms=24,arm_windows=48,summary=verify_math(doc,counts))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report",type=Path); parser.add_argument("--out",type=Path)
    a=parser.parse_args(); result=verify_file(a.report); text=json.dumps(result,indent=2,allow_nan=False,ensure_ascii=False)
    if a.out:
        with a.out.open("x") as h: h.write(text+"\n")
    print(text)
