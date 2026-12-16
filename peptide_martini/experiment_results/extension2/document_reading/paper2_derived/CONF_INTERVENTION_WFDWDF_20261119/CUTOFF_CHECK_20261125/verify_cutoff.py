#!/usr/bin/env python3
"""Independent acceptance of a complete cutoff replay; read only, JSON to stdout."""
import argparse
import hashlib
import itertools
import json
import math
import statistics
import sys
from pathlib import Path

CI = Path(__file__).resolve().parents[1]
START = [f"{b}__p{p}" for b in "AB" for p in (1, 2, 3)]
WINDOW = ["main", "main_shift300"]
CUT = ["0.55", "0.60", "0.65"]
CFG = ["AA_C", "AA_F"]
CLASS = ["E1", "FOCAL2", "PARTNER2", "SAME", "CROSS", "E3", "E4"]
F, S = 2891, 24 * 8


def require(condition, what):
    if not condition:
        raise ValueError(what)


def same(x, y):
    return type(x) in (int, float) and math.isfinite(x) and abs(x-y) <= 1e-12


def decoded(m):
    edges = [(i, j) for i, j in itertools.product(range(2), repeat=2)
             if m & (1 << (2*i+j))]
    n = len(edges)
    if n != 2:
        return "E"+str(n)
    if len({i for i,j in edges}) == 1:
        return "PARTNER2"
    if len({j for i,j in edges}) == 1:
        return "FOCAL2"
    return "SAME" if all(i == j for i,j in edges) else "CROSS"


def load(p, digest=None):
    data=p.read_bytes()
    if digest is not None:
        require(hashlib.sha256(data).hexdigest() == digest, f"changed reference: {p.name}")
    def distinct(pairs):
        obj=dict(pairs)
        require(len(obj)==len(pairs), "duplicate JSON key")
        return obj
    return json.loads(data, object_pairs_hook=distinct)


def upper_sets():
    # For a fixed pair/time a mask may only acquire edges. Every upward-closed
    # event on the 16 masks must therefore have nondecreasing integer counts.
    supers = [sum(1 << j for j in range(16) if (j & m)==m) for m in range(16)]
    states={0}
    for above in supers:
        states |= {s | above for s in states}
    require(len(states)==168, "upward-event enumeration")
    return [tuple(m for m in range(16) if s & (1<<m)) for s in states if 0<s<65535]


EVENTS = upper_sets()


def nested(hs, label):
    for ev in EVENTS:
        lo, mid, hi = [sum(h[m] for m in ev) for h in hs]
        require(lo<=mid<=hi, f"{label}: impossible nested mask marginals for {ev}")


def measures(cell, label):
    h=cell["hist16"]
    require(len(h)==16 and all(type(i) is int and i>=0 for i in h), label+": count type")
    D=sum(h[1:])
    require(type(cell["possible_pair_frames"]) is int and sum(h)==cell["possible_pair_frames"]==F*S,
            label+": opportunities")
    require(type(cell["contact_pairs"]) is int and D==cell["contact_pairs"] and D>0,label+": denominator")
    cls={k:sum(h[m] for m in range(1,16) if decoded(m)==k) for k in CLASS}
    require(all(type(n) is int for n in cell["classes"].values()) and cell["classes"]==cls,label+": classes")
    delta=(cls["PARTNER2"]-cls["FOCAL2"])/D
    M=sum(cls[k] for k in ("E3","E4","CROSS","SAME"))/D
    require(same(cell["M"],M) and same(cell["delta"],delta),label+": metrics")
    return cls,D,{"M":M,"delta":delta}


def verify(payload):
    both=load(CI/"JOINT_LAYOUT_AUDIT_20261125/RECOUNT.json",
              "23015e8490f5b68f317320dbaaf62544a9cc8cb0c8c857bc82e9143ede6350e4")
    reg=load(CI/"readout/READ_20261124/direction/PER_RUN.json",
             "9ec834778ef241b5d919ecca9c7207dfacfa5f4ef53112a729a743795551d67c")["runs"]
    require(both["class_order"]==CLASS, "recount class order")
    require(payload["cutoffs_nm"]==[.55,.60,.65] and payload["starts"]==START, "analysis grid")
    expected={f"ciaa__X24Y08__{c}__{arm}__{s}":(c,arm,s)
              for c,arm,s in itertools.product(CFG,["NEAR","FAR"],START)}
    data=payload["runs"]; observed={}
    require(expected.keys()==data.keys()==reg.keys(), "require all and only 24 expected trajectories")
    for rid,(c,arm,s) in expected.items():
        r=reg[rid]; a=both["runs"][rid]
        b,pk=s.split("__p")
        require((c.replace("_","-"),arm.lower(),b,int(pk))==
                (r["configuration"],r["arm"],r["batch"],r["packing"]),rid+": identity")
        require((a["sha256"],a["parent"],a["rid"])==(r["sites_sha256"],r["parent_run_id"],rid),rid+": binding")
        require(set(data[rid])==set(WINDOW),rid+": windows")
        for w in WINDOW:
            cells=data[rid][w]; rr=r["windows"][w]; op=rr["opportunity"]["X>Y"]
            require(set(cells)==set(CUT),rid+": cutoffs")
            require(op["times"]==F and op["possible_ordered_pairs"]==S,rid+": original time/pair grid")
            nested([cells[k]["hist16"] for k in CUT],rid+"/"+w)
            for k in CUT:
                cls,D,values=measures(cells[k],"/".join([rid,w,k]))
                observed[c,arm,s,w,k]=values
                if k=="0.60":
                    require(D==op["contact_records"]==rr["D"]["X>Y"] and
                            a["windows"][w]["full"]==[cls[i] for i in CLASS] and
                            same(rr["delta_prime"],values["delta"]) and
                            all(same(rr["q"]["X>Y"][i],cls[i]/D) for i in CLASS),rid+": 0.60 parity")
    summary={}; exported=payload["responses"]
    require(set(exported)==set(WINDOW),"response windows")
    for w in WINDOW:
        summary[w]={}
        require(set(exported[w])==set(CUT),"response cutoffs")
        for k in CUT:
            z=exported[w][k]; entry={}; fmc={}
            require(set(z)==set(CFG+["F_minus_C_response"]), "response configurations")
            for c in CFG:
                entry[c]={}
                require(set(z[c])=={"M","delta"}, "response metrics")
                for m in ("M","delta"):
                    x=[observed[c,"NEAR",s,w,k][m]-observed[c,"FAR",s,w,k][m] for s in START]
                    avg=statistics.mean(x)
                    raw=z[c][m]["near_minus_far_by_start"]
                    require(len(raw)==len(x) and all(same(u,v) for u,v in zip(raw,x))
                            and same(z[c][m]["mean"],avg), "/".join([w,k,c,m])+": paired contrast")
                    entry[c][m]={"mean":avg,"by_start":x}
            for m in ("M","delta"):
                fmc[m]=entry["AA_F"][m]["mean"]-entry["AA_C"][m]["mean"]
                require(same(z["F_minus_C_response"][m],fmc[m]),"/".join([w,k,m])+": F minus C")
            entry["F_minus_C_response"]=fmc;summary[w][k]=entry
    return {"status":"PASS","coverage":"24 runs x 2 windows x 3 cutoffs; 192 unlike pairs x 2891 frames per run-window",
            "mask_nesting":"All 166 nontrivial upward-closed events checked on marginal histograms. Individual frame-time keys cannot be reconstructed from histograms; these are checked during trajectory replay.",
            "starts":START,"paired_responses":summary}


def self_test():
    h=[0]*16; h[0]=F*S-1; h[1]=1
    j=h.copy();j[1]=0;j[3]=1
    nested([h,j,j],"positive")
    # Same contact count and greater edge count, but missing original edge.
    t=h.copy(); t[1]=0; t[6]=1
    try:
        nested([h,t,t],"negative")
    except ValueError: pass
    else: raise ValueError("bad mask nesting accepted")
    result={"cutoffs_nm":[.55,.60,.65],"starts":START,"runs":{}}
    try:
        verify(result)
    except ValueError as err:
        require("24 expected" in str(err),"negative control did not exercise completeness gate")
    else: raise ValueError("partial input accepted")
    return {"status":"PASS","self_test":"accept nested histograms; reject impossible mask nesting and incomplete result"}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary",nargs="?",type=Path,default=Path(__file__).with_name("cutoff_summary.json"))
    p.add_argument("--output",type=Path,help="write verified JSON to a new file, never replace an existing file")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    try:
        result=self_test() if a.self_test else verify(load(a.summary))
        if not a.self_test:
            result["input_sha256"]=hashlib.sha256(a.summary.read_bytes()).hexdigest()
        out=json.dumps(result,allow_nan=False,indent=2)
        if a.output:
            with a.output.open("x",encoding="utf-8") as f:
                f.write(out+"\n")
            print(f"PASS: {a.output}")
        else:
            print(out)
    except (ValueError,TypeError,KeyError,IndexError,OSError) as e:
        sys.exit("NOT ACCEPTED: "+str(e))
