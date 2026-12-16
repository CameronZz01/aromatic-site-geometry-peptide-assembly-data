"""BLINDED DEVELOPMENT — aggregate integer counts only; no trajectory/file I/O.

Descriptive companion to frozen KW sections 8.1–8.3 and the topology supplement.
X=KWW (W2,W3); Y=WKW (W1,W3); mask bit index = 2*x+y. A mask is a
single pair-time, not an event or an independent start. A shared-block arm is
not the other arm. A caller must validate provenance, opportunities, per-parent
identity and joint release BEFORE handing data to any production implementation.
This candidate issues no labels. No geometry, crowding, time-block or alternate
cutoff readout can be inferred from these aggregate counts.
"""
from fractions import Fraction as F
from math import log, sqrt
from numbers import Integral
from statistics import mean, variance
from scipy.stats import t

CONFIGS = ("AA_F", "AA_C")
PARENTS = ("A1", "A2", "A3", "B1", "B2", "B3")
ARMS = ("short", "mid")
WINDOWS = ("main", "main_shift300")
EXPECTED = {(c,p,a,w) for c in CONFIGS for p in PARENTS for a in ARMS for w in WINDOWS}
CELLS = ("cell00", "cell10", "cell01", "cell11")
OBJS = ("M", "X2", "Y2", "single", "SDX", "SDY", "NB", "E3", "E4")


def ratio(n, d):
    return F(n,d) if d else None


def transpose(h):
    # Bit indices 1 and 2 exchange; others unchanged. The remapping is involutive.
    return tuple(h[(m & 9) | ((m & 2) << 1) | ((m & 4) >> 1)] for m in range(16))


def _role(h):
    sd0, sd1 = h[5], h[10]
    tr0, tr1, e4 = h[7]+h[13], h[11]+h[14], h[15]
    bridge = sd0+sd1+tr0+tr1+e4
    e0, e1 = sd0+tr0+e4, sd1+tr1+e4
    return {"SD0":sd0, "SD1":sd1, "E3_0":tr0, "E3_1":tr1, "E4_both":e4,
            "bridge":bridge, "event0":e0, "event1":e1, "events":e0+e1}


def arm_values(hist):
    """Return raw denominators/counts and exact arithmetic values (except log OR)."""
    h = tuple(hist)
    if len(h)!=16 or any(not isinstance(i,Integral) or isinstance(i,bool) or i<0 for i in h):
        raise ValueError("need exactly 16 nonnegative integer counts")
    h=tuple(map(int,h))
    n=sum(h[1:]); o=n+h[0]
    s=sum(h[i] for i in (1,2,4,8)); sx=h[5]+h[10]; sy=h[3]+h[12]
    nb=h[6]+h[9]; e3=sum(h[i] for i in (7,11,13,14)); e4=h[15]
    m=nb+e3+e4; x=sx+m; y=sy+m
    if s+sx+sy+m!=n:
        raise AssertionError("mask partition")
    obj=dict(M=m,X2=x,Y2=y,single=s,SDX=sx,SDY=sy,NB=nb,E3=e3,E4=e4)
    counts=dict(opportunities=o,contacts=n,no_contact=h[0],**obj,**dict(zip(CELLS,(s,sx,sy,m))))
    v={"f":ratio(n,o), "b_Y_given_X":ratio(m,x), "b_X_given_Y":ratio(m,y),
       "log_OR":(log(s)+log(m)-log(sx)-log(sy)) if all((s,m,sx,sy)) else None}
    for k in (*CELLS,*OBJS):
        v["contact/"+k]=ratio(counts[k],n)
        v["opportunity/"+k]=ratio(counts[k],o)
    for name,hh in (("Y",h),("X",transpose(h))):
        br=_role(hh); counts["bridging_"+name]=br
        v["R_"+name]=ratio(e3+e4,br["bridge"])
        for k in ("SD0","SD1","E3_0","E3_1","E4_both","bridge"):
            v[name+"/pairs/"+k]=ratio(br[k],n)
        for k in ("event0","event1"):
            v[name+"/events/"+k]=ratio(br[k],br["events"])
    return counts,v


def contact_only_values(contact_counts):
    """Legacy natural band tables omit zero-edge opportunities.

    Compute *only* the invariants of an unknown no-contact count; never expose
    f, opportunity-normalised levels or the all-opportunity decomposition.
    """
    h=tuple(contact_counts)
    _,v=arm_values((0,*h))
    return {k:x for k,x in v.items() if k!="f" and not k.startswith("opportunity/")}


def _split(s,m):
    """Exact symmetric product differences; NOT mediated or causal shares."""
    ans={}
    for obj in OBJS:
        f0,f1,q0,q1=m["f"],s["f"],m["contact/"+obj],s["contact/"+obj]
        if None in (f0,f1,q0,q1):
            freq=comp=None
        else:
            freq=(f1-f0)*(q1+q0)/2
            comp=(f1+f0)*(q1-q0)/2
            if freq+comp!=s["opportunity/"+obj]-m["opportunity/"+obj]:
                raise AssertionError("opportunity split")
        ans["split/"+obj+"/frequency"]=freq
        ans["split/"+obj+"/composition"]=comp
    # X2 inside contacts partitions as SDX+M; same for Y2 with SDY+M.
    return ans


def _per(k,x):
    # Arm levels: percent except log OR. Paired differences: pp or log OR units.
    return None if x is None else float(x if k=="log_OR" else x*100)


def _interval(values):
    v=[x for x in values if x is not None]; n=len(v)
    out={"n":n,"n_pos":sum(x>0 for x in v),"n_zero":sum(x==0 for x in v),"n_neg":sum(x<0 for x in v)}
    if n<5: return dict(out,status="INSUFFICIENT_SUPPORT",mean=None,ci95=None)
    av=mean(v); half=t.ppf(.975,n-1)*sqrt(variance(v)/n)
    return dict(out,status="DESCRIPTIVE",mean=av,ci95=[av-half,av+half],df=n-1)


def _welch(f,c):
    a=[v for v in f if v is not None]; b=[v for v in c if v is not None]
    if min(len(a),len(b))<5:
        return dict(status="INSUFFICIENT_SUPPORT",n_F=len(a),n_C=len(b),mean=None,ci95=None)
    sa,sb=variance(a)/len(a),variance(b)/len(b); av=mean(a)-mean(b)
    df=(sa+sb)**2/(sa**2/(len(a)-1)+sb**2/(len(b)-1)) if sa+sb else None
    half=t.ppf(.975,df)*sqrt(sa+sb) if df else 0.
    return dict(status="DESCRIPTIVE",n_F=len(a),n_C=len(b),mean=av,ci95=[av-half,av+half],df=df)


def describe(rows, *, source="synthetic", unavailable=None):
    """Rows keyed (cfg,parent,arm,window), h[0] genuinely zero-edge opportunities.

    Only synthetic or archived natural (true within-band opportunities) data
    allowed during development. To prevent silent omission, every absent row
    needs its own explicit unavailability reason. No five-parent primary labels.
    """
    if source not in ("synthetic","archived_natural"):
        raise ValueError("not a production entry point")
    return _describe(rows,source=source,unavailable=unavailable)


def _describe(rows, *, source, unavailable=None):
    # Pure arithmetic. The separately validated complete-batch report adapter
    # is responsible for production authorization and input identity.
    unavailable={} if unavailable is None else unavailable
    if (set(rows)|set(unavailable)!=EXPECTED or set(rows)&set(unavailable) or
            any(not isinstance(r,str) or not r.strip() for r in unavailable.values())):
        raise ValueError("require the exact full batch, with explicit reasons for absent cells")
    keys=tuple(arm_values([1]*16)[1])
    split_keys=tuple(_split(arm_values([1]*16)[1],arm_values([1]*16)[1]))
    out={"units":"arm levels %, paired and Welch differences pp; log_OR always log-odds units",
         "source":source,"status":"CANDIDATE_DESCRIPTIVE_ONLY","windows":{}}
    for w in WINDOWS:
        gb={}; out["windows"][w]=gb
        for c in CONFIGS:
            group={"parents":{},"metrics":{}}; gb[c]=group
            for p in PARENTS:
                pp={"arms":{},"paired":{},"reasons":{}};group["parents"][p]=pp; raw={}
                for a in ARMS:
                    addr=(c,p,a,w)
                    if addr in rows:
                        cnt,v=arm_values(rows[addr])
                        reason="natural band has <100 contacts" if source=="archived_natural" and cnt["contacts"]<100 else None
                    else: cnt=v=None; reason=unavailable[addr]
                    if reason: v=None; pp["reasons"][a]=reason
                    raw[a]=v
                    pp["arms"][a]={"counts":cnt,"metrics":{k:_per(k,v[k]) if v is not None else None for k in keys}}
                for k in keys:
                    s,m=(raw[a][k] if raw[a] is not None else None for a in ARMS)
                    pp["paired"][k]=_per(k,s-m) if s is not None and m is not None else None
                spl=_split(raw["short"],raw["mid"]) if all(x is not None for x in raw.values()) else {}
                pp["paired"].update({k:_per(k,spl.get(k)) for k in split_keys})
            for k in (*keys,*split_keys):
                pp=group["parents"]; vals={p:pp[p]["paired"][k] for p in PARENTS}
                missing={}
                for p,v in vals.items():
                    if v is None:
                        for a in ARMS:
                            row=pp[p]["arms"][a]["metrics"]
                            reason=pp[p]["reasons"].get(a)
                            if not reason and k in split_keys:
                                obj=k.split("/")[1]
                                if row["f"] is None or row["contact/"+obj] is None:
                                    reason="missing contact or all-opportunity denominator for split"
                            elif not reason and row[k] is None:
                                reason="zero contingency cell" if k=="log_OR" else "zero denominator"
                            if reason: missing.setdefault(p,{})[a]=reason
                group["metrics"][k]={"paired":_interval(vals.values()),"missing":missing}
                if k in keys:
                    for a in ARMS:
                        group["metrics"][k][a]=_interval(pp[p]["arms"][a]["metrics"][k] for p in PARENTS)
        gb["F_minus_C"]={k:_welch([gb["AA_F"]["parents"][p]["paired"][k] for p in PARENTS],
                                 [gb["AA_C"]["parents"][p]["paired"][k] for p in PARENTS])
                         for k in (*keys,*split_keys)}
        gb["F_minus_C_levels"]={a:{k:_welch(
            [gb["AA_F"]["parents"][p]["arms"][a]["metrics"][k] for p in PARENTS],
            [gb["AA_C"]["parents"][p]["arms"][a]["metrics"][k] for p in PARENTS])
            for k in keys} for a in ARMS}
    return out
