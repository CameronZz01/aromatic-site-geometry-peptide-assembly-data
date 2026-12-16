"""Join frozen KW summaries on already-aggregated windows; synthetic ONLY.

No coordinate, layout-file, receipt-file, release or production entry. Source
identities in the supplied metadata are references to separately verified
technical outputs (or test fixtures); a SHA/pointer is not itself a signature.
"""
from fractions import Fraction
from math import isclose
from numbers import Integral
import re
import paired_stats_candidate as paired
import secondary_report_candidate as secondary
import crowding_candidate as crowd
import layout_counts_candidate as kernel

G=paired.CONFIGS; P=paired.PARENTS; ARMS=paired.ARMS; SLOTS=paired.EXPECTED
WINDOWS={"primary":"main","shift":"main_shift300"}
CUTS=("0.55","0.60","0.65")
JOINT=(6,7,9,11,13,14,15)
NFRAMES=2891
BLOCKS=(482,482,482,482,482,481)
FIXED={"primary":{"AA_F":(0,10.65,14.09,15.77),"AA_C":(0,-.37,4.35,10.92)},
       "shift":{"AA_F":(0,7.31,14.43,14.71),"AA_C":(0,.70,4.24,9.21)}}


def req(test, reason):
    if not test:
        raise ValueError(reason)


def keys(v,want,where):
    req(set(v)==set(want),"wrong/missing keys: "+where)


def ni(i):
    req(isinstance(i,Integral) and not isinstance(i,bool) and i>=0,"invalid integer count")
    return int(i)


def agree(x,y):
    if x is None or y is None:
        req(x is None and y is None,"missing/estimable disagreement")
    else:
        req(isclose(x,y,abs_tol=1e-10,rel_tol=0),"duplicate measurements disagree")


def validate_arm(cuts,bns,total):
    keys(cuts,CUTS,"cutoffs")
    prev=(0,0)
    for cut in CUTS:
        row=cuts[cut]
        fields=("frames","opportunities","contacts","joint")
        keys(row,(*fields,"hist","crowd_hist","block_hist") if cut=="0.60" else fields,"window leaf")
        f,o,n,m=(ni(row[x]) for x in fields)
        req(f==NFRAMES and o==192*f and o>=n>=m and prev[0]<=n and prev[1]<=m,"frame/denominator/cutoff nesting")
        prev=n,m
    x=cuts["0.60"]
    h=tuple(map(ni,x["hist"]))
    block=[tuple(map(ni,row)) for row in x["block_hist"]]
    cr=[tuple(map(ni,row)) for row in x["crowd_hist"]]
    req(len(h)==16 and len(block)==6 and len(cr)==13 and
        all(len(row)==16 for row in [*block,*cr]),"malformed histogram")
    req(all(sum(row)==192*n for row,n in zip(block,BLOCKS)) and
        all(x[0]==0 for x in cr),"block opportunities or crowd bin zero")
    req(all(sum(row[i] for row in block)==h[i] for i in range(16)) and
        all(sum(row[i] for row in cr)==h[i] for i in range(1,16)),"block/crowd mask conservation")
    req(len(bns)==6 and tuple(map(ni,bns))==tuple(sum(r[1:]) for r in block) and
        ni(total)==sum(bns)==x["contacts"]==sum(h[1:]) and
        x["joint"]==sum(h[i] for i in JOINT),"frozen boolean totals or joint masks")
    q=kernel.measure(h,sum(h));cn,v=secondary.arm_values(h)
    for a,b in ((q["M"],v["contact/M"]),(q["R"],v["R_Y"]),(q["b"],v["b_Y_given_X"]),
                (q["S"],v["opportunity/X2"]),(q["fM"],v["opportunity/M"])):
        agree(a,b)
    return h, paired.Counts(sum(h),sum(h[1:]),cn["X2"],cn["M"]),q


def pct(row,key,den):
    return Fraction(100*row[key],row[den]) if row[den] else None


def compare(levels):
    """Paired descriptive means and Welch difference; never issue a label."""
    out={}
    for cfg in G:
        per={}
        for p in P:
            s,m=(levels[cfg,p,a] for a in ARMS)
            per[p]=float(s-m) if s is not None and m is not None else None
        eligible=[v for v in per.values() if v is not None]
        out[cfg]=dict(n=len(eligible),by_parent=per,
                      ci=paired.paired_ci(eligible) if len(eligible)==6 else None)
    xs=[[out[c]["by_parent"][p] for p in P] for c in ("AA_F","AA_C")]
    out["F_minus_C"]=paired.welch_ci(*xs) if all(None not in v for v in xs) else None
    return out


def build_report(rows,metadata,*,source="synthetic"):
    """rows[(cfg,parent,arm)][primary|shift][cut] from Window.finish().

    metadata: same slot keys, cfg/parent/arm, receipt_sha, primary_contacts,
    shifted_contacts, blocks_contacts=(primary6,shift6), as in the immutable
    candidate batch handoff. Never call with real production rows while blind.
    Returned JSON uses percentages for arm levels and pp for differences.
    """
    req(source=="synthetic","candidate, not a production read/release entry")
    return _report(rows,metadata,source=source)


def build_verified_batch_report(rows,plan):
    from batch_stream_binding_candidate import _SealedRoster
    seal=plan.get("_seal")
    req(isinstance(seal,_SealedRoster) and plan.get("streams") is seal.rows
        and plan["status"]=="CANDIDATE_METADATA_ONLY_NOT_SCIENCE_RELEASE",
        "complete independently verified technical roster required")
    meta={(x["cfg"],x["parent"],x["arm"]):x for x in seal.rows.values()}
    return _report(rows,meta,source="verified_production_batch")


def _report(rows,metadata,*,source):
    keys(rows,SLOTS,"24-arm batch");keys(metadata,SLOTS,"technical metadata")
    hists={}; stats={w:{} for w in WINDOWS}; qvalues={}; by_cfg={}; seen={}
    for slot in sorted(SLOTS):
        cfg,p,a=slot;t=metadata[slot]
        req((t["cfg"],t["parent"],t["arm"])==slot,"technical identity mismatch")
        digest=t["receipt_sha"]
        req(isinstance(digest,str) and re.fullmatch(r"[a-f0-9]{64}",digest),"receipt hash")
        req(seen.setdefault((cfg,p),digest)==digest,"two receipt hashes for parent")
        keys(rows[slot],WINDOWS,"registered windows");req(len(t["blocks_contacts"])==2,"block receipts")
        for iw,(w,sw) in enumerate(WINDOWS.items()):
            cuts=rows[slot][w]
            h,n,q=validate_arm(cuts,t["blocks_contacts"][iw],t[("primary_contacts","shifted_contacts")[iw]])
            hists[(*slot,sw)]=h; stats[w][slot]=n;qvalues[slot,w]=q
        by_cfg.setdefault(cfg,{})[p]=digest
    req(len(set(seen.values()))==12,"receipt identity reused between parents")
    sec=secondary._describe(hists,source=source)
    windows={}
    disp={slot:"PASS" for slot in SLOTS} # already guarded and external; synthetic only
    for w,sw in WINDOWS.items():
        eff=paired.evaluate(disp,stats[w],window=w)
        req(eff["status"]=="closed","not a complete statistical batch")
        tree={cfg:{p:{a:rows[cfg,p,a][w]["0.60"] for a in ARMS} for p in P} for cfg in G}
        ck=crowd.evaluate_crowding(tree);st=sec["windows"][sw]
        for cfg in G:
            group=st[cfg]
            for p in P:
                pp=group["parents"][p]
                for a in ARMS:
                    q=qvalues[(cfg,p,a),w];v=pp["arms"][a]["metrics"]
                    for name,k in (("contact/M","M"),("R_Y","R"),("b_Y_given_X","b"),("opportunity/X2","S")):
                        agree(v[name],100*q[k] if q[k] is not None else None)
                for m,k in (("contact/M","delta_M"),("opportunity/X2","delta_S")):
                    if k in eff["configuration"][cfg]:
                        es=eff["configuration"][cfg][k]
                        if "by_parent" in es:
                            agree(pp["paired"][m],es["by_parent"][p])
                for sk,k in (("R_Y","R"),("b_Y_given_X","b")):
                    s,m=(qvalues[(cfg,p,a),w][k] for a in ARMS)
                    agree(pp["paired"][sk],None if s is None or m is None else 100*(s-m))
                agree(pp["paired"]["contact/M"],ck["configurations"][cfg]["columns"]["full_pool"]["parent_deltas_pp"].get(p))
            for sk,pk in (("contact/M","delta_M"),("opportunity/X2","delta_S")):
                pg=eff["configuration"][cfg].get(pk,{})
                if "mean" in pg: agree(pg["mean"],group["metrics"][sk]["paired"]["mean"])
        for metric,k in (("contact/M","D"),("opportunity/X2","delta_S_gap")):
            inter=eff["cross"].get(k,{})
            if "mean" in inter:
                desc=st["F_minus_C"][metric]
                for l,r in ((inter["mean"],desc["mean"]),(inter["lower"],desc["ci95"][0]),(inter["upper"],desc["ci95"][1])):agree(l,r)
        # For R/b, also check whole-configuration shifts when all six
        # parents supply their two arm denominators; five-parent descriptive
        # summaries remain the topology supplement's own, explicitly n=5.
        for metric,k in (("R_Y","R"),("b_Y_given_X","b")):
            control=compare({slot:100*qvalues[slot,w][k] if qvalues[slot,w][k] is not None else None for slot in SLOTS})
            for cfg in G:
                our=control[cfg]["ci"]
                if our:
                    theirs=st[cfg]["metrics"][metric]["paired"]
                    for l,r in ((our["mean"],theirs["mean"]),(our["lower"],theirs["ci95"][0]),(our["upper"],theirs["ci95"][1])):agree(l,r)
        sens={cut:compare({slot:pct(rows[slot][w][cut],"joint","contacts") for slot in SLOTS}) for cut in CUTS}
        for cfg in G:
            orig=eff["configuration"][cfg].get("delta_M",{})
            if "mean" in orig: agree(orig["mean"],sens["0.60"][cfg]["ci"]["mean"])
        blocks=[]
        techrefs={cfg:{} for cfg in G}
        for i,nf in enumerate(BLOCKS):
            contact={};m={};counts={}
            for cfg,p,a in sorted(SLOTS):
                h=rows[cfg,p,a][w]["0.60"]["block_hist"][i];n=sum(h[1:]);nj=sum(h[j] for j in JOINT)
                slot=cfg,p,a
                contact[slot]=Fraction(100*n,192*nf)
                m[slot]=Fraction(100*nj,n) if n else None
                counts.setdefault(cfg,{}).setdefault(p,{})[a]={"frames":nf,"opportunities":192*nf,"contacts":n,"joint":nj}
            start=(10000 if w=="primary" else 310000)+sum(BLOCKS[:i])*100
            blocks.append({"block":i+1,"start_ps":start,"end_ps":start+(nf-1)*100,
                           "counts":counts,"contact_frequency_pp":compare(contact),"delta_M_pp":compare(m)})
        fixed={}
        for cfg in G:
            inter=eff["configuration"][cfg].get("delta_M",{})
            fixed[cfg]=[dict(reference=name,value_pp=val,
                             inside_interval=(inter["lower"]<=val<=inter["upper"] if "lower" in inter else None))
                        for name,val in zip(("zero","first_intervention","natural_band","self_only"),FIXED[w][cfg])]
            for p in P:
                techrefs[cfg][p]=dict(receipt_sha=by_cfg[cfg][p],
                    fixed_and_reweighted=f"/reference/{w}",short_minus_mid_pp=f"/reference/{w}/short_minus_mid_points",
                    covered_weights=f"/reference/{w}/by_actual_population",
                    contact_hist_and_six_block_coverage=[f"/arms/{a}/windows/{w}" for a in ARMS])
        windows[w]=dict(primary_statistics=eff,secondary=st,crowding=ck,
                    sensitivity_M_pp=sens,blocks=blocks,fixed_M_references=fixed,technical_references=techrefs)
    D=windows["primary"]["primary_statistics"]["cross"].get("D",{})
    return dict(status=("CANDIDATE_SYNTHETIC_REPORT_NOT_PRODUCTION_RELEASE" if source=="synthetic"
                        else "FROZEN_FULL_BATCH_READOUT_AWAITING_SCIENTIFIC_ACCEPTANCE"),source=source,
                units="raw counts; paired effects in percentage points; secondary log OR on log scale",
                windows=windows, D_primary_references=[dict(value_pp=v,
                    inside_interval=(D["lower"]<=v<=D["upper"] if "lower" in D else None))
                    for v in (0,9.73,11.01)])
