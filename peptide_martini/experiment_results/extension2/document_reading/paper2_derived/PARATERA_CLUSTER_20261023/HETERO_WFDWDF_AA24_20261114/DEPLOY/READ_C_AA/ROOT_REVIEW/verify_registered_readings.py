#!/usr/bin/env python3
"""ROOT verification of already registered C readings. No registered code imported.
Rebuilds saved-contact masks, static/old endpoint tables and existing numerical
readings. Does not extract contacts from trajectories or implement the new
strict-dual successor supplement. Writes only this review's VERIFICATION.json.
"""
from pathlib import Path
from collections import Counter, defaultdict
import hashlib, json
import numpy as np

HERE = Path(__file__).resolve().parent
DEPLOY = HERE.parents[1]
PACK = DEPLOY.parent
P = PACK.parents[1]
RESULT = DEPLOY / "READ_C_AA/readout_AA/RESULTS.json"
COLL = DEPLOY / "AA_POSTREAD_20261119/collected_AA"
ROW3 = P / "HETERO_AA_MIXED_DESIGN_20261110/ROW3_READ_20261111/RESULTS.json"
WINDOWS = {"main": (10000, 300000), "main_shift300": (310000, 600000)}
CLASSES = {"E1":[1,2,4,8],"FOCAL2":[5,10],"PARTNER2":[3,12],
           "SAME":[9],"CROSS":[6],"E3":[7,11,13,14],"E4":[15]}
PAIR_NAMES = ["X>X","X>Y","Y>X","Y>Y"]
RULES = {1:("POSITIVE","POSITIVE"),2:("NEGATIVE","NEGATIVE"),3:("NEGATIVE","POSITIVE")}

def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda:f.read(2**20),b""): h.update(block)
    return h.hexdigest()

def load(p): return json.loads(Path(p).read_text())
counts=Counter(); worst=defaultdict(float)
def eq(a,b,tag,integer=False):
    aa,bb=np.asarray(a),np.asarray(b)
    assert aa.shape==bb.shape,(tag,aa.shape,bb.shape)
    delta=float(np.max(np.abs(aa.astype(float)-bb.astype(float)))) if aa.size else 0.
    worst[tag]=max(worst[tag],delta)
    assert (np.array_equal(aa,bb) if integer else np.allclose(aa,bb,rtol=0,atol=1e-12)),(tag,delta)
    counts[tag]+=aa.size

R=load(RESULT)
plan={x["run_id"]:x for x in load(PACK/"package/contract/RUNS.json")["runs"]}
registered={x["run_id"]:x for x in R["runs"]}
assert set(plan)==set(registered)==set(R["plan"]["read"]) and len(plan)==24
assert not R["plan"]["terminal_not_read"]
seen={}; derived={}
for rid, row in sorted(plan.items()):
    src=COLL/rid/"SCIENCE/SITE_FRAMES_100PS.npz"
    tp=DEPLOY/"READ_C_AA/tables_AA"/rid/"TABLES.npz"
    assert sha(src)==R["inputs"][rid]["gate"]["sites_sha256"]
    assert sha(tp)==R["inputs"][rid]["tables_sha256"]
    seen[rid]={"sites_sha256":sha(src),"tables_sha256":sha(tp)}
    with np.load(src,allow_pickle=False) as z:
        t=z["time_ps"].copy(); species=z["species"].copy()
        keys=z["residue_keys"].copy(); offsets=z["residue_key_offsets"].copy()
        assert str(z["run_id"])==rid and list(species)==row["species"]
    assert np.array_equal(t,np.arange(10000,600001,100)) and len(t)==5901
    assert len(species)==32 and offsets[0]==0 and offsets[-1]==len(keys)
    frames=np.repeat(np.arange(len(t)),np.diff(offsets))
    l,rr=np.divmod(keys,64);i,si=np.divmod(l,2);j,sj=np.divmod(rr,2)
    assert np.all(i!=j) and np.all(l<rr)
    mask=np.zeros((len(t),32,32),dtype=np.uint8)
    np.bitwise_or.at(mask,(frames,i,j),(1<<(2*si+sj)).astype(np.uint8))
    np.bitwise_or.at(mask,(frames,j,i),(1<<(2*sj+si)).astype(np.uint8))
    x,y=species=="WFD",species=="WDF"
    pools=[(a[:,None]&b[None,:])&~np.eye(32,dtype=bool) for a,b in [(x,x),(x,y),(y,x),(y,y)]]
    got=registered[rid]
    with np.load(tp,allow_pickle=False) as saved:
        for win,(lo,hi) in WINDOWS.items():
            full=mask[(t>=lo)&(t<=hi)]
            assert full.shape[0]==2901
            static=full[:-10]  # earlier endpoints of 1 ns
            reg=got["windows"][win]
            q={};g={};two={};D={};hist=[]
            for k,pool in zip(PAIR_NAMES,pools):
                vals=static[:,pool]
                h=np.bincount(vals.ravel(),minlength=16).astype(np.int64);hist.append(h)
                den=int(h[1:].sum());D[k]=den
                shares={name:float(h[ids].sum()/den) for name,ids in CLASSES.items()}
                q[k]=shares;g[k]=sum(shares[n] for n in ["SAME","CROSS","E3","E4"])
                two[k]=shares["SAME"]+shares["CROSS"]
                eq(den,reg["D"][k],"denominators",True)
                eq(list(shares.values()),[reg["q"][k][n] for n in CLASSES],"class_shares")
                eq([g[k],two[k]],[reg["g"][k],reg["two_on_two"][k]],"g_and_two")
                opp=[int(pool.sum()),den,int((vals!=0).any(axis=0).sum()),
                     int((vals!=0).any(axis=1).sum()),len(vals)]
                idx=PAIR_NAMES.index(k)
                eq(opp,saved["opp__"+win][idx],"opportunity_integers",True)
                o=reg["opportunity"][k]
                eq(opp,[o[n] for n in ["possible_ordered_pairs","contact_records","distinct_ordered_pairs_with_contact","times_with_contact","times"]],"opportunity_report",True)
                eq(den/(opp[0]*opp[4]),o["contact_frequency"],"contact_frequency")
            hist=np.asarray(hist);eq(hist,saved["static__"+win],"static_16_counts",True)
            h=hist[1];den=D["X>Y"]
            landing={"Y_dual_on_X_Trp_mask3":h[3]/den,"Y_dual_on_X_Phe_mask12":h[12]/den,
                     "X_dual_on_Y_Trp_mask5":h[5]/den,"X_dual_on_Y_Phe_mask10":h[10]/den}
            landing["delta_on_Trp"]=landing["Y_dual_on_X_Trp_mask3"]-landing["X_dual_on_Y_Trp_mask5"]
            landing["delta_on_Phe"]=landing["Y_dual_on_X_Phe_mask12"]-landing["X_dual_on_Y_Phe_mask10"]
            delta=q["X>Y"]["PARTNER2"]-q["X>Y"]["FOCAL2"]
            eq(delta,reg["delta_prime"],"delta_prime")
            eq(list(landing.values()),[reg["landing"][k] for k in landing],"landing")
            report={"partner_type_Y":q["Y>X"]["FOCAL2"]-q["Y>Y"]["FOCAL2"],
                    "partner_type_X":q["X>Y"]["FOCAL2"]-q["X>X"]["FOCAL2"],
                    "three_edge_share_hetero":q["X>Y"]["E3"],
                    "g_hetero_minus_g_YY":g["X>Y"]-g["Y>Y"],"g_hetero_minus_g_XX":g["X>Y"]-g["X>X"],
                    "two_on_two_X_on_Y_minus_on_X":two["X>Y"]-two["X>X"],
                    "two_on_two_Y_on_X_minus_on_Y":two["Y>X"]-two["Y>Y"]}
            eq(list(report.values()),[reg["report_only"][k] for k in report],"report_only")
            assert reg["status"]=="REPORTABLE" and den>=2891
            derived[(rid,win)]=delta
            # Existing, registered transitions only. No new five-outcome comparison.
            for step,tag in [(10,"tau1000ps"),(100,"tau10000ps")]:
                matrices=[]
                for pool in pools:
                    a,b=full[:-step,pool],full[step:,pool]
                    matrices.append(np.bincount((16*a.astype(np.int64)+b).ravel(),minlength=256).reshape(16,16))
                matrices=np.asarray(matrices)
                eq(matrices,saved["succ__"+win+"__"+tag],"existing_transition_integers",True)
                T=matrices[1]
                spec={"one_edge_to_Y_dual":([1,2,4,8],[3,12]),
                      "one_edge_to_X_dual":([1,2,4,8],[5,10]),
                      "Y_dual_to_three_edge":([3,12],[7,11,13,14]),
                      "X_dual_to_three_edge":([5,10],[7,11,13,14]),
                      "Y_dual_kept_as_class":([3,12],[3,12]),
                      "X_dual_kept_as_class":([5,10],[5,10])}
                for name,(initial,ending) in spec.items():
                    starts=int(T[initial].sum());hits=int(T[np.ix_(initial,ending)].sum())
                    s=reg["successor"][tag][name]
                    eq([starts,hits],[s["starts"],s["hits"]],"existing_successor_integers",True)
                    eq(hits/starts,s["share"],"existing_successor_shares")

unit={}
for u in R["units"]:
    ids=sorted(r for r,p in plan.items() if p["configuration"].replace("-","_")==u["configuration"] and p["composition"]==u["composition"] and p["batch"]==u["batch"])
    assert len(ids)==3 and ids==u["runs"]
    vals=[derived[(r,u["window"])] for r in ids]
    eq(vals,u["values"],"unit_values")
    label="ALL_POSITIVE" if min(vals)>0 else "ALL_NEGATIVE" if max(vals)<0 else "UNRESOLVED"
    assert label==u["label"]
    unit[(u["configuration"],u["composition"],u["batch"],u["window"])]=label
config={}
for c in R["configurations"]:
    k=(c["configuration"],c["composition"],c["window"])
    ls=[unit[(k[0],k[1],b,k[2])] for b in ("A","B")]
    label="POSITIVE" if ls==["ALL_POSITIVE"]*2 else "NEGATIVE" if ls==["ALL_NEGATIVE"]*2 else "BATCHES_DISAGREE" if set(ls)=={"ALL_POSITIVE","ALL_NEGATIVE"} else "NOT_DIRECTIONAL"
    assert label==c["label"]
    config[k]=label
for j in R["joint_tables"]:
    labels=[config[(c,j["composition"],j["window"])] for c in ("AA_C","AA_F")]
    ok=[i for i,v in enumerate(labels) if v in ["POSITIVE","NEGATIVE"]]
    rules=[r for r,pred in RULES.items() if all(pred[i]==labels[i] for i in ok)] if ok else []
    state=["NONE_DIRECTIONAL","ONE_DIRECTIONAL","BOTH_DIRECTIONAL"][len(ok)]
    assert state==j["row"]
    assert rules==j.get("rules_compatible_with_both",j.get("rules_compatible_with_that_configuration",[]))

pure=load(ROW3);baseline={}
for cfg in ("AA_C","AA_F"):
    base=R["baseline"]["per_configuration"][cfg];calc={}
    for seq in ("WFD","WDF"):
        rr=[r for r in pure["runs"] if r["condition"]=="high_E12" and r["configuration"].replace("-","_")==cfg and r["sequence"]==seq]
        assert len(rr)==6
        means={k:float(np.mean([r[f] for r in rr])) for k,f in [("s","s"),("q","d"),("g","g")]}
        calc[seq]=means
        eq([means["s"],means["q"],means["g"]],[base["pure_s"][seq],base["pure_q_dual"][seq],base["pure_g"][seq]],"pure_baseline")
    B=calc["WDF"]["s"]-calc["WFD"]["s"];eq(B,base["B"],"pure_baseline");baseline[cfg]=calc
    for b in R["baseline"]["per_run"]:
        if plan[b["run_id"]]["configuration"].replace("-","_")!=cfg:continue
        reg=registered[b["run_id"]]["windows"]["main"]
        vals=[reg["delta_prime"]-B,-(calc["WDF"]["g"]-calc["WFD"]["g"]),
              reg["q"]["Y>X"]["FOCAL2"]-calc["WDF"]["q"],-(reg["q"]["X>Y"]["FOCAL2"]-calc["WFD"]["q"])]
        eq(vals,[b[k] for k in ["delta_minus_B","minus_pure_g_difference","Y_dual_shift","minus_X_dual_shift"]],"baseline_decomposition")
        eq(vals[0],sum(vals[1:]),"baseline_identity")

out={"status":"PASS_SCOPED_REGISTERED_READINGS","script_sha256":sha(__file__),
     "readout_sha256":sha(RESULT),"row3_sha256":sha(ROW3),"inputs":seen,
     "counts":dict(counts),"maximum_absolute_differences":dict(worst),
     "units":len(unit),"configurations":len(config),"joint_tables":R["joint_tables"],
     "run_windows":len(derived),"pure_baseline":baseline,
     "scope":["saved residue keys to full static masks and existing transition matrices",
              "registered static shares, landing split, report-only values and contact opportunities",
              "six existing successor readings at 1 and 10 ns",
              "unit/configuration/joint labels and saved pure-reference arithmetic"],
     "not_covered":["trajectory-to-contact extraction","species O","intermolecular geometry histograms",
                    "new strict-dual five-outcome successor supplement","sampling adequacy","physical validation"]}
(HERE/"VERIFICATION.json").write_text(json.dumps(out,ensure_ascii=False,indent=2)+"\n")
print(json.dumps({k:out[k] for k in ["status","counts","maximum_absolute_differences","units","configurations","run_windows"]},ensure_ascii=False))
