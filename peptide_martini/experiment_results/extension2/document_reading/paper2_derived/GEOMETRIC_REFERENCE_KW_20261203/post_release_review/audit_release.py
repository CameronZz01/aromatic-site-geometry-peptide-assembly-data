"""Read cached probabilities/counts and frozen manifests only; no XTC, new pose, or result write.

Usage: /opt/anaconda3/bin/python -B audit_release.py /path/to/GEOMETRIC_REFERENCE_KW_20261203
"""
import collections
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import t


def read(p):
    return json.loads(p.read_bytes())


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def equal(a, b):
    assert np.allclose(a, b, atol=1e-9, rtol=1e-11), (a, b)


def values(v):
    # Construct the bipartite graph by bit position, independently of reporting code.
    x2 = []; y2 = []; junction = []
    for m in range(16):
        edges = [(i,j) for i in range(2) for j in range(2) if m & (1 << (2*i+j))]
        x2.append(len({i for i,j in edges}) == 2)
        y2.append(len({j for i,j in edges}) == 2)
        junction.append(any(sum(1 for i,k in edges if k == j) == 2 for j in range(2)))
    x, y, b = map(np.asarray, (x2, y2, junction))
    sx,sy,sb = [v[m].sum() for m in (x,y,b)]
    return {"XmY":sx-sy,"X2":sx,"Y2":sy,"B":sb,"M":v[x&y].sum(),"R":v[b&y].sum()/sb}


def band(a,b=None):
    v = np.var(a,ddof=1) / len(a)
    if b is None:
        df=len(a)-1; mu=np.mean(a); se=np.sqrt(v)
    else:
        w=np.var(b,ddof=1)/len(b); df=(v+w)**2/(v**2/(len(a)-1)+w**2/(len(b)-1))
        mu=np.mean(a)-np.mean(b); se=np.sqrt(v+w)
    half=t.ppf(.975,df)*se
    return [mu,mu-half,mu+half]


def audit(root):
    root=root.resolve(); release=root/"release"; src=read(release/"RESULTS.json"); receipt=read(release/"RECEIPT.json")
    known={"plan_sha256":"15c9c27a03a6246bc35e77b7688e669bdd59d69fd9d082e15ffbfab4b55a5f2c",
           "lock_sha256":"26ca0d8849ad71b4c4a666a57c0f4098a0b6298a1a5b28b03f2da1bee17deefd"}
    for k,p in [("plan_sha256",root/"PLAN_FIXED.md"),("lock_sha256",root/"KW_GEOM_LOCK.json"),
                ("table_sha256",release/"TABLES.txt"),("result_sha256",release/"RESULTS.json")]:
        assert receipt[k]==sha(p)
        if k in known: assert receipt[k]==known[k]
    lock=read(root/"KW_GEOM_LOCK.json")
    for f,h in lock["source_hashes"].items(): assert sha(root.parent/f)==h
    assert len(receipt["chunks_sha256"])==receipt["chunks"]==384 and receipt["records"]==96000
    committed=root/"kw_attempt/committed"
    assert {x.name for x in committed.iterdir()}==set(receipt["chunks_sha256"])
    wf=read(root.parent/"CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/PER_RUN.json")["runs"]
    kw=read(root.parent/"KW_PRODUCTION_20261130/readout_preparation/READ_20261202_FROZEN_BATCH/FROZEN_BATCH_READOUT.json")["integer_windows"]
    wnames=["primary","shift"]; results={}; raw={}
    for fn,digest in receipt["chunks_sha256"].items():
        f=committed/fn/fn; assert sha(f)==digest
        cm=read(f.parent/"sha.json")
        assert cm==dict(known,chunk=fn,sha256=digest)
        cfg,arm,b,par,w,offset=re.fullmatch(r"kwci__K24W08__(AA_[CF])__(SHORT|MID)__([AB])__p([123])__w([01])__r(\d+)\.npz",fn).groups()
        w=wnames[int(w)]; parent=b+par
        with np.load(f,allow_pickle=False) as z: mm=z["meta"]; cc=z["counts"]
        assert len(mm)==len(cc)==250 and set(mm[:,1])==set(range(int(offset),int(offset)+250))
        idx=("pair2",cfg,arm.lower(),parent,w)
        raw.setdefault(idx,[[],[],None])
        raw[idx][0].append(mm[:,5].astype(int)); raw[idx][1].append(cc[:,:,:16])
        raw[idx][2]=np.array(kw[f"{cfg}|{parent}|{arm.lower()}"][w]["0.60"]["hist"])
    for f in sorted((root.parent/"GEOMETRIC_REFERENCE_M_20261129/records").glob("*.npz")):
        cfg,arm,b,par=re.fullmatch(r"ciaa__X24Y08__(AA_[CF])__(NEAR|FAR)__([AB])__p([123])",f.stem).groups()
        with np.load(f,allow_pickle=False) as z: mm=z["meta"]; cc=z["counts"]
        for wi,w in enumerate(wnames):
            idx=("pair1",cfg,arm.lower(),b+par,w)
            sel=mm[:,0]==wi
            wr=wf[f.stem]["windows"][["main","main_shift300"][wi]]
            n=wr["D"]["X>Y"]; hist=np.zeros(16,dtype=int)
            for cat,mask in {"FOCAL2":5,"PARTNER2":3,"E3":7,"E4":15,"SAME":9,"CROSS":6,"E1":1}.items():
                hist[mask]=round(n*wr["q"]["X>Y"][cat])
            assert sum(hist)==n
            raw[idx]=([mm[sel,4].astype(int)],[cc[sel,:,:16]],hist)
    assert len(raw)==96
    for pair,(high,low) in {"pair1":("near","far"),"pair2":("short","mid")}.items():
        sub={}; nlows=collections.Counter(); ids=collections.Counter(); minposes=[]
        gates=collections.Counter(); visited=0; nrows=0
        for (which,cfg,arm,par,w),(ml,cl,h) in raw.items():
            if which!=pair:continue
            m=np.concatenate(ml); c=np.concatenate(cl)
            assert len(m)==(250 if pair=="pair1" else 2000)
            visited+=len(m); den=c[:,:,1:].sum(axis=2)
            keep=(den>=50).all(axis=1); n=(~keep).sum()
            key="|".join([cfg,arm,par,w]); exp=src["arm_parent_windows"][pair][key]
            assert n==exp["low"] and not (m==0).any()
            equal(den.min(axis=0),exp["contact_poses_min_by_stream"])
            if n: ids[key]+=int(n)
            nlows.update(int(x) for x in m[~keep])
            minposes.extend(den[~keep].min(axis=1).astype(int).tolist())
            h=h.astype(float);h[0]=0
            probs=c[keep].astype(float);probs[:,:,0]=0
            probs/=den[keep,:,None]; streams=probs.mean(axis=0)
            # Average streams for each record first, then average records.
            samp=np.bincount(m[keep],minlength=16)/sum(keep)
            sv={"samp":values(samp),"ref":values(streams.mean(axis=0)),"full":values(h/h.sum())}
            for z,v in sv.items():
                for metric,v0 in v.items(): equal(v0,exp[z][metric])
            aa,bb=map(values,streams)
            for metric in ["XmY","B","R"]:
                delta=100*abs(aa[metric]-bb[metric]);gates[metric]=max(gates[metric],delta)
                equal(delta,exp["mc_diff_pp"][metric])
            sub[(cfg,arm,par,w)]=(sv,n)
        for k,row in src["summaries"][pair].items():
            w,cfg,arm,metric,source=k.split("|")
            def parents(conf):
                ans=[]; blocked=False
                for par in ("A1","A2","A3","B1","B2","B3"):
                    vals=[]
                    for ar in (arm.split("-") if "-" in arm else [arm]):
                        sv,n=sub[conf,ar,par,w]; blocked|=bool(n)
                        ss=source.split("-")
                        vals.append(sv[ss[0]][metric]-(sv[ss[1]][metric] if len(ss)==2 else 0))
                    ans.append(100*(vals[0]-(vals[1] if len(vals)==2 else 0)))
                return None if blocked and source=="full-ref" else ans
            aa=parents("AA_F" if cfg=="F-C" else cfg)
            bb=parents("AA_C") if cfg=="F-C" else None
            if aa is None or (cfg=="F-C" and bb is None): assert row["mean_ci"] is None, k
            else: equal(band(aa,bb),row["mean_ci"])
            nrows+=1
        for metric,d in gates.items():
            equal(d,src["precision"][pair][metric]["max_finite_pp"])
            assert d<=dict(B=1,R=2,XmY=1)[metric]
        assert nrows==648
        results[pair]=dict(visited=visited, cells=48, summaries_checked=nrows,
                           affected_cells=len(ids),low_masks=dict(sorted(nlows.items())), low_total=sum(nlows.values()),
                           min_lower_stream=min(minposes),median_lower_stream=float(np.median(minposes)),
                           mc_max_pp=dict(gates),
                           low_by_arm={c+"|"+a+"|"+w:sum(v for k,v in ids.items() if k.startswith(c+"|"+a+"|") and k.endswith(w))
                                       for c in ("AA_C","AA_F") for a in (high,low) for w in wnames})
    print(json.dumps({"status":"PASS","sealed_input_hashes_checked":len(lock["source_hashes"]),
                      "chunk_hashes_checked":384,"result_sha256":receipt["result_sha256"],
                      "table_sha256":receipt["table_sha256"],**results},ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    audit(Path(sys.argv[1]))
