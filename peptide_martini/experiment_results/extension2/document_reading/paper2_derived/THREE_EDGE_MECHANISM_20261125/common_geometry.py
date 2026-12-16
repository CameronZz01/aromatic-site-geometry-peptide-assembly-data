"""Fixed common-support diagnostic; never reconstructs contacts from ring geometry."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "THIRD_PEPTIDE_LAYOUT_20261125"))
from support_audit import ARMS, CI, CONFIGS, FULL_TIMES, NPZ, STARTS, matrix, require, sha, source_runs

WINS = {"main": (10000,299000), "main_shift300": (310000,599000)}
CUT = CI / "CUTOFF_CHECK_20261125"
MOTIFS = {"E3": [7,11,13,14], "joint": [6,7,9,11,13,14,15],
          "missing_Trp_Trp": [14], "missing_Trp_Phe": [13],
          "missing_Phe_Trp": [11], "missing_Phe_Phe": [7]}


def mic(delta, box):
    return delta-box*np.rint(delta/box)


def counts_by(key, masks):
    cells, inv = np.unique(key, return_inverse=True)
    n = np.bincount(inv)
    h = np.bincount(inv*16+masks,minlength=len(n)*16).reshape(-1,16)
    require(np.array_equal(h.sum(axis=1),n),"cell counts")
    return cells,h


def inside(table, keys):
    k,n = table
    at = np.searchsorted(k,keys)
    pos = at<len(k)
    require(np.all(pos) and np.array_equal(k[at],keys),"support join")
    return n[at]


def proportions(counts):
    n = counts.sum()
    require(n>0 and counts[0]==0,"heterotypic contact denominator")
    return {name:float(sum(counts[g])/n) for name,g in MOTIFS.items()}


def gap(a,b):
    return {k:a[k]-b[k] for k in MOTIFS}


def mean_rows(rows):
    return {k:float(np.mean([r[k] for r in rows])) for k in MOTIFS}


def aggregate(table):
    k,n = table
    keys, inv = np.unique(k//3,return_inverse=True)
    tally = np.zeros((len(keys),16),dtype=np.int64)
    np.add.at(tally,inv,n)
    return keys,tally


def common(rows):
    k = rows[0][0][rows[0][1].sum(axis=1)>=10]
    for cells,h in rows[1:]:
        k = np.intersect1d(k,cells[h.sum(axis=1)>=10],assume_unique=True)
    return k


def standardize(counts):
    den = np.asarray([r.sum(axis=1) for r in counts])
    require(den.shape[0]==12 and np.all(den>0),"common positive counts per start")
    p = den / den.sum(axis=1,keepdims=True)
    shared = np.minimum(p[:6].mean(axis=0),p[6:].mean(axis=0))
    norm = float(np.sum(shared))
    require(norm>0,"empty overlap")
    shared /= norm
    return [proportions((h/d[:,None]).T@shared) for h,d in zip(counts,den,strict=True)],norm


def contrasts(rows):
    # Rows are AA-C six starts followed by AA-F six, equal weight.
    a,b=mean_rows(rows[:6]),mean_rows(rows[6:])
    return dict(AA_C=a,AA_F=b,F_minus_C=gap(b,a))


def summary(tables, ids, use_angle):
    keys=common(tables)
    if not keys.size:
        return dict(status="NO_COMMON_SUPPORT",cells=0)
    n=[inside(r,keys) for r in tables]
    total=[a[1].sum() for a in tables]
    frac=[float(a.sum()/b) for a,b in zip(n,total,strict=True)]
    full=[proportions(a[1].sum(axis=0)) for a in tables]
    eligible=[proportions(h.sum(axis=0)) for h in n]
    normalized,mass=standardize(n)
    out=dict(status="SUPPORTED" if min(frac)>=.5 else "LOCAL_ONLY",
             cells=int(len(keys)),coverage=frac,conditional_overlap=mass,run_ids=ids,
             full=contrasts(full),restricted=contrasts(eligible),weighted=contrasts(normalized),
             run_proportions=dict(full=full,restricted=eligible,weighted=normalized))
    if use_angle:
        fixed=[aggregate((keys,r))[1] for r in n]
        marginal, marginal_mass=standardize(fixed)
        out["same_records_marginal"] = contrasts(marginal)
        out["same_records_marginal_overlap"] = marginal_mass
    return out


def read_run(rid,info,reference):
    f=NPZ/rid/"SCIENCE/SITE_FRAMES_100PS.npz"
    require(sha(f)==info["sites_sha256"],"unaccepted source "+rid)
    with np.load(f,allow_pickle=False) as z:
        require(str(z["run_id"])==rid and list(z["species"])==["WFD"]*24+["WDF"]*8
                and np.array_equal(z["site_residues"],[[1,2]]*24+[[1,3]]*8)
                and float(z["cutoff_nm"])==.60,"labels/mapping")
        times=z["time_ps"]; require(np.array_equal(times,FULL_TIMES),"time grid")
        packed=z["residue_keys"]; offsets=z["residue_key_offsets"]
        rings=z["ring_centers_nm"]; box=z["box_nm"]; normals=z["ring_normals"]
        require(rings.shape==normals.shape==(len(times),32,2,3) and box.shape==(len(times),3)
                and np.isfinite(rings).all() and np.isfinite(box).all() and np.all(box>0),"coordinate array")
        delta=mic(rings[:,:,1]-rings[:,:,0],box[:,None])
        mid=rings[:,:,0]+delta/2
        sizes=np.linalg.norm(delta,axis=-1)
        expected=z["chemical_geometry"][:,:,0]
        require(z["chemical_fields"][0]=="r_cc_nm" and np.allclose(sizes,expected,rtol=0,atol=1e-8),"ring metric parity")
        nb=np.linalg.norm(normals,axis=-1)
        require(np.isfinite(nb).all() and np.all(nb>0),"normal magnitude")
        angle=np.clip(np.abs(np.sum(normals[:,:,0]*normals[:,:,1],axis=-1)/(nb[:,:,0]*nb[:,:,1])),0,1)
        result={}
        for w,(lo,hi) in WINS.items():
            l,r=np.searchsorted(times,[lo,hi+100])
            require(r-l==2891 and times[l]==lo and times[r-1]==hi,"registration window")
            cells=matrix(packed[offsets[l]:offsets[r]],offsets[l:r+1]-offsets[l])[:,:24,24:]
            h=np.bincount(cells.ravel(),minlength=16)
            require(h.tolist()==reference[w]["0.60"]["hist16"],"cutoff mask parity "+rid+":"+w)
            t,i,j=np.nonzero(cells)
            t0=t+l; j0=j+24
            r0=sizes[t0,i]; r1=sizes[t0,j0]
            sep=np.linalg.norm(mic(mid[t0,i]-mid[t0,j0],box[t0]),axis=-1)
            ids=np.ravel_multi_index(tuple(np.floor(x/b).astype(np.int64)
                                           for x,b in ((r0,.05),(r1,.10),(sep,.10))),(128,128,128))
            a=np.searchsorted((1/3,2/3),angle[t0,j0],side="right")
            result[w]=[counts_by(tkey,cells[t,i,j]) for tkey in (ids,ids*3+a)]
    return result


def execute(path):
    files=json.loads((HERE/"GEOMETRY_FREEZE.json").read_text())["files"]
    for name,digest in files.items():
        require(sha(HERE/name)==digest,"fixed choice changed: "+name)
    cutoff=CUT/"cutoff_summary.json"
    proof=json.loads((CUT/"cutoff_verification.json").read_text())
    cutsha=sha(cutoff)
    require(proof["status"]=="PASS" and proof["input_sha256"]==cutsha,"independent cutoff bind")
    dataset=json.loads(cutoff.read_text())["runs"]
    reg,sha_per=source_runs()
    require(set(dataset)==set(reg),"full 24 identities")
    all_rows={rid:read_run(rid,reg[rid],ref) for rid,ref in dataset.items()}
    results={}
    for win in WINS:
        results[win]={}
        for arm in ARMS:
            these=sorted([rid for rid,a in reg.items() if a["arm"]==arm],
                         key=lambda rid:(reg[rid]["configuration"],reg[rid]["batch"],reg[rid]["packing"]))
            require([reg[rid]["configuration"] for rid in these]==["AA-C"]*6+["AA-F"]*6,"configuration membership")
            results[win][arm]={s:summary([all_rows[i][win][j] for i in these],these,j==1)
                               for j,s in enumerate(("G3","G4"))}
    out=dict(interpretation="retrospective common support within each arm; simultaneous ring/edge measures",
             accepted_per_run_sha256=sha_per,cutoff_sha256=cutsha,all_masks_matched=24*2*16,windows=results)
    with path.open("x",encoding="utf8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")
    print("24 runs; two windows; 768 mask counts matched; all geometry strata reported")


def test():
    require(np.allclose(mic(np.array([1.90,0.,0.]),2.),[-.1,0.,0.]),"minimum image")
    def tbl(count,mask):
        a=np.zeros((2,16),dtype=np.int64)
        a[:,1]=np.array(count)-mask
        a[:,7]=mask
        return np.array([1,2]),a
    r=summary([tbl([50,10],10)]*6+[tbl([10,50],10)]*6,list(range(12)),False)
    require(r["cells"]==2 and min(r["coverage"])==1 and abs(r["weighted"]["F_minus_C"]["E3"])<1e-13,"weighted gap")
    r=summary([tbl([50,10],10)]*6+[tbl([10,40],9)]*6,list(range(12)),True)
    require(abs(r["weighted"]["F_minus_C"]["E3"])>1e-6,"no forced agreement")
    require(all(abs(sum(r["weighted"][s][m] for m in MOTIFS if m.startswith("missing_"))-r["weighted"][s]["E3"])<1e-12
                for s in ("AA_C","AA_F")),"motif closure")
    print("PASS: minimum image, support/weights, preserved conditional differences, motif closure")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--out",type=Path)
    args=ap.parse_args()
    if args.self_test:
        test()
    else:
        require(args.out is not None and not args.out.exists(),"new output required")
        execute(args.out)
