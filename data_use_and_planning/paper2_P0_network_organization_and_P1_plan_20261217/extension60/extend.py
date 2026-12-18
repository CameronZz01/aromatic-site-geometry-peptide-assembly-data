"""Add exactly six archived N1200 H arrays to the frozen P0 run-level tables."""
import os, sys, json, signal, tempfile, subprocess, platform
from pathlib import Path

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import replay as r
import independent as ind
import numpy as np
import pandas as pd
import scipy
from scipy.sparse import csr_matrix

check = r.check
prior = r.root / "results"
new = [f"{seq}_saz{s}_H" for seq in ("KFF","FFK") for s in (1,2,3)]
previous_ingest = r.ingest
report = {}
refs = []

def inputs():
    a = r.read(prior/"audit.json","d625120faa2e8f3df28efa15c8d5c7a2ca8bf7117a5590951f422e1a57e22a9f")
    for name,digest in a["hashes"].items():
        r.pin((prior if name.endswith(".tsv") else r.root)/name, digest)
    # Hash and bind all original P0 sources again; A replay below avoids rounded differences.
    inputs54 = r.sources()
    receipt = r.read(r.org/"ROOT_ACCEPTANCE_1A_1B_20261119.json",
                     "5b10d01a8a383f6798eb87feb40c57937e775355fcec50c7cdebcbbf1e61a7e1")
    rel = "PRED_1A_20261111/ROOT_REVIEW/VERIFICATION.json"
    review = r.read(r.org/rel,receipt["bindings"][rel])
    check(review["status"]=="PASS_INDEPENDENT_SAVED_EDGE_AND_1A_ARITHMETIC","1a")
    paths = {key:r.pin(r.base/item["path"],item["sha256"]) for key,item in review["sources"].items()}
    result = json.loads(paths["RESULT_1A.json"].read_text())
    check(r.sha(paths["RESULT_1A.json"])==receipt["bindings"]["PRED_1A_20261111/RESULT_1A.json"],"receipt")
    final = json.loads(paths["extraction_final_H"].read_text())
    check(final["all_exact"] and set(final["runs"])==set(new),"six H")
    items = []
    for run in new:
        path = paths[run+"_arrays"]
        md = json.loads(paths[run+"_metadata"].read_text())
        record, = [v for v in final["results"] if v["run"]==run]
        check(record["status"]==md["status"]=="H_EXACT" and md["run"]==md["common_id"]+"_H"==run,run)
        check(md["npz"]["sha256"]==record["npz_sha256"]==result["inputs_sha256"][run]==r.sha(path),run)
        items.append((run,"std",path,md))
    controls = [x for x in inputs54 if x[0][:-1]+"H" in new and x[0].endswith("_A")]
    check(len(controls)==6,"A")
    return items,controls,result

def ingest_h(item):
    run,grid,path,md = item
    if run not in new:
        return previous_ingest(item)
    with np.load(path,allow_pickle=False) as z:
        t,labels,sizes = z["time_ps"],z["comp_label"],z["lcc"]
        ptr,u,v = z["eg_ptr"],z["eg_u"],z["eg_v"]
        check(t.tolist()==[0]+ind.GRID and np.array_equal(z["frame_index"]*20,t),run+" grid")
        check(labels.shape==(351,1200) and sizes.shape==(351,),run+" dimensions")
        counts = [row["E_G"] for row in md["crosslayer_rows"]]
        check(ptr[0]==0 and ptr[-1]==len(u)==len(v) and np.array_equal(np.diff(ptr),counts),run+" edges")
        check(np.allclose(np.array(counts)/600,
              [v["association_partner_degree_2EG_over_N"] for v in md["crosslayer_rows"]],rtol=0,atol=1e-12),run+" k")
        edges = [r.askey(1200,u[a:b],v[a:b]) for a,b in zip(ptr[1:-1],ptr[2:])]
        h = z["n_shared"].astype(float)
        union = z["n_site0"].astype(float)+z["n_site1"]-h
        check(np.all((h>=0)&(union>=h)),run+" site counts")
        share = np.nanmean(np.divide(h,union,out=np.full_like(h,np.nan),where=union>0),axis=1)
        check(np.allclose(share,[v["O_mean_covered_peptides"] for v in md["kernel_rows"]],
                          rtol=0,atol=1e-12),run+" share")
    return 1200,t[1:],edges,labels[1:],sizes[1:],share[1:]

def independent(item,frames,steps):
    run,_,path,md = item
    with np.load(path,allow_pickle=False) as z:
        ptr,u,v,lcc = z["eg_ptr"],z["eg_u"],z["eg_v"],z["lcc"]
        def raw(i):
            sl = slice(ptr[i+1],ptr[i+2])
            return u[sl],v[sl]
        # Sparse trace(A^3)/2 gives 3 times the triangle count, i.e. closed wedges.
        for row in frames.itertuples():
            x,y = raw(row.i)
            a = csr_matrix((np.ones(len(x),np.int32),(x,y)),shape=(1200,1200))
            a = a+a.T
            k = np.diff(a.indptr).astype(np.int64)
            check((k*(k-1)//2).sum()==row.wedges and
                  ((a@a).multiply(a)).sum()==2*row.closed,(run,row.i,"triangles"))
        for i in ind.STARTS:
            group = [ind.frame(1200,zip(*raw(j)),lcc[j+1],md["crosslayer_rows"][j+1]["E_G"])
                     for j in range(i,i+3)]
            vals = ind.audit(run,i,group)
            ref = dict(zip("run i edges lcc transitivity bridges add cross G L cross_kept G_kept".split(),vals))
            obs = {**frames.loc[i].to_dict(),**steps[steps.lag==1].iloc[i].to_dict()}
            for c,v0 in list(ref.items())[2:]:
                if v0!="":
                    check(abs(obs[c]-v0)<1e-12,(run,i,c))
            refs.append(ref)

def original(name):
    return pd.read_csv(prior/(name+".tsv"),sep="\t",float_precision="round_trip")

def emit(out,name,data,append=False):
    path = out/(name+".tsv")
    if append:
        old = prior/path.name
        check(old.read_text().splitlines()[0].split("\t")==list(data.columns),name+" schema")
        path.write_bytes(old.read_bytes())
    data.to_csv(path,mode="a" if append else "w",header=not append,sep="\t",
                float_format="%.12g",na_rep="NA",index=False)

def run(out):
    items,controls,signed = inputs()
    subprocess.run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-dynamiclib",str(r.root/"graph.cpp"),
                    "-o",str(out/"graph.dylib")],check=True)
    lib = r.kernel(out/"graph.dylib")
    r.selftest(lib)
    r.ingest = ingest_h
    F,D,W = [],[],[]
    for item in items+controls:
        f,d,w = r.runone(lib,item)
        if item[0] in new:
            independent(item,f,d)
            D.append(d)
        F.append(f)
        W.extend(w)
        print(item[0],"OK",flush=True)
    f = pd.concat(F,ignore_index=True)
    d = pd.concat(D,ignore_index=True)
    w = pd.DataFrame(W)
    w["lag"] = w["lag"].astype(float)  # original table also contains 0.1 ns
    aw = w[w.arm=="A"].set_index(["run","window","lag"]).sort_index()
    old = original("windows")
    ac = old[old.run.isin(aw.index.get_level_values("run"))].set_index(aw.index.names).sort_index()
    pd.testing.assert_frame_equal(aw,ac,check_dtype=False,rtol=1e-11,atol=1e-13)
    hw = w[w.arm=="H"]
    key = ["seq","start","window","lag"]
    cols = original("paired").columns[5:].tolist()
    b = hw.merge(w[w.arm=="A"][key+cols],on=key,suffixes=("","_A"),validate="one_to_one")
    dif = b[key+["arm"]].copy()
    for c in cols:
        dif[c] = b[c]-b[c+"_A"]
    errors = []
    for v in signed["starts"]:
        name = v["start"].replace(" ","_")
        for arm in ("A","H"):
            obs = w[(w.run==name+"_"+arm)&(w.lag==1)].set_index("window").lcc
            ref = v[arm]
            a = [ref["early_segment_lcc_mean"],ref["main_window_lcc_mean"],*ref["block_lcc_mean"]]
            errors.extend(abs(obs.loc[["early","main","B1","B2","B3","B4","B5","B6"]].values-a))
        diff = b.loc[(b.run==name+"_H")&(b.lag==1)&(b.window=="main")]
        errors.append(abs((diff.lcc-diff.lcc_A).item()-v["prediction_2_main_window_lcc_H_minus_A"]["difference"]))
    check(len(errors)==102 and max(errors)<1e-12,"accepted LCC")
    pairs,sup = r.matching(f)
    check(len(hw)==len(dif)==96 and len(sup)==12,"coverage")
    for name,data in [("windows",hw),("paired",dif),("match_support",sup),("match_pairs",pairs)]:
        emit(out,name,data,True)
    for name,data in [("frames_H",f[f.arm=="H"]),("steps_H",d),("check_H",pd.DataFrame(refs)),
                      ("sources",pd.DataFrame(r.manifest,columns=["source","sha256"]).drop_duplicates())]:
        emit(out,name,data)
    for name,rows,keys in [("windows",996,["run","window","lag"]),("paired",648,key+["arm"]),
                           ("match_support",78,["seq","start","arm","gate"])]:
        data = pd.read_csv(out/(name+".tsv"),sep="\t")
        check(len(data)==rows and not data.duplicated(keys).any(),name)
        if name=="windows":
            check(data.run.nunique()==60 and data[data.grid=="fine"].run.nunique()==36,"60/36")
    report.update(standard_runs=60,standard_frames=21000,fine_frames=18036,new_H_runs=new,
                  new_H_frames=len(f[f.arm=="H"]),new_H_steps=len(d),all_H_sparse_triangle_checks=2100,
                  independent_H_spots=len(refs),signed_LCC_comparisons=len(errors),max_LCC_error=float(max(errors)),
                  protocol=r.sha(r.root/"PROTOCOL.md"),script=r.sha(Path(__file__)),python=platform.python_version(),
                  numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                  hashes={p.name:r.sha(p) for p in sorted(out.glob("*.tsv"))})
    (out/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print(dif[(dif.window=="main")&(dif.lag==1)].to_string(index=False))
    print(sup.to_string(index=False))

if __name__=="__main__":
    signal.alarm(1800)
    check(__debug__,"require assertions")
    with tempfile.TemporaryDirectory(dir=here,prefix=".build-") as tmp:
        out = Path(tmp)
        run(out)
        files = [*sorted(out.glob("*.tsv")),out/"audit.json"]
        check(not any((here/p.name).exists() for p in files),"no overwrite")
        check(sum(p.stat().st_size for p in files)<2**30,"size")
        for p in files:
            p.rename(here/p.name)
