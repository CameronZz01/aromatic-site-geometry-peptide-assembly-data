"""P0 descriptive network replay. Run from this directory with python3.13 -B replay.py."""
import os
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"
import hashlib,sys,json,csv,ctypes as ct,signal,subprocess,io,tempfile,platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

root=Path(__file__).resolve().parent
project=root.parents[1]
base=project/"peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
org=base/"ORGANIZATION_INTEGRATION_20261111"
g1=base/"G1_HIGH_AOFF_R_READ_20261018/GRAPH_PREPARATION_20261019"
nv=base/"NODE_SOURCE_REVALIDATION_20261124"
paper=root.parent/"paper2_manuscript_v0.22.16"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(ok,msg):
    if not ok:raise ValueError(msg)
manifest=[]
def pin(p,dig):
    check(p.is_file() and sha(p)==dig,p)
    manifest.append((str(p.relative_to(project)),dig))
    return p
def read(p,dig):return json.loads(pin(p,dig).read_text())
def bound(folder,entries,name):
    return pin(folder/name,next(e["sha256"] for e in entries if e["path"].endswith("/"+name)))

def sources():
    pin(root/"PROTOCOL.md","af0829f66eddcef96fc812520aaa502a4844a0c5e92464722045581b3b55444a")
    acc=read(org/"ROOT_ACCEPTANCE_1A_1B_20261119.json","5b10d01a8a383f6798eb87feb40c57937e775355fcec50c7cdebcbbf1e61a7e1")
    v="analysis_1b/ROOT_REVIEW/VERIFICATION.json"
    paths=read(org/v,acc["bindings"][v])["array_bindings"]
    check(len(paths)==36,"run count")
    files=[]
    for run,grids in sorted(paths.items()):
        check(len(grids)==2,run)
        for grid,r in zip(["std","fine"],grids):
            p=pin(org/r["path"],r["sha256"])
            d=read(p.with_suffix(".json"),r["metadata_sha256"])
            check(d["run"]==run and d["common_id"]+"_"+d["arm"]==run,run)
            files.append((run,grid,p,d["crosslayer_rows"]))
    a=read(nv/"ROOT_ACCEPTANCE.json","f60622d74abba2bcb83abbd69c9e4a5dca52a87a41927e060f3420626a73c794")
    recovered=read(nv/"ARRAY_RECOVERY.json",a["source_sha256"]["ARRAY_RECOVERY.json"])["recovered"]
    m={Path(i["path"]).name:i["sha256"] for i in recovered}
    a=read(g1/"ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json","94580e020f2f32cf1c8cc573e9e8802ea0d0d9849c8298cc614fbd955f908fe0")
    rec=json.loads(bound(g1,a["inputs"],"ROOT_RESULT_AUDIT.json").read_text())
    for line in bound(g1,rec["inputs"],"local_results/readout.jsonl").read_text().splitlines():
        r=json.loads(line)["result"];k=r["run"];nm=k+".graph_edges.npz"
        check(r["integer_edges"]["sha256"]==m[nm] and r["N"]==1200,k)
        files.append((k,"std",pin(nv/"recovered_arrays/G1_AOFF_GRAPH18"/k/nm,m[nm]),r["graph_frames"]))
    check(len(files)==len(set((k,g)for k,g,p,d in files))==90,"incomplete")
    return files

ptr=ct.c_void_p; ci=ct.c_int
def kernel(p):
    lib=ct.CDLL(str(p))
    lib.snapshot.argtypes=[ci,ci,ptr,ptr,ptr]
    lib.step.argtypes=[ci,ptr,ci,ptr,ci,ptr,ci,ptr,ptr,ptr,ct.c_int64,ct.c_int64,ptr]
    return lib
def askey(n,u,v):
    u=u.astype(np.int32);v=v.astype(np.int32)
    check((u>=0).all() and (v<n).all() and (u<v).all(),"edges out of domain")
    return np.sort(u*n+v)
def ingest(info):
    run,grid,p,old=info
    if "_saz" in run:
        n=1200
        t=np.array([a["logical_time_ps"] for a in old])
        with np.load(p,allow_pickle=False)as z:
            edges=[askey(n,*z[f"g_{i}"][:,:2].T) for i in range(350)]
        labels=None;share=None
        sizes=[a["lcc"] for a in old]
        counts=[a["crosslayer"]["E_G"] for a in old]
    else:
        n=600
        with np.load(p,allow_pickle=False)as z:
            ts=z["time_ps"]
            sel=np.where(ts>0)[0] if grid=="std" else np.arange(len(ts))
            t=ts[sel];labels=z["comp_label"][sel];sizes=z["lcc"][sel]
            ix=z["eg_ptr"];u=z["eg_u"];v=z["eg_v"]
            edges=[askey(n,u[ix[i]:ix[i+1]],v[ix[i]:ix[i+1]])for i in sel]
            counts=[old[i]["E_G"]for i in sel]
            h=z["n_shared"][sel].astype(float);u=z["n_site0"][sel]+z["n_site1"][sel]-h
            check(np.all((h>=0)&(u>=h)),run)
            share=np.nanmean(np.divide(h,u,out=np.full_like(h,np.nan),where=u>0),axis=1)
    expected=np.arange(500,350000,1000) if grid=="std" else np.arange(0,50100,100)
    check(np.array_equal(t,expected) and np.array_equal(counts,[len(e) for e in edges]),run+" time or edge mismatch")
    return n,t,edges,labels,sizes,share

sc=["largest","second","components","isolates","degree2","same","wedges","closed","bridges","bulk_bridges"]
dc=["add","lost","cross","inside","cross_opp","inside_opp","G","L","same0","cross_kept","G_kept","cross_test","G_test","E0","triples"]
scalars=["degree","k_sd","isolate_fraction","lcc","lcc2","reach","transitivity","bridge_fraction","bulk_bridges","components","share"]
def div(a,b):
    return a/b if b else np.nan
def runone(lib,item):
    run,grid=item[:2];seq,rep,arm=run.split("_")
    n,t,es,old,sizes,share=ingest(item)
    nf=len(t);T=n*(n-1)//2
    ids=dict(run=run,seq=seq,start=int(rep[-1]),arm=arm,N=n,grid=grid)
    part=np.empty((nf,n),np.int32)
    raw=np.empty((nf,10),np.int64)
    for i,e in enumerate(es):
        check(lib.snapshot(n,len(e),e.ctypes.data,part[i].ctypes.data,raw[i].ctypes.data)==0,run)
    check(np.allclose(raw[:,0]/n,sizes,rtol=0,atol=1e-8),run+" lcc")
    if old is not None:
        # Labels can differ by permutation. All vertices in the same
        # original component must map to one root and conversely.
        for i,(a,b) in enumerate(zip(old,part)):
            idx,first=np.unique(a,return_index=True)
            check(len(idx)==raw[i,2] and np.array_equal(a[b],a),run+" labels")
    frames=pd.DataFrame(raw,columns=sc)
    frames["i"]=np.arange(nf);frames["t_ns"]=t/1000
    frames["edges"]=[len(e) for e in es]
    frames["degree"]=2*frames.edges/n
    frames["k_sd"]=(frames.degree2/n-frames.degree**2).clip(lower=0)**0.5
    frames["lcc"]=frames.largest/n;frames["lcc2"]=frames.second/n
    frames["isolate_fraction"]=frames.isolates/n;frames["reach"]=frames.same/T
    frames["transitivity"]=frames.closed/frames.wedges.replace(0,np.nan)
    frames["bridge_fraction"]=frames.bridges/frames.edges.replace(0,np.nan)
    frames["share"]=share if share is not None else np.nan
    steps=[];winrows=[]
    wins=([("early",0,50),("main",50,350)]+[(f"B{i}",i*50,(i+1)*50)for i in range(1,7)]) if grid=="std" else [("earlyfine",0,nf)]
    for lag in ([1,10]if grid=="std"else [1]):
        work=np.empty((nf-lag,15),np.int64)
        for i in range(nf-lag):
            j=i+lag;k=j+lag
            a,b=es[i],es[j];c=es[k] if k<nf else a
            code=lib.step(n,a.ctypes.data,len(a),b.ctypes.data,len(b),c.ctypes.data,len(c)if k<nf else -1,
                          part[i].ctypes.data,part[j].ctypes.data,part[k if k<nf else i].ctypes.data,
                          raw[i,5],raw[j,5],work[i].ctypes.data)
            check(code==0,run+" transitions")
        check(np.array_equal(work[:,0]-work[:,1],np.array([len(a)for a in es[lag:]])-np.array([len(a)for a in es[:-lag]])),run+" edge identity")
        lag_ns=lag if grid=="std" else 0.1
        steps.append(pd.DataFrame(work,columns=dc).assign(i=np.arange(nf-lag),lag=lag_ns))
        for w,lo,hi in wins:
            # Take only triples whose last observation falls in the window.
            u=work[lo:hi-lag].copy()
            u[-lag:,9:13]=0;u[-lag:,14]=0
            z=dict(zip(dc,map(int,u.sum(axis=0))))
            means=frames.iloc[lo:hi][scalars].mean().to_dict()
            r={**ids,"window":w,"lag":lag_ns,"frames":hi-lo,"steps":len(u),**means,**z}
            for name in ["cross","inside","add","lost","G","L"]:r[name+"_per"]=z[name]/len(u)
            for name,num,den in [("p_cross","cross","cross_opp"),("p_inside","inside","inside_opp"),("cross_fraction","cross","add"),("p_gain","G","cross_opp"),("p_loss","L","same0"),("cross_ret","cross_kept","cross_test"),("gain_ret","G_kept","G_test"),("loss_edge","lost","E0")]:
                r[name]=div(z[num],z[den])
            check(z["G"]-z["L"]==raw[hi-lag:hi,5].sum()-raw[lo:lo+lag,5].sum(),run+" reach")
            winrows.append(r)
    return frames.assign(**ids),pd.concat(steps).assign(**ids),winrows

def selftest(lib):
    # Closed triangle, leaf and one isolate. Then all vertices connect.
    n=5; g=np.array([1,2,7,13],dtype=np.int32); h=np.array([1,2,7,13,19],dtype=np.int32)
    v=np.empty((2,n),np.int32);a=np.empty((2,10),np.int64);r=np.empty(15,np.int64)
    for i,e in enumerate([g,h]):
        check(lib.snapshot(n,len(e),e.ctypes.data,v[i].ctypes.data,a[i].ctypes.data)==0,"tiny")
    check(a[0].tolist()==[4,1,2,1,18,6,5,3,1,0],"triangle")
    check(lib.step(n,g.ctypes.data,4,h.ctypes.data,5,g.ctypes.data,4,v[0].ctypes.data,v[1].ctypes.data,v[0].ctypes.data,6,10,r.ctypes.data)==0,"tiny step")
    check(list(r)==[1,0,1,0,4,2,4,0,6,0,0,1,4,4,1],"tiny counts")
    check(np.isnan(div(0,0)),"zero denominator")

def matching(f):
    matched=[]; checks=[]
    for (seq,start),g in f[f.grid=="std"].groupby(["seq","start"]):
        for arm in sorted(set(g.arm)-{"A"}):
            for gate,tol,dt in [("primary",.10,5),("wide",.20,10)]:
                blocks=[]
                for k in range(1,7):
                    b=g[g.i//50==k]
                    x,y=[b[b.arm==cond].sort_values("i").reset_index(drop=True) for cond in (arm,"A")]
                    check(len(x)==len(y)==50,"pair grid")
                    deg=abs(np.subtract.outer(x.edges.to_numpy(),y.edges.to_numpy()))
                    time=abs(np.subtract.outer(x.i.to_numpy(),y.i.to_numpy()))
                    ok=(2*deg<=tol*x.N[0]+1e-9)&(time<=dt)
                    row,col=linear_sum_assignment(np.where(ok,deg*1000+time,100000000))
                    pairs=[(i,j)for i,j in zip(row,col) if ok[i,j]]
                    blocks.append(len(pairs))
                    for i,j in pairs:
                        matched.append(dict(seq=seq,start=start,arm=arm,gate=gate,block=k,
                                  i=int(x.i[i]),i_A=int(y.i[j]),abs_dt=time[i,j],abs_dk=2*deg[i,j]/x.N[0],
                                  **{a:x[a][i]-y[a][j]for a in scalars}))
                checks.append(dict(seq=seq,start=start,arm=arm,gate=gate,**{f"n{i+1}":v for i,v in enumerate(blocks)},
                    matched=sum(blocks),pass_gate=int(min(blocks)>=10 and sum(blocks)>=150)))
    p=pd.DataFrame(matched);keys=["seq","start","arm","gate"]
    return p,pd.DataFrame(checks).merge(p.groupby(keys)[["abs_dt","abs_dk"]+scalars].mean().reset_index(),on=keys,how="left")

def audit(f,t,w):
    src=pd.read_csv(paper/"tables/v0225_term_operation_numbers.tsv",sep="\t",dtype=str)
    report={}
    for row in src.itertuples():
        if row.block!="levels" or row.peptide_or_pair not in ("KWW","WFD") or row.quantity not in ("O","LCC"):continue
        arm={"A":"A","H":"H","HPRIME":"HPRIME","OFF":"OFF"}[row.arm_or_config]
        g=w[(w.window=="main")&(w.lag==1)&(w.arm==arm)&(w.seq==row.peptide_or_pair)]
        obs=g["share"if row.quantity=="O" else "lcc"]
        value=obs.mean() if row.start_or_batch=="mean" else obs.loc[g.start==int(row.start_or_batch)].item()
        error=abs(value-float(row.value))
        check(error<1e-8,(row,error))
        report["max_deviation_S46_S47"]=max(report.get("max_deviation_S46_S47",0),error)
        report["comparisons"]=report.get("comparisons",0)+1
    check(report.get("comparisons")==64,"table coverage")
    for arm,means in {"A":(6.45,.355),"OFF":(6.38,.925)}.items():
        g=w[(w.window=="main")&(w.lag==1)&(w.arm==arm)&(w.seq=="FKF")]
        check(abs(g.degree.mean()-means[0])<=.005 and abs(g.lcc.mean()-means[1])<=.0005,"FKF")
    check(len(f)==54*350+36*501 and len(t)==54*(349+340)+36*500,"total rows")
    out=subprocess.check_output([sys.executable,"-B",str(root/"independent.py")],cwd=root,text=True)
    ref=pd.read_csv(io.StringIO(out));check(len(ref)==12,"number spot checks")
    z=f[f.grid=="std"].merge(t[(t.grid=="std")&(t.lag==1)],on=["run","i","seq","start","arm","grid","N"])
    z=z.merge(ref,on=["run","i"],suffixes=("","_ref"),validate="one_to_one")
    check(len(z)==12,"check join")
    for c in ref.columns[2:]:
        b=z[c+"_ref"].notna()
        check(b.sum()==(3 if c=="bridges" else 12) and np.allclose(z[c][b],z[c+"_ref"][b],atol=1e-9,rtol=0),("independent",c))
    report["independent_cells"]=int(ref.iloc[:,2:].count().sum())
    return report,ref

def outputs(out):
    import scipy
    files=sources()
    lib=kernel(root/"graph.dylib");selftest(lib)
    F=[];D=[];W=[]
    for i,item in enumerate(files):
        f,t,w=runone(lib,item);F.append(f);D.append(t);W.extend(w)
        if i%15==14: print("arrays",i+1,flush=True)
    f=pd.concat(F,ignore_index=True);t=pd.concat(D,ignore_index=True);w=pd.DataFrame(W)
    report,ref=audit(f,t,w)
    p,g=matching(f)
    key=["seq","start","window","lag"]
    cols=scalars+["add_per","lost_per","cross_per","inside_per","G_per","L_per","p_cross","p_inside","cross_fraction","p_gain","p_loss","cross_ret","gain_ret","loss_edge"]
    b=w[w.arm!="A"].merge(w[w.arm=="A"][key+cols],on=key,suffixes=("","_A"),validate="many_to_one")
    dif=b[key+["arm"]].copy()
    for c in cols:dif[c]=b[c]-b[c+"_A"]
    check(len(dif)==33*16+24,'paired coverage')
    panel=dif.drop(columns="start").groupby(["seq","arm","window","lag"])[cols].agg(["mean","min","max","count"])
    panel.columns=["_".join(x) for x in panel.columns]
    for name,df in {"frames":f,"steps":t,"windows":w,"paired":dif,"summary":panel.reset_index(),
                    "match_pairs":p,"match_support":g,"check":ref,"sources":pd.DataFrame(manifest,columns=["source","sha256"])}.items():
        df.to_csv(out/(name+".tsv"),sep="\t",float_format="%.12g",na_rep="NA",index=False)
    report.update(runs=f.run.nunique(),frames=len(f),steps=len(t),main_frames=int((f.grid=="std").sum()),fine_frames=int((f.grid=="fine").sum()),
                  protocol=sha(root/"PROTOCOL.md"),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                  hashes={p.name:sha(p)for p in [root/"replay.py",root/"independent.py",root/"graph.cpp",*sorted(out.glob("*.tsv"))]})
    print(json.dumps({k:v for k,v in report.items()if k!="hashes"}))
    (out/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    check(sum(p.stat().st_size for p in out.glob("*"))<2**30,"cap")
if __name__=="__main__":
    signal.alarm(1800)
    target=root/"results"
    check(not target.exists(),"Do not overwrite a completed replay. Use a fresh copy for reproduction.")
    with tempfile.TemporaryDirectory(dir=root,prefix=".work-") as d:
        build=Path(d)/"results";build.mkdir();outputs(build);build.rename(target)
