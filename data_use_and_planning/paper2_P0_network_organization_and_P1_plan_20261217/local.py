"""Secondary within-frame check. No change to P0."""
from replay import *
from scipy.sparse import csr_matrix
signal.alarm(300)
pin(root/"FOLLOWUP.md","7a11f225dbe573b78e311376237409c0e15e2f2e5fe287b8ed3f075ff652ba86")
res=root/"results"
digest=json.loads((res/"audit.json").read_text())["hashes"]
for k in ("frames.tsv","match_pairs.tsv","sources.tsv"):
    pin(res/k,digest[k])
src=pd.read_table(res/"sources.tsv")
F=pd.read_table(res/"frames.tsv")
F=F[(F.grid=="std")&F.i.ge(50)&F.seq.isin(["KWW","WFD"])&F.arm.isin(["A","H"])].copy()
F["triangles"]=F.closed/3
P=pd.read_table(res/"match_pairs.tsv")
P=P[P.seq.isin(["KWW","WFD"]) & P.arm.eq("H")].copy()
Z=[]
for arm,i in [("A","i_A"),("H","i")]:
    idx=P[["seq","start","gate",i]].rename(columns={i:"i"})
    z=idx.merge(F[F.arm.eq(arm)],how="left",on=["seq","start","i"],validate="many_to_one")
    check(z.run.notna().all(),"missing matched")
    Z.append(z.groupby(["seq","start","gate","arm"])[["degree","k_sd","wedges","triangles","transitivity","share","lcc","reach","components","isolate_fraction"]].mean().reset_index())
out=[]
def within(group,k,u,shared,y):
    key=group.astype(np.int64)*10000000+k*2000+u
    check(np.max(u)<2000 and np.max(k)<5000,"keys")
    _,g=np.unique(key,return_inverse=True)
    l=g.max()+1
    c=[np.bincount(g[mask],minlength=l)for mask in (~shared,shared)]
    wt=np.minimum(*c);joint=wt>0
    both=joint[g]
    nfrm=len(np.unique(group[both]))
    share_in=[x[joint].sum()/x.sum()for x in c]
    means=[np.average(np.bincount(g[m],weights=y[m],minlength=l)[joint]/c[j][joint],weights=wt[joint])for j,m in enumerate((~shared,shared))]
    return dict(nonshared_n=int(c[0].sum()),shared_n=int(c[1].sum()),nonshared_covered=share_in[0],shared_covered=share_in[1],
                mass=int(wt.sum()),balanced=2*wt.sum()/len(y),supported_frames=nfrm,adequate=int(nfrm>=150 and min(share_in)>=.5),
                no_shared=means[0],any_shared=means[1],difference=means[1]-means[0])
for run,f in F.groupby("run"):
    r=src[src.source.str.endswith("/"+run+".npz")];check(len(r)==1,run)
    p=pin(project/r.source.item(),r.sha256.item())
    with np.load(p) as z:
        ix=z["eg_ptr"];u=z["eg_u"];v=z["eg_v"];h=z["n_shared"].astype(int)
        U=z["n_site0"].astype(int)+z["n_site1"]-h
        ids=np.where(z["time_ps"]>=50500)[0]
        check(np.array_equal(z["time_ps"][ids],f.t_ns.to_numpy()*1000),run)
        data=[]
        for i,ref in zip(ids,f.itertuples()):
            sl=slice(ix[i],ix[i+1])
            a=csr_matrix((np.ones(len(u[sl]),dtype=np.int32),(u[sl],v[sl])),shape=(600,600))
            a=a+a.T
            k=np.diff(a.indptr).astype(np.int64)
            close=np.asarray((a@a).multiply(a).sum(axis=1)).ravel()
            denom=k*(k-1)
            check(close.sum()==2*ref.closed and denom.sum()==2*ref.wedges,run+" triangle mismatch")
            elig=(k>=2)&(U[i]>=1)
            data.append(np.column_stack([np.full(600,i),k,U[i],h[i],close,denom])[elig])
    group,k,u,h,c,n=np.vstack(data).T
    for rule,vv in (("k",np.zeros_like(u)),("kU",u)):
        out.append(dict(run=run,seq=f.seq.iloc[0],start=f.start.iloc[0],arm=f.arm.iloc[0],rule=rule,**within(group,k,vv,h>0,c/n)))
check(len(out)==24 and len(F)==3600,"missing runs")
with tempfile.TemporaryDirectory(dir=root,prefix=".local-") as tmp:
    d=Path(tmp)/"within";d.mkdir()
    pd.DataFrame(out).to_csv(d/"within.tsv",sep="\t",index=False)
    pd.concat(Z).to_csv(d/"matched_levels.tsv",sep="\t",index=False)
    check(not (root/"within").exists(),"existing results")
    d.rename(root/"within")
print("Checks passed: 3600 frames, 12 runs.")
