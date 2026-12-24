"""Recheck identities, candidate geometries and numerical precision of the support scan."""
from scan import OUT,CORE,P2,io,np,need,write,now,js,sha,XTCFile,cKDTree,ThreadPoolExecutor
from MDAnalysis.lib.formats.libmdaxdr import TRRFile
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
import hashlib
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0,str(P2/"verify_trajectory"))
from verify import inputs,DIGEST
run=js(P2/"science/readout.json")["sha256"]
manifest=js(P2/"trr/manifest.json")
grid=io.read(OUT/"grid.tsv")
pairs=io.read(OUT/"pairs.tsv")
mothers=io.read(OUT/"mothers.tsv")
scan=js(OUT/"scan.json")
need(scan["start_sha"]==sha(OUT/"start.json"),"start changed")
for path,digest in js(OUT/"start.json")["sha256"].items():
    need(sha(OUT.parents[1]/path)==digest,path)
need(sha(CORE/"checks.json")==run["science/core/checks.json"],"core")
need(sha(P2/"trr/manifest.json")==DIGEST,"inputs")

def components(i,j):
    g=csr_matrix((np.ones(len(i)),(i,j)),shape=(600,600))
    nc,c=connected_components(g,directed=False)
    mins=np.full(nc,600)
    np.minimum.at(mins,c,np.arange(600))
    sizes=np.bincount(c)
    ranked=sorted(range(nc),key=lambda k:(-sizes[k],mins[k]))
    return mins[c],np.flatnonzero(c==ranked[0]),np.flatnonzero(c==ranked[1]) if nc>1 else np.array([],int)

def edges(x,b):
    w=x%b
    u,v=cKDTree(w,boxsize=b).query_pairs(.6000000001,output_type="ndarray").T
    d=w[u]-w[v]; d-=b*np.rint(d/b)
    m=(u//12!=v//12)&((d*d).sum(axis=1)<=.36)
    u,v=u[m],v[m]
    # An edge has >=2 distinct endpoints on both sides (there is a disjoint pair).
    keys=u//12*600+v//12
    def varied(beads):
        q=np.unique(12*keys+beads%12)//12
        return q[1:][np.diff(q)==0]
    return np.intersect1d(varied(u),varied(v))

def closest(x,b,l,r):
    w=x.reshape(600,12,3)%b
    return float(cKDTree(w[r].reshape(-1,3),boxsize=b).query(w[l].reshape(-1,3),workers=1)[0].min())

def members(l,r):
    return hashlib.sha256(b";".join(z.astype("<i4").tobytes() for z in (l,r))).hexdigest()

def replay(arm):
    folder=io.path(arm)
    meta=js(P2/"validation/thermo"/(arm+".json"))
    need(meta["status"]=="PASS" and meta["arm"]==arm and meta["manifest_sha256"]==DIGEST,arm)
    n=inputs(arm)
    need(meta["n_atoms"]==n and meta["stages"]["md"]["tpr"]["nstvout"]=="0",arm)
    for p,h in manifest[arm]["hashes"].items():
        need(sha(folder/p)==h,p)
    first_trr=now()
    hashes={p:sha(folder/p) for p in ("md.tpr","md.xtc","md.trr","md.cpt")}
    for p,h in hashes.items():
        need(h==meta["sha256"][p],p)
    need(hashes["md.xtc"]==io.arms[arm]["traj_sha"] and hashes["md.trr"]==io.arms[arm]["trr_sha"],arm)
    npz=CORE/(arm+".npz")
    need(sha(npz)==run[str(npz.relative_to(P2))],arm)
    with np.load(npz,allow_pickle=False) as z:
        e=z["edge"][:,:3].astype(int)
        lab=z["comp"][:275]
    ptr=np.searchsorted(e[:,0],np.arange(276))
    rows=[r for r in grid if r["arm"]==arm]
    need(len(rows)==275,arm)
    out=[]; used=0; decoded=now()
    with TRRFile(str(folder/"md.trr"),"r") as trr, XTCFile(str(folder/"md.xtc"),"r") as xtc:
        need(len(trr)==701 and len(xtc)==17501,arm)
        for h,row in enumerate(rows):
            ps=int(row["t_ps"])
            need(ps==50500+h*1000,arm)
            i,j=e[ptr[h]:ptr[h+1],1:3].T
            c,l,r=components(i,j)
            need(np.array_equal(c,lab[h]) and (len(l),len(r))==(int(row["n1"]),int(row["n2"])),arm)
            need(int(row["eligible"])==(len(r)>=60),arm)
            if len(r)<60: continue
            used+=1
            xtc.seek(ps//20); u=xtc.read()
            x=u.x.astype(float); b=np.diag(u.box.astype(float))
            d=closest(x,b,l,r)
            need(abs(d-float(row["min_nm"]))<1e-10 and (d<=.8)==int(row["near08"]) and
                 (d<=1.)==int(row["near10"]),row["mother"])
            if d>.8: continue
            need(np.array_equal(edges(x,b),i*600+j),row["mother"])
            trr.seek(ps//500); f=trr.read()
            need(f.hasx and not f.hasv and not f.hasf and f.x.shape==(n,3) and np.isfinite(f.x).all(),arm)
            need(np.array_equal(f.box,u.box) and u.time==f.time==ps and u.step==f.step==ps*50,arm)
            phys=f.x[:7800].reshape(600,13,3)[:,:12].reshape(7200,3).astype(float)
            err=np.abs(phys-x)
            need(np.all(err<=.0005+3*np.finfo(np.float32).eps*np.maximum(1.,np.abs(phys))),arm)
            tt,a,z=components(*divmod(edges(phys,b),600))
            dd=closest(phys,b,a,z) if len(z)>0 else None
            same=int(np.array_equal(l,a) and np.array_equal(r,z))
            out.append(dict(arm=arm,mother=row["mother"],t_ps=ps,trr_index=ps//500,
                       step=f.step,n_atoms=n,velocities=int(f.hasv),max_abs_nm=float(err.max()),
                       xtc_members_sha=members(l,r),trr_members_sha=members(a,z),same_members=same,
                       trr_n1=len(a),trr_n2=len(z),trr_min_nm=dd,
                       trr_pass=int(len(z)>=60 and dd<=.8)))
    audit=dict(arm=arm,first_trr_hash=first_trr,trr_reader=decoded,end=now(),eligible=used,candidate=len(out),
               atoms=n,tpr_nstvout=0,sha=hashes,inputs=manifest[arm]["hashes"]["system.gro"])
    print(arm,len(out),sum(r["trr_pass"] for r in out),out[0] if out else None,flush=True)
    return out,audit

def cpts(arm):
    results=[]
    for name in ("md.cpt","md_prev.cpt"):
        path=io.path(arm)/name
        if name=="md_prev.cpt" and not path.exists(): continue
        raw=subprocess.run(["/opt/homebrew/bin/gmx","dump","-cp",str(path)],cwd=OUT,
                           capture_output=True,text=True,check=True)
        step=int(re.search(r"(?m)^step\s*=\s*(\d+)",raw.stdout)[1])
        ps=float(re.search(r"(?m)^t\s*=\s*([\d.eE+-]+)",raw.stdout)[1])
        need(abs(step*.02-ps)<.001,arm)
        results.append(dict(arm=arm,name=name,t_ps=ps,step=step,
                     candidate=int(any(r["arm"]==arm and int(r["t_ps"])==ps for r in mothers)),
                     sha256=sha(path)))
    return results

if __name__=="__main__":
    start=now()
    with ThreadPoolExecutor(max_workers=3) as pool:
        processed=list(pool.map(replay,sorted(io.arms)))
    rows=[r for batch,detail in processed for r in batch]
    details=[detail for batch,detail in processed]
    ids={r["mother"]:r for r in rows}
    need(len(rows)==len(ids)==len(mothers) and set(ids)=={r["mother"] for r in mothers},"candidate IDs")
    packs={s:{r["inputs"] for r in details if r["arm"].startswith(s+"_")} for s in (f"s{i}" for i in range(1,7))}
    need(all(len(v)==1 for v in packs.values()) and len(set.union(*packs.values()))==6,"pack identity")
    checked=[]
    for pair in pairs:
        a,b=[ids[pair[key]] for key in ("mother5","mother25")]
        size=all(abs(a[k]-b[k])<=30 for k in ("trr_n1","trr_n2"))
        checked.append(dict(pair,trr_pair=int(a["trr_pass"] and b["trr_pass"] and size),
                            same_members_both=int(a["same_members"] and b["same_members"])))
    times=[r for arm in sorted(io.arms) for r in cpts(arm)]
    write("rebuild.tsv",rows)
    write("rebuild_pairs.tsv",checked,list(pairs[0])+["trr_pair","same_members_both"] if pairs else ["trr_pair","same_members_both"])
    write("checkpoints.tsv",times)
    io.record(OUT/"validation.json",dict(start=start,finish=now(),details=details,
               sha256={str(p.relative_to(OUT.parents[1])):sha(p) for p in
                       [Path(__file__),P2/"science/readout.json",P2/"verify_trajectory/verify.py",
                        P2/"trr/manifest.json",OUT/"scan.json",*sorted(OUT.glob("*.tsv"))]}))
    print("candidate",len(rows),"preserved",sum(r["trr_pass"] for r in rows),
          "pair preserved",sum(r["trr_pair"] for r in checked),"cpt matches",sum(r["candidate"] for r in times))
