"""Build only common coordinates, never velocities, branches or MD."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
SUP=HERE.parent/"support"
sys.path.insert(0,str(SUP))
from validate import io,sha,need,js,np,TRRFile,XTCFile,edges,components,members,closest,manifest,now
import subprocess

def check_rows():
    proof=js(SUP/"validation.json")
    for p,h in proof["sha256"].items():
        need(sha(SUP.parents[1]/p)==h,p)
    xtc={r["mother"]:r for r in io.read(SUP/"mothers.tsv")}
    trr=io.read(SUP/"rebuild.tsv")
    orig=[]; picked=[]
    for arm in sorted(io.arms):
        ordered=sorted([r for r in trr if r["arm"]==arm],key=lambda r:int(r["t_ps"]))
        for r in ordered:
            x=xtc[r["mother"]]
            need(x["arm"]==arm and int(x["n2"])>=60 and float(x["min_nm"])<=.8,arm)
            r.update(xtc_n1=x["n1"],xtc_n2=x["n2"],xtc_min_nm=x["min_nm"])
        orig.append(ordered[0])
        good=[r for r in ordered if r["trr_pass"]=="1" and r["same_members"]=="1"]
        if good: picked.append(good[0])
    io.write(HERE/"original_first.tsv",orig)
    need(len(orig)==len(picked)==24,"not all arms have an identical eligible mother")
    io.write(HERE/"selected.tsv",picked)
    print("first frame changes",[(a["mother"],b["mother"]) for a,b in zip(orig,picked) if a!=b],flush=True)
    return picked

def export(row):
    arm=row["arm"]; ps=int(row["t_ps"])
    src=io.path(arm)
    summary=manifest[arm]
    n=summary["n"]
    need(int(row["n_atoms"])==n and sha(src/"system.gro")==summary["hashes"]["system.gro"],arm)
    template=(src/"system.gro").read_text().splitlines()
    need(int(template[1])==n and len(template)==n+3,arm)
    with TRRFile(str(src/"md.trr"),"r") as trr, XTCFile(str(src/"md.xtc"),"r") as xtc:
        trr.seek(ps//500); f=trr.read()
        xtc.seek(ps//20); u=xtc.read()
        need(f.hasx and not f.hasv and f.x.shape==(n,3) and np.isfinite(f.x).all(),arm)
        need(f.time==u.time==ps and f.step==u.step==ps*50 and np.array_equal(f.box,u.box),arm)
        box=np.diag(f.box.astype(float))
        need(np.array_equal(np.diag(box),f.box),arm)
        xyz=f.x.astype(float)
        phys=xyz[:7800].reshape(600,13,3)[:,:12].reshape(-1,3)
        err=float(np.max(np.abs(phys-u.x)))
        need(err==float(row["max_abs_nm"]),arm)
        _,a,b=components(*divmod(edges(phys,box),600))
        _,i,j=components(*divmod(edges(u.x.astype(float),box),600))
        need(min(len(a),len(b))>=60 and np.array_equal(a,i) and np.array_equal(b,j),arm)
        need(members(a,b)==row["xtc_members_sha"]==row["trr_members_sha"],arm)
        d=closest(phys,box,a,b)
        need(d<=.8 and abs(d-float(row["trr_min_nm"]))<1e-10,arm)
        need(closest(u.x.astype(float),box,i,j)<=.8,arm)
    # GRO uses n+5 columns for n digits after the decimal. Require exact float32 round-trip.
    for dec in (14,15,16,17):
        width=dec+5
        fmt="".join(["%"+str(width)+"."+str(dec)+"f"]*3)
        lines=[template[k+2][:20]+fmt%tuple(q) for k,q in enumerate(xyz)]
        need(all(len(l)==20+3*width for l in lines),arm)
        xyz2=np.array([l[20:].split() for l in lines],dtype=np.float32)
        if np.array_equal(xyz2,xyz): break
    else:
        raise ValueError("coordinate precision insufficient: "+arm)
    last=" ".join(f"{q:.16f}" for q in box)
    need(np.array_equal(np.array(last.split(),dtype=np.float32),box),arm)
    out=HERE/arm
    out.mkdir()
    gro=out/"system.gro"
    with gro.open("x") as stream:
        stream.write(f"P2a {arm} {ps} ps from TRR, all atoms, no velocities\n{n}\n")
        stream.write("\n".join(lines)+"\n"+last+"\n")
    parsed=gro.read_text().splitlines()
    need(parsed[2:-1]==lines and len(parsed)==n+3,arm)
    chk=subprocess.run(["/opt/homebrew/bin/gmx","check","-f",str(gro)],cwd=HERE,capture_output=True,text=True)
    need(chk.returncode==0 and str(n) in chk.stdout+chk.stderr,chk.stderr[-1200:])
    return dict(n=n,ps=ps,sha256=sha(gro),a=a.tolist(),b=b.tolist(),box_nm=box.tolist(),
                trr_min_nm=d,xtc_min_nm=float(row["xtc_min_nm"]),xtc_max_error_nm=err,
                trr_sha256=io.arms[arm]["trr_sha"],xtc_sha256=io.arms[arm]["traj_sha"],
                step=ps*50,trr_index=ps//500,gro_decimals=dec,velocity=False)

if __name__=="__main__":
    started=now()
    rows=check_rows()
    results={}
    for row in rows:
        arm=row["arm"]
        results[arm]=export(row)
        print(arm,results[arm]["ps"],len(results[arm]["a"]),len(results[arm]["b"]),flush=True)
    io.record(HERE/"manifest.json",results)
    io.record(HERE/"receipt.json",dict(start_utc=started,end_utc=now(),arms=len(results),
              roundtrip="all atoms and box float32 exact; gmx check read all GROs",
              sha256={str(p.relative_to(HERE.parent)):sha(p) for p in [
              SUP/"validation.json",HERE/"SCOPE.md",HERE/"AMENDMENT.md",Path(__file__),
              HERE/"original_first.tsv",HERE/"selected.tsv",HERE/"manifest.json"]}))
