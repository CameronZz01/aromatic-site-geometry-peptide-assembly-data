"""Frozen P0-C: calculate SASA at fixed CG coordinates. Run without -O."""
import csv, hashlib, json, os, subprocess, sys, tempfile, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile, TRRFile

assert __debug__
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P2 = ROOT / "paper2_P2_WFD_20261218"
RAW = P2 / "raw/experiments/2026.12.19_WFD_WFD-B-261219-001"
RUNS = ROOT / "paper2_data_code_release_plan_20261214/zenodo_release_20261214/RUNS_SI_S1_20261216.tsv"
E1 = Path(os.environ.get("SASA_E1","<scratch>/zen"))
ITPS = ROOT / "Paper1_Zenodo_release_v1.0/release/simulation_inputs/runs/original38/adapted-M3"
# Verbatim frozen reference from paper2_manuscript_v0.27.2/assets/data/aggregation_propensity.tsv.
# Used only for the post-computation full-box check. It supplies no group areas.
REF = HERE / "reference/aggregation_propensity.tsv"
REF_SHA256 = "ca4293d207bc9685aa886577e9fe8f54faeb87c5024071e940f0a6ee048fc44e"
MAIN = ("F25","F5","N25","N5")
SINGLE = ("KWW","FFK","WFD","KFF")
DOUBLE = ("WDF","WKW","FKF")
PROBES = (.14,.191)
GRID = np.arange(50.5,350.0,1)
LEAF = dict(W="TRP",F="PHE",K="LYS",D="ASP")
ORD = {"W":5, "F":3,"K":2,"D":1}
def read(p):
    with p.open() as stream: return list(csv.DictReader(stream,delimiter="\t"))
def dump(p,rows):
    with p.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader(); w.writerows(rows)
def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()
def inputs():
    assert sha(REF)==REF_SHA256,REF
    ap={(r["sequence"],r["arm"],int(r["start"])):r for r in read(REF) if r["beads"]=="adapted"}
    rows={r["run_id"]:r for r in read(RUNS) if r["group"]=="cg_collective_term_operation"}
    val={r["arm"]:r for r in read(P2/"validation/arms.tsv")}
    avail={}
    for path in E1.rglob("*E1_peptide_1ns_grid.xtc"):
        # Cache file names are only locators: the full file hash must match the release manifest.
        name=path.name.split("__")[0] if "__" in path.name else path.parent.name
        if name in rows:
            avail.setdefault(name,[]).append(path)
    jobs=[]
    keys=[("WFD",arm,s) for s in range(1,7) for arm in MAIN]
    keys.extend((seq,arm,s) for seq in SINGLE+DOUBLE for s in range(1,4) for arm in ("A","H" if seq in SINGLE else "OFF"))
    for seq,arm,s in keys:
        n=1200 if "W" not in seq else 600
        if arm in MAIN:
            uid=f"s{s}_k{arm[1:]}_{arm[0]}"
            r=val[uid]
            assert r["technical"]=="PASS" and int(r["xtc_frames"])==17501
            src=RAW/r["node"]/"trr"/uid/"md.xtc"
            expected=r["traj_sha"]
            itp=src.parent/"PEP_0.itp"
            source=str(src.relative_to(ROOT))
        else:
            prefix="saz" if n==1200 else "r" if "D" in seq else "slo"
            uid=f"{seq}_{prefix}{s}_{arm}"
            r=rows[uid]
            expected=r["main_trajectory_sha256"]
            src=next(p for p in avail[uid] if sha(p)==expected)
            itp=ITPS/f"N{n}"/f"{seq}_s{7 if n==600 else 1}"/"PEP_0.itp"
            source=f'{r["trajectory_archives"]}/cg_collective_term_operation/{r["run_dir"]}/{r["main_trajectory_file"]}'
        jobs.append((seq,arm,s,uid,n,src,expected,itp,source,ap[seq,arm,s]))
    assert len(jobs)==len(set(j[6] for j in jobs))==66
    return jobs

def beads(seq,itp,main):
    lines=itp.read_text().split("[ atoms ]")[1].split("[")[0].strip().splitlines()
    atoms=[line.split(";")[0].split() for line in lines if line.split(";")[0].strip()]
    if main:
        assert atoms[-1][4]=="FVC" and atoms[-1][0]=="13"
        atoms.pop()
    groups=[]; bb=[]; radii=[]; types=[]
    for i,a in enumerate(seq):
        bb.append(len(groups))
        for b in range(ORD[a]+1):
            k=len(groups)
            num,typ,res,aa,name=atoms[k][:5]
            assert int(num)==k+1 and int(res)==i+1 and aa==LEAF[a]
            assert name==("BB" if b==0 else f"SC{b}")
            groups.append(a if b else "BB")
            radii.append({"S":.230,"T":.191}.get(typ[0],.264))
            types.append(typ)
    assert len(groups)==len(atoms)
    return groups,bb,radii,types
def gro(d,n,groups,radii):
    nb=len(groups)
    (d/"vdwradii.dat").write_text("".join(f"???  B{k:02d}  {r}\n" for k,r in enumerate(radii)))
    (d/"p.gro").write_text(f"x\n{nb*n}\n"+"".join(
        f"{i//nb+1:5d}PEP    B{i%nb:02d}{i+1:5d}{0:8.3f}{0:8.3f}{0:8.3f}\n" for i in range(nb*n))+"  20.0 20.0 20.0\n")
    labels=list(dict.fromkeys(groups))
    selection="; ".join("name "+" ".join(f"B{i:02d}" for i,g in enumerate(groups) if g==label) for label in labels)
    return ["total"]+labels,selection
def gmx(d,env,probe,selection):
    cmd=["gmx","sasa","-quiet","-s","p.gro","-f",env+".trr","-probe",str(probe),"-ndots","60","-surface","all",
         "-output",selection,"-pbc","-normpbc","-o",f"{env}{probe}.xvg","-xvg","none","-tu","ns"]
    result=subprocess.run(cmd,cwd=d,capture_output=True,text=True)
    assert result.returncode==0,result.stderr[-1200:]
    tab=np.loadtxt(d/f"{env}{probe}.xvg")
    assert np.array_equal(tab[:,0],GRID)
    return tab[:,1:]

def prep(d,src,main,n,seq,bb,nb):
    edge=3.4
    side=int(np.ceil(n**(1/3)))
    ctr=(np.array(np.unravel_index(np.arange(n),(side,)*3)).T[:,None,:]+.5)*edge
    box0=np.eye(3,dtype=np.float32)*side*edge
    pairs=[(i,i+1) for i in bb]+list(zip(bb,bb[1:]))
    left,right=np.array(pairs).T
    gap=np.inf; stretch=terr=wrap=0; shortest=np.inf
    with XTCFile(str(src)) as f,TRRFile(str(d/"self.trr"),"w") as vac,TRRFile(str(d/"full.trr"),"w") as env:
        assert len(f.offsets)==(17501 if main else 352)
        for k,t in enumerate(GRID):
            f.seek(int(t*50) if main else k+51)
            r=f.read()
            assert r.time==t*1000 and r.x.shape==(n*nb,3)
            box=np.diag(r.box).astype(float)
            assert np.array_equal(r.box,np.diag(box)) and box.min()>10
            shortest=min(shortest,box.min())
            xyz=r.x.reshape(n,nb,3).astype(float)
            img=np.rint((xyz-xyz[:,:1])/box)
            wrap+=np.count_nonzero(np.any(img,axis=(1,2)))
            whole=xyz-img*box
            lo=whole.min(1,keepdims=True); hi=whole.max(1,keepdims=True)
            span=(hi-lo).max()
            assert span<box.min()/2 and edge-span>2*(.264+.191)+1e-4, (src,t,span)
            gap=min(gap,edge-span)
            stretch=max(stretch,np.linalg.norm(whole[:,left]-whole[:,right],axis=2).max())
            for i,a in enumerate(seq):
                if a=="W":
                    w=whole[:,bb[i]:bb[i]+6]
                    terr=max(terr,np.linalg.norm(w[:,3]-w[:,[1,2,4,5]].mean(1),axis=1).max())
            # No rotation. Bound the separation to every other cell, including periodic images.
            isolated=whole-(lo+hi)/2+ctr
            for out,coords,L in ((vac,isolated,box0),(env,whole,r.box)):
                out.write(coords.reshape(n*nb,3).astype(np.float32),None,None,L,r.step,r.time,0.,n*nb)
    assert stretch<.7 and terr<.003,(src,stretch,terr)
    return dict(self_gap_lower_nm=gap,min_box_nm=shortest,peptide_frame_wraps=int(wrap),
                max_bb_bb_or_sc1_nm=stretch,max_Trp4_center_error_nm=terr)

def calc(job):
    t0=time.monotonic()
    seq,arm,s,uid,n,src,expected,itp,source,ap=job
    assert sha(src)==expected,src
    groups,bb,radii,types=beads(seq,itp,arm in MAIN)
    meta=dict(sequence=seq,arm=arm,start=s,uid=uid,n=n,source=source,sha256=expected,
              itp=str(itp.relative_to(ROOT)),itp_sha256=sha(itp),types=",".join(types),roles=",".join(groups),rad_nm=",".join(map(str,radii)))
    raw={}
    with tempfile.TemporaryDirectory(prefix=uid+"_",dir=HERE) as tmp:
        d=Path(tmp)
        labels,selection=gro(d,n,groups,radii)
        meta.update(prep(d,src,arm in MAIN,n,seq,bb,len(groups)))
        for p in PROBES:
            for env in ("self","full"):
                a=gmx(d,env,p,selection)
                assert a.shape==(300,len(labels)) and np.all(a>0)
                delta=abs(a[:,0]-a[:,1:].sum(1)).max()
                # gmx mixed precision accumulates many thousands of terms before XVG (3 decimals).
                rel_sum=(abs(a[:,0]-a[:,1:].sum(1))/a[:,0]).max()
                assert rel_sum<1e-4,(uid,p,env,delta,rel_sum)
                meta[f"max_rel_sum_error_{env}_{p}"]=rel_sum
                raw[f"{env}_{p}"]=a
                meta[f"max_sum_error_{env}_{p}"]=delta
            comp=raw[f"full_{p}"][:,0].mean()
            ref=float(ap[f"sasa_window_{p}"])
            err=(comp-ref)/ref
            minimum=(raw[f"self_{p}"]-raw[f"full_{p}"]).min()
            assert abs(err)<=.01 and minimum>=0,(uid,p,err,minimum)
            meta.update({f"s91a_{p}":ref,f"full_{p}":comp,f"rel_err_{p}":err,f"min_extra_group_{p}":minimum})
    cache=HERE/"areas"
    cache.mkdir(exist_ok=True)
    np.savez_compressed(cache/f"{uid}.npz",labels=labels,meta=json.dumps(meta),times=GRID,**raw)
    print(uid,round(time.monotonic()-t0,2),*(meta[f"rel_err_{p}"] for p in PROBES),flush=True)
    return meta

if __name__=="__main__":
    todo=inputs()
    if sys.argv[1:]==["first"]:
        calc(todo[0])
    else:
        if sys.argv[1:]==["resume"]:
            todo=[j for j in todo if not (HERE/"areas"/f"{j[3]}.npz").exists()]
        with ThreadPoolExecutor(4) as pool:
            for i in range(0,len(todo),4):
                list(pool.map(calc,todo[i:i+4]))
