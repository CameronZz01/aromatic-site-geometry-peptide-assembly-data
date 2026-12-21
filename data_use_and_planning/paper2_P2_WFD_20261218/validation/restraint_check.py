"""Local, read-only P2a coordinate/energy cross-check. No outcome or acceptance decisions."""
import argparse, csv, hashlib, json, os, re, struct, subprocess, tempfile, time
from pathlib import Path

for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np

D = Path(__file__).resolve().parent
RAW = D.parent / "raw/experiments/2026.12.19_WFD_WFD-B-261219-001"
OUT = D / "restraint"
ARMS = [f"s{i}_k{k}_{d}" for i in range(1,7) for k in (25,5) for d in "FN"]
T = np.arange(0,350001,500)


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


def gmx(*args,stdin=""):
    p = subprocess.run(["gmx",*map(str,args)],cwd=D,text=True,input=stdin,capture_output=True)
    need(p.returncode==0,p.stderr[-1500:])
    return p.stdout


def topology(path,arm):
    text = gmx("dump","-s",path)
    n = int(re.search(r"natoms = (\d+)",text)[1])
    need(re.findall(r'moltype\s+=\s+\d+ "([^"]+)"',text)==["PEP_0","W","NA","CL"],"mol order")
    need(list(map(int,re.findall(r'#molecules\s+=\s+(\d+)',text)))==[600,n-9846,1323,723],"mol counts")
    need(re.findall(r'atom\[\d+\]=\{name="([^"]+)"',text)==
         "BB SC1 SC2 SC3 SC4 SC5 BB SC1 SC2 SC3 BB SC1 FVC W NA CL".split(),"bead order")
    need(re.findall(r'type=(\d+) \(HARMONIC\)\s+(\d+)\s+(\d+)',text)==
         [(re.search(r'functype\[(\d+)\]=HARMONIC,',text)[1],"3","12")],"single harmonic pair")
    terms=re.findall(r'=HARMONIC, b0A=\s*([^,]+), cbA=\s*([^,]+), b0B=\s*([^,]+), cbB=\s*(\S+)',text)
    need(len(terms)==1,"harmonic types")
    r,k,rb,kb=map(float,terms[0])
    need(r==rb==(.95 if arm.endswith("_F") else .80) and k==kb==8000.,"r0/k")
    typ=re.search(r'type=(\d+) \(PDIHS\)\s+1\s+0\s+6\s+7',text)[1]
    need(float(re.search(r'functype\['+typ+r'\]=PDIHS,.*?cpA=\s+([^,]+)',text)[1])
         ==int(arm.split("_")[1][1:]),"dihedral k")
    need(re.findall(r'\(VSITEN\)\s+(\d+)\s+(\d+)',text)==[("3",v) for v in "5421"],"Trp donors")
    need(re.findall(r'\(VSITE3\)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)',text)==
         [("12","7","8","9")],"Phe donors")
    return n,r,k


def energy(path):
    dump=gmx("dump","-e",path)
    index,=re.findall(r'(?m)^\s*(\d+)\s+Harmonic Pot\.\s+\(kJ/mol\)',dump)
    pairs=np.array(re.findall(r'time:\s*(\S+)\s+step:\s*(\d+)',dump),dtype=float)
    times=np.arange(0,350001,100)
    need(np.array_equal(pairs,np.column_stack((times,times*50))),"EDR grid")
    # gmx dump shows few decimals. Use instantaneous high-precision values, not energies averaged per interval.
    with tempfile.TemporaryDirectory(dir=D) as d:
        xvg=Path(d)/"energy.xvg"
        gmx("energy","-f",path,"-o",xvg,"-xvg","none","-dp",stdin=f"{int(index)+1}\n0\n")
        table=np.loadtxt(xvg)
    need(table.shape==(3501,2) and np.array_equal(table[:,0],times) and np.isfinite(table).all(),"EDR series")
    short=np.array(re.findall(r'(?m)^\s*Harmonic Pot\.\s+(\S+)',dump),dtype=float)
    need(np.allclose(short,table[:,1],rtol=5.1e-6,atol=0),"instantaneous energy identity")
    return table[::5]


def trr(path,n,digest):
    # TRR contains xyz only, float32 with 84-byte header, 36-byte box.
    # Interpret only the peptide block; hash but do not decode any solvent/ion coordinates.
    with path.open("rb") as f:
        for ps in T:
            raw=f.read(120+12*n)
            need(len(raw)==120+12*n,"TRR truncated")
            digest.update(raw)
            header=struct.unpack_from(">3i12s13i2f",raw)
            need(header[:15]==(1993,13,12,b"GMX_trn_file",0,0,36,0,0,0,0,12*n,0,0,n),"TRR layout")
            need(header[15]==ps*50 and header[17]==ps,"TRR time")
            m=np.frombuffer(raw,dtype=">f4",count=9,offset=84).astype(float).reshape(3,3)
            box=np.diag(m)
            need(np.array_equal(m,np.diag(box)) and np.isfinite(box).all() and box.min()>0,"TRR box")
            x=np.frombuffer(raw,dtype=">f4",count=7800*3,offset=120).astype(float).reshape(600,13,3)
            need(np.isfinite(x).all(),"TRR peptide xyz")
            yield int(ps),box,x
        need(not f.read(1),"extra TRR bytes")


def metrics(delta):
    a=np.abs(delta)
    return dict(mean_abs=float(a.mean()),rms=float(np.sqrt((a*a).mean())),
                p99_abs=float(np.quantile(a,.99)),max_abs=float(a.max()))


def analyze(arm):
    start=time.monotonic()
    node="westc" if int(arm[1])%2 else "weste"
    d=RAW/node/"trr"/arm
    files=[d/("md."+ext) for ext in ("tpr","edr","trr")]
    stamps=lambda:[(s.st_ino,s.st_size,s.st_mtime_ns) for s in map(Path.stat,files)]
    old=stamps()
    n,r0,k=topology(files[0],arm)
    edr=energy(files[1])
    digest=hashlib.sha256()
    rows=[]
    for i,(ps,box,x) in enumerate(trr(files[2],n,digest)):
        need(ps==edr[i,0],"TRR EDR alignment")
        def mic(v):
            return v-box*np.rint(v/box)
        def center(ix):
            z=x[:,ix]
            return z[:,0]+mic(z-z[:,:1]).mean(axis=1)
        def norm(z):
            return np.linalg.norm(mic(z),axis=1)
        w,f=x[:,3],x[:,12]
        wc,fc=center([1,2,4,5]),center([7,8,9])
        a,b=norm(w-f),norm(wc-fc)
        u,uc=[.5*k*((v-r0)**2).sum() for v in (a,b)]
        rows.append(dict(ps=ps,step=ps*50,trp4_max_nm=norm(wc-w).max(),phe13_max_nm=norm(fc-f).max(),
                         distance_max_abs_nm=np.abs(a-b).max(),edr_kjmol=edr[i,1],
                         virtual_kjmol=u,rebuilt_kjmol=uc,virtual_minus_edr=u-edr[i,1],
                         rebuilt_minus_edr=uc-edr[i,1]))
    need(len(rows)==701 and old==stamps(),"frame count or file changed")
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files[:2]}
    hashes["md.trr"]=digest.hexdigest()
    delta={name:metrics(np.array([row[name] for row in rows])) for name in
           ("virtual_minus_edr","rebuilt_minus_edr")}
    maxdev={key:float(max(row[key] for row in rows)) for key in ("trp4_max_nm","phe13_max_nm","distance_max_abs_nm")}
    result=dict(arm=arm,node=node,r0_nm=r0,force_kjmol_nm2=k,matching_steps_and_times=701,
                edr_frames=3501,trr_frames=701,first_ps=0,last_ps=350000,stride_ps=500,
                peptide_frames=420600,sha256=hashes,maxima=maxdev,energy_sum_600_kjmol=delta,
                check="technical comparison only; no decision threshold")
    OUT.mkdir(exist_ok=True)
    with (OUT/(arm+".tsv")).open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    (OUT/(arm+".json")).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(dict(result,elapsed_s=round(time.monotonic()-start,3))),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("which",choices=ARMS+["all","remaining"])
    which=p.parse_args().which
    for arm in ARMS if which=="all" else ARMS[1:] if which=="remaining" else [which]:
        analyze(arm)
