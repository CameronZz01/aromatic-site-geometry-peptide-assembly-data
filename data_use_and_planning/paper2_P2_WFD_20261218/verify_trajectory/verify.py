"""Offline cross-check only. No writes, no launching or accepting MD."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import subprocess

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

D = Path(__file__).resolve().parent
PACK = D.parent / "trr"
DIGEST = "c57fa1178dc364cf2bc2b9c1f00f097b970fadd3b62eabbceda1a4af4c8a97e8"
ARMS = sorted(f"s{i}_k{k}_{v}" for i in range(1,7) for k in (25,5) for v in "FN")
BEADS = "BB SC1 SC2 SC3 SC4 SC5 BB SC1 SC2 SC3 BB SC1 FVC".split()
RES = ["TRP"]*6 + ["PHE"]*4 + ["ASP"]*3


def need(ok, where):
    if not ok:
        raise ValueError(where)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs(arm):
    manifest = PACK / "manifest.json"
    need(sha(manifest)==DIGEST, "formal input manifest changed")
    data=json.loads(manifest.read_text())
    need(sorted(data)==ARMS and arm in ARMS, "arm identity")
    row=data[arm]
    root=PACK/arm
    for fn,digest in row["hashes"].items():
        need(sha(root/fn)==digest, f"{arm}: changed {fn}")
    n=row["n"]
    nw=n-7800-1323-723
    need(nw>0 and (root/"topol.top").read_text().split()[-8:]==
         ["PEP_0","600","W",str(nw),"NA","1323","CL","723"], "molecule counts")
    lines=(root/"system.gro").read_text().splitlines()
    need(int(lines[1])==n==len(lines)-3, "GRO count")
    expected=list(zip(RES,BEADS))*600+[("W","W")]*nw+[("NA","NA")]*1323+[("CL","CL")]*723
    need(all((a[5:10].strip(),a[10:15].strip())==names and int(a[15:20])==i
             for i,(a,names) in enumerate(zip(lines[2:-1],expected),1)), "GRO order")
    groups=re.split(r"\[\s*(\w+)\s*\]",(root/"index.ndx").read_text())
    ndx={name:list(map(int,s.split())) for name,s in zip(groups[1::2],groups[2::2])}
    need(ndx["Physical"]==[i for i in range(1,7801) if i%13] and
         ndx["Solute"]==list(range(1,7801)) and ndx["Solvent"]==list(range(7801,n+1)), "index")
    mdp=dict(re.findall(r"(?m)^([\w-]+)\s*=\s*(\S+)",(root/"production.mdp").read_text()))
    need([mdp[k] for k in "dt nsteps tinit nstxout-compressed nstxout compressed-x-grps".split()]
         ==["0.02","17500000","0","1000","25000","Physical"], "production grid")
    return n


def tpr_order(text,n):
    need(re.findall(r'moltype\s+=\s+\d+ "([^"]+)"',text)==["PEP_0","W","NA","CL"], "TPR order")
    need(list(map(int,re.findall(r'#molecules\s+=\s+(\d+)',text)))==[600,n-9846,1323,723],"TPR counts")
    need(re.findall(r'atom\[\d+\]=\{name="([^"]+)"',text)==BEADS+["W","NA","CL"],"TPR beads")
    need(re.findall(r'residue\[\d+\]=\{name="([^"]+)"',text)==["TRP","PHE","ASP","W","NA","CL"],
         "TPR residues")
    need(list(map(int,re.findall(r'resind=\s+(\d+)',text)))==[0]*6+[1]*4+[2]*3+[0]*3,"TPR residue map")
    for k,want in dict(dt=.02,nsteps=17500000,nstxout=25000,**{"nstxout-compressed":1000}).items():
        v=re.search(r"(?m)^\s*"+k+r"\s*=\s*(\S+)",text)
        need(v and float(v[1])==want,"TPR "+k)


def compare(xtc,trr,n,chains=600,last=17500000):
    """The CLI always uses 600 chains and 350 ns. Short grids are for test fixtures."""
    need(last%25000==0 and n>13*chains,"layout")
    hx,ht=hashlib.sha256(),hashlib.sha256()
    end=last//1000
    worst=0.
    def read(f,h,count):
        b=f.read(count)
        need(len(b)==count,f"truncated {f.name} at {f.tell()}")
        h.update(b)
        return b
    with xtc.open("rb") as fx, trr.open("rb") as ft, XTCFile(str(xtc),"r") as decoder:
        for i in range(end+1):
            step=i*1000
            ps=i*20
            header=read(fx,hx,92)
            magic,nx,s,t,*b,n2,prec=struct.unpack_from(">iiif9fif",header)
            size=struct.unpack_from(">i",header,88)[0]
            need(magic==1995 and nx==n2==12*chains and prec==1000 and 0<size<100*nx,f"XTC layout {i}")
            need(s==step and t==ps,f"XTC grid {i}")
            read(fx,hx,(size+3)//4*4)
            u=decoder.read()
            need(decoder._bytes_tell()==fx.tell() and u.step==s and u.time==t and u.prec==prec,
                 f"XTC decode {i}")
            box=np.asarray(b).reshape(3,3)
            need(np.isfinite(box).all() and np.array_equal(box,np.diag(np.diag(box)))
                 and np.all(np.diag(box)>0) and np.array_equal(u.box,box),f"XTC box {i}")
            need(u.x.shape==(nx,3) and np.isfinite(u.x).all(),f"XTC xyz {i}")
            if i%25:
                continue
            j=i//25
            # Current production: GROMACS TRR, xyz only, with box. Both 32/64-bit reals.
            ident,l1,l2,title,*sizes,nt,st,_=struct.unpack(">3i12s13i",read(ft,ht,76))
            width=sizes[2]//9
            need((ident,l1,l2,title)==(1993,13,12,b"GMX_trn_file") and nt==n and width in (4,8)
                 and sizes==[0,0,9*width,0,0,0,0,3*n*width,0,0],f"TRR layout {j}")
            dtype=">f"+str(width)
            ts=np.frombuffer(read(ft,ht,2*width),dtype=dtype)
            need(st==step and ts[0]==ps and np.isfinite(ts).all(),f"TRR grid {j}")
            tb=np.frombuffer(read(ft,ht,9*width),dtype=dtype).reshape(3,3)
            need(np.array_equal(tb.astype('f4'),box),f"TRR box {j}")
            x=np.frombuffer(read(ft,ht,3*n*width),dtype=dtype).reshape(n,3)
            need(np.isfinite(x).all(),f"TRR xyz {j}")
            phys=x[:chains*13].reshape(chains,13,3)[:,:12,:].reshape(nx,3).astype(float)
            err=np.abs(phys-u.x)
            # Half a 0.001 nm XTC bin plus float32 encode/decode rounding.
            tol=.5/prec+3*np.finfo(np.float32).eps*np.maximum(1.,np.abs(phys))
            need((err<=tol).all(),f"coordinate order/difference at TRR {j}, XTC {i}")
            worst=max(worst,float(err.max()))
        need(not fx.read(1) and not ft.read(1),"trailing bytes/extra frames")
    return dict(xtc_frames=end+1,trr_frames=end//25+1,last_ps=end*20,
                xtc_natoms=12*chains,trr_natoms=n,matched_frames=end//25+1,max_abs_nm=worst,
                xtc_sha256=hx.hexdigest(),trr_sha256=ht.hexdigest())


def inspect(arm,folder):
    n=inputs(arm)
    files=[folder/f"md.{ext}" for ext in ("tpr","xtc","trr")]
    stamps=lambda:[(s.st_ino,s.st_size,s.st_mtime_ns) for s in map(Path.stat,files)]
    before=stamps()
    raw=subprocess.run(["gmx","dump","-s",str(files[0])],text=True,capture_output=True,check=True)
    tpr_order(raw.stdout,n)
    result=compare(files[1],files[2],n)
    result.update(arm=arm,manifest_sha256=DIGEST,tpr_sha256=sha(files[0]),scope="TRAJECTORY_PAIR_ONLY")
    need(stamps()==before,"files changed while checking")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("arm",choices=ARMS)
    p.add_argument("archive",type=Path,help="single arm directory containing md.{tpr,xtc,trr}")
    a=p.parse_args()
    print(json.dumps(inspect(a.arm,a.archive.resolve()),sort_keys=True))
