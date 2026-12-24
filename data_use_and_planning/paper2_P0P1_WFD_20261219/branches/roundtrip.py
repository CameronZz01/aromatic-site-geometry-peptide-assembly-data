"""Check the GROMACS GRO reader against the archived uncompressed coordinates."""
from prepare import HERE,io,js,sha,need,TRRFile,np,now
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

if __name__=="__main__":
    gmx="/opt/homebrew/bin/gmx"
    start=now()
    manifest=js(HERE/"manifest.json")
    need(set(manifest)==set(io.arms),"grid")
    rows=[]
    with TemporaryDirectory(prefix="readback-",dir=HERE) as tmp:
        for arm,m in sorted(manifest.items()):
            p=HERE/arm/"system.gro"
            need(sha(p)==m["sha256"],arm)
            dst=Path(tmp)/(arm+".trr")
            res=subprocess.run([gmx,"trjconv","-f",str(p),"-o",str(dst),"-novel"],
                               input="0\n",cwd=tmp,capture_output=True,text=True)
            need(res.returncode==0,res.stderr[-1000:])
            with TRRFile(str(dst),"r") as reread, TRRFile(str(io.path(arm)/"md.trr"),"r") as src:
                need(len(reread)==1,arm)
                src.seek(m["trr_index"])
                f=src.read()
                g=reread.read()
                need(g.hasx and not g.hasv and f.time==m["ps"] and g.x.shape==(m["n"],3),arm)
                dx=float(np.max(np.abs(f.x-g.x)))
                db=float(np.max(np.abs(f.box-g.box)))
                need(dx==db==0,(arm,dx,db))
                rows.append(dict(arm=arm,atoms=m["n"],max_abs_nm=dx,box_error_nm=db))
    io.record(HERE/"roundtrip.json",dict(start=start,finish=now(),rows=rows,binary=sha(Path(gmx)),
              script=sha(Path(__file__)),manifest=sha(HERE/"manifest.json")))
    print("GROMACS GRO reader checked",len(rows),"frames",sum(r["atoms"] for r in rows),"atoms")
