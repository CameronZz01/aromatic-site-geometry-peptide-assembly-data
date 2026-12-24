"""Optional extraction from the 24 archive group-19 trajectories. Default replay does not use MDAnalysis."""
from pathlib import Path
import csv,sys,hashlib
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

def extract(folder,target):
    with Path(__file__).with_name("runs.tsv").open() as stream:
        jobs=list(csv.DictReader(stream,delimiter="\t"))
    assert len(jobs)==24 and not target.exists()
    target.mkdir()
    for job in jobs:
        run=job["run_id"]; name=run[4:]
        paths=[folder/run/"md.xtc",folder/name/"md.xtc",*folder.glob("*/trr/"+name+"/md.xtc")]
        path,=[f for f in paths if f.is_file()]
        with path.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()==job["xtc_sha256"]
        xyz=[];box=[];ps=np.arange(50500,340501,10000)
        with XTCFile(str(path)) as traj:
            assert len(traj)==17501
            for t in ps:
                traj.seek(int(t//20))
                f=traj.read()
                assert f.time==t and f.step==t*50 and f.x.shape==(7200,3)
                assert f.x.dtype==np.float32 and np.array_equal(np.diag(np.diag(f.box)),f.box)
                xyz.append(f.x.copy());box.append(f.box.copy())
        np.savez_compressed(target/(name+".npz"),xyz=xyz,box=box,ps=ps)
        print("verified",name,flush=True)
if __name__=="__main__":
    assert __debug__
    extract(*map(Path,sys.argv[1:]))
