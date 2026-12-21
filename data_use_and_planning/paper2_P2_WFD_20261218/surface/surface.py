"""Read archived P1b only; nm and ps. Run /opt/anaconda3/bin/python3 -B surface.py."""
import os
for k in 'OPENBLAS_NUM_THREADS MKL_NUM_THREADS OMP_NUM_THREADS NUMEXPR_NUM_THREADS VECLIB_MAXIMUM_THREADS'.split():
    os.environ[k] = '1'
import json, hashlib, struct, subprocess, re
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

D = Path(__file__).resolve().parent
P = D.parents[1] / "paper2_P1a_continuation_and_P1b_strength_20261217"
OLD = D.parents[1] / "paper2_P1_science_readout_20261218/cache"
T = np.arange(50500, 350000, 10000)
R = np.array([.55, .60, .65])
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def check_inputs(run, node, k):
    key = "mid_" + run
    arc = P / "archive" / node
    folder = arc / key
    meta = json.loads((P / "receipts" / node / "checked_v2" / (key+".json")).read_text())
    rec = json.loads((arc / "archive.json").read_text())["files"][key]["sha256"]
    m = meta["xtc"]
    assert meta["status"] == m["gmx_check"] == "PASS"
    assert m["sha256"] == rec["md.xtc"] and m["bytes"] == (folder/"md.xtc").stat().st_size
    assert m["frames"] == 17501 and m["grid_stride_ps"] == 20
    tpr = folder / 'md.tpr'
    assert sha(tpr) == meta["tpr_sha256"]
    dump = subprocess.run(["gmx","dump","-s",str(tpr)], text=True, capture_output=True,
                          cwd=D, check=True).stdout
    assert re.findall(r'moltype\s+=\s+\d+ "([^"]+)"', dump) == ["PEP_0","W","NA","CL"]
    counts = list(map(int, re.findall(r'#molecules\s+=\s+(\d+)',dump)))
    nw = counts[1]
    assert counts == [600,nw,1323,723] and nw>50000
    assert int(re.search(r'natoms = (\d+)',dump)[1]) == m['natoms'] == 7200+nw+2046
    names = 'BB SC1 SC2 SC3 SC4 SC5 BB SC1 SC2 SC3 BB SC1 W NA CL'.split()
    assert re.findall(r'atom\[\d+\]=\{name="([^"]+)"',dump) == names
    assert re.findall(r'residue\[\d+\]=\{name="([^"]+)"',dump) == 'TRP PHE ASP W NA CL'.split()
    assert list(map(int,re.findall(r'resind=\s+(\d+)',dump))) == [0]*6+[1]*4+[2]*2+[0]*3
    assert re.search(r'atom\[\s+3\]=.*ptype=\s+VSite',dump)
    typ = re.search(r'type=(\d+) \(PDIHS\)\s+1\s+0\s+6\s+7', dump)[1]
    assert float(re.search(r'functype\['+typ+r'\]=PDIHS,.*?cpA=\s+([^,]+)',dump)[1]) == k
    assert sha(folder/'md.gro') == meta['sha256']['md.gro']
    labels = [s[10:15].strip() for s in (folder/'md.gro').read_text().splitlines()[2:-1]]
    assert labels == names[:12]*600+['W']*nw+['NA']*1323+['CL']*723
    return folder,m,nw

def selected(path, m):
    picks = []
    digest = hashlib.sha256()
    with path.open('rb',buffering=2**20) as f:
        for i in range(17501):
            pos = f.tell()
            raw = f.read(92)
            magic,n,st,ps = struct.unpack_from('>iiif',raw)
            size, = struct.unpack_from('>i',raw,88)
            assert magic==1995 and n==m["natoms"] and st==1000*i and ps==i*20 and size>0
            digest.update(raw)
            digest.update(f.read((size+3)//4*4))
            if ps in T:
                picks.append((pos,st,ps))
        assert f.tell()==m["bytes"] and digest.hexdigest()==m["sha256"]
    assert np.array_equal([p[2] for p in picks],T)
    with XTCFile(str(path),'r') as tr:
        for pos,st,ps in picks:
            tr._bytes_seek(pos)
            u=tr.read()
            assert u.step==st and u.time==ps and u.x.shape==(m["natoms"],3)
            b=np.diag(u.box).astype(float)
            assert np.isfinite(u.x).all() and np.array_equal(np.diag(b),u.box) and min(b)>10
            yield ps,u.x.astype(float),b

def sample(x,b,nw,i):
    y = x[:7200]
    w = x[7200:7200+nw]
    tree = cKDTree(w%b,boxsize=b)
    c = np.array([tree.query_ball_point(y%b,r,return_length=True,workers=1) for r in R])
    assert np.all(c[:-1]<=c[1:]) and c.max()<255
    for idx in (0,1,3,7,11,7199, (i*779+123)%7200):
        d = w-y[idx]
        d -= b*np.rint(d/b)
        assert np.array_equal(c[:,idx], ((d*d).sum(1)[None,:]<=R[:,None]**2).sum(1))
    chain = y.reshape(600,12,3)
    v = np.diff(chain[:,[1,0,6,7]],axis=1)
    v -= b*np.rint(v/b)
    a,h,z = v.transpose(1,0,2)
    p,q = np.cross(a,h),np.cross(h,z)
    phi=np.degrees(np.arctan2((np.cross(p,q)*h).sum(1)/np.linalg.norm(h,axis=1),(p*q).sum(1)))
    return c.reshape(3,600,12).astype('u1'),phi

def extract():
    import csv
    manifest = {}
    for r in (1,2,3):
        for k in (25,5):
            run=f"WFD_r{r}_k{k}"
            folder,m,nw=check_inputs(run,"bjb1" if r<=2 else "bjb2",k)
            cache=OLD/(run+".npz")
            with np.load(cache) as data:
                edges,ptr,times,angles=[data[name] for name in ('e','ptr','time_ps','phi')]
            with (OLD/(run+".f.tsv")).open() as f:
                graph=list(csv.DictReader(f,delimiter='\t'))
            counts,isolates,phi=[],[],[]
            for i,(ps,x,b) in enumerate(selected(folder/'md.xtc',m)):
                c,ang=sample(x,b,nw,i)
                j=int(ps//1000)
                assert times[j]==ps and np.allclose(ang,angles[j],atol=1e-5,rtol=0)
                e=edges[ptr[j]:ptr[j+1]]
                alone=np.ones(600,dtype=bool)
                alone[e//600]=alone[e%600]=False
                assert int(graph[j]["isolates"])==alone.sum() and float(graph[j]["t_ns"])*1000==ps
                counts.append(c)
                isolates.append(alone)
                phi.append(ang)
            out=D/(run+".npz")
            np.savez_compressed(out,t_ps=T,nm=R,water_count=counts,isolated=isolates,phi_deg=phi)
            manifest[run]=dict(natoms=m["natoms"],W=nw,NA=1323,CL=723,
                tpr_sha256=sha(folder/'md.tpr'),xtc_sha256=m["sha256"],xtc_header_frames=17501,
                decoded_frames=len(counts),brute_bead_checks=7*len(counts),
                p1_cache_sha256=sha(cache),npz_sha256=sha(out))
            print(run,len(counts),nw,flush=True)
    (D/'audit.json').write_text(json.dumps(dict(plan_sha256=sha(D/'PLAN.md'),
        code_sha256=sha(Path(__file__)),runs=manifest),indent=2)+'\n')

if __name__=='__main__':
    extract()
