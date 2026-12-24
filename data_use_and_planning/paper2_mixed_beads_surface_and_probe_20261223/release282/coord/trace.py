"""Replay branch graph observables from the original 20 ps WFD peptide trajectories.
Inputs: packed trajectories (WFD_20_trajectories.tar), numerical review ZIP.
No water reconstruction or parent reselection. No file is extracted by a supplied pathname.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
import sys, os, hashlib, json, tarfile, zipfile, csv, io, gzip, ctypes as ct, subprocess
for key in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:
    os.environ[key]="1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
D=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError('Validation requires standard assertions')
COLUMNS="direct n_links two n_arom parts_a parts_b largest_a largest_b".split()
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def ptr(a):return ct.c_void_p(a.ctypes.data)
def one(job):
    lib,tar,temp,r,members,ref=job
    name=r['run_id'][4:]
    k=ct.CDLL(lib)
    k.branch.restype=ct.c_int
    k.branch.argtypes=[ct.c_void_p]*5
    labels=np.zeros(600,dtype=np.int32)
    labels[members['a']]=1;labels[members['b']]=2
    assert len(members['a'])>=60 and len(members['b'])>=60 and set(members['a']).isdisjoint(members['b'])
    ref=np.asarray(ref,dtype=np.int32)
    assert ref.shape==(1251,8)
    loc,member=r['xtc_locator'].split('::')
    assert loc==tar.name and member.endswith('/'+r['run_id']+'/md.xtc')
    data=np.zeros_like(ref)
    edges=np.empty(600*599//2,dtype=np.int32)
    with TemporaryDirectory(dir=temp) as td:
        traj=Path(td)/'input.xtc'
        with tarfile.open(tar,'r:') as f:
            m=f.getmember(member)
            assert m.isfile() and m.size==int(r['xtc_bytes']) and m.size<60_000_000
            with f.extractfile(m) as stream:
                traj.write_bytes(stream.read())
        assert sha(traj)==r['xtc_sha256']
        with XTCFile(str(traj)) as frames:
            assert frames.n_atoms==7200 and len(frames)==1251
            for i,row in enumerate(data):
                fr=frames.read()
                b=np.ascontiguousarray(np.diag(fr.box),dtype=float)
                x=np.ascontiguousarray(fr.x,dtype=np.float32)
                assert x.shape==(7200,3) and np.isfinite(x).all() and abs(fr.time-20*i)<1.e-3
                assert b.shape==(3,) and np.all((b>5)&(b<80)) and np.array_equal(np.diag(b),fr.box)
                n=k.branch(ptr(b),ptr(x),ptr(labels),ptr(row),ptr(edges))
                assert n==row[1] and row[0]==int(n>0)
    if not np.array_equal(ref,data):
        pos=np.argwhere(ref!=data)[0]
        raise ValueError((name,int(pos[0])*20,COLUMNS[pos[1]],data[tuple(pos)],ref[tuple(pos)]))
    return (name,int(data[1:,0].sum()))
def main():
    tar=Path(sys.argv[1]).resolve(strict=True)
    book=Path(sys.argv[2]).resolve(strict=True)
    assert tar.name=='WFD_20_trajectories.tar' and sha(tar)=='0d2593a92ae641a3b80d4a61734008b840d5de912c63ba312f0fa3d249777959'
    assert sha(D/'legacy126.tsv')=='af0ad58e1d46a7eb4e201b5863248326624ef104870b6335714f0e232d6dda3d'
    assert sha(D/'branch.cpp')=='d1149553cb75bbd1f9eef0410b4f5e6129356b9ccc47bf21e81462c5c60a1767'
    assert sha(D/'cell.cpp')=='abb1b01622893319402e119e9a5a832b1696db57b6d37fe2ac71d69342216bc0'
    assert sha(book)=='4123c2b4f02eb0cf90712de5102ac184a9f9de55e48a402543fcecff047bb655'
    with (D/'legacy126.tsv').open() as h:
        items=[r for r in csv.DictReader(h,delimiter='\t') if r['group']=='20']
    with zipfile.ZipFile(book) as z:
        member=json.loads(z.read('branch/members.json'))
        arms=json.loads(z.read('branch/arms.json'))
        ref={a:[] for a in arms}
        for r in csv.DictReader(io.StringIO(gzip.decompress(z.read("branch/frames.tsv.gz")).decode()),delimiter='\t'):
            v=ref[r['name']]
            assert int(r['ps'])==20*len(v)
            v.append([int(r[c]) for c in COLUMNS])
    assert len(items)==len(arms)==96 and {r['run_id'][4:] for r in items}==set(ref)
    with TemporaryDirectory() as tmp:
        lib=str(Path(tmp)/'trace.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-ffp-contract=off','-fPIC','-dynamiclib' if sys.platform=='darwin' else '-shared',str(D/'branch.cpp'),'-o',lib],check=True)
        jobs=[(lib,tar,tmp,r,member[arms[r['run_id'][4:]]['arm']],ref[r['run_id'][4:]]) for r in items]
        with ProcessPoolExecutor(max_workers=4) as pool:
            hits=dict(pool.map(one,jobs))
    for target in (5,25):
        values=[n for name,n in hits.items() if name.endswith('_to'+str(target))]
        assert len(values)==48
        print(target,'ever linked',sum(n>0 for n in values),'mean occupancy (%)',100*sum(values)/48/1250)
    print("PASS: 96 XTC files, 120096 frames, eight graph fields per frame; t=0 excluded from reported occupancies.")
if __name__=='__main__': main()
