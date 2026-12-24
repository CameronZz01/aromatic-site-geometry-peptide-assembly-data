"""Additional replay: verify U, I and G for 24 distance-restrained arms and 18 grid files.
Never extracts into the data folders. Supply WFD_19_trajectories.tar, Original (r1_A.xtc etc.)
and mixed (WFD_Q5_SC4_r1_A.xtc etc.) grid folders and the numerical ZIP, in that order.
"""
from pathlib import Path
import hashlib,sys,tarfile,zipfile,csv,io,os,shutil,subprocess,ctypes as ct
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
for key in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:
    os.environ[key]="1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
D=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Run without -O')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ptr(a):return ct.c_void_p(a.ctypes.data)
def one(job):
    lib,tmp,base,name,member,digest,kind,expected=job
    mod=ct.CDLL(lib)
    mod.graph.argtypes=[ct.c_void_p]*6
    mod.graph.restype=ct.c_int
    edges=np.empty(600*599//2,dtype=np.int32)
    lab,num,den=[np.empty(600,dtype=np.int32) for _ in range(3)]
    ref=np.array(expected)
    with TemporaryDirectory(dir=tmp) as work:
        if kind=='restrained':
            path=Path(work)/'data.xtc'
            with tarfile.open(base,'r:') as tar:
                m=tar.getmember(member)
                assert m.isfile() and m.size<600000000
                with tar.extractfile(m) as src,path.open('xb') as dst:shutil.copyfileobj(src,dst,1024*1024)
        else:path=base/(name+'.xtc')
        assert sha(path)==digest
        values=[]
        with XTCFile(str(path)) as f:
            assert (len(f),int(f.n_atoms>=7200))==({'restrained':17501,'native':352,'mixed':350}[kind],1)
            for ps in range(50500,350000,1000):
                index=ps//20 if kind=='restrained' else ps//1000+int(kind=='native')
                f.seek(index)
                fr=f.read()
                b=np.ascontiguousarray(np.diag(fr.box),dtype=float)
                x=np.ascontiguousarray(fr.x[:7200],dtype=np.float32)
                assert x.shape==(7200,3) and np.isfinite(x).all() and abs(fr.time-ps)<.001
                assert np.all((b>5)&(b<80)) and np.array_equal(np.diag(b),fr.box)
                mod.graph(ptr(b),ptr(x),ptr(edges),ptr(lab),ptr(num),ptr(den))
                values.append((den.sum(),num.sum(),np.bincount(lab).max()))
    y=np.array(values)
    if kind=='restrained':
        assert ref.shape==(6,3)
        y=y.reshape(6,50,3).mean(1)/600
        assert np.max(abs(y-ref))<1e-10,(name,np.max(abs(y-ref)))
    else:assert ref.shape==(300,3) and np.array_equal(y,ref),name
    return name

def main():
    tar,native,mixed,book=map(Path,sys.argv[1:])
    assert sha(tar)=='d5f2988aedf17bcedd14a28ae9c901e70d6bbc6731c48c4413693cbd3427fd49'
    assert sha(D/'legacy126.tsv')=='af0ad58e1d46a7eb4e201b5863248326624ef104870b6335714f0e232d6dda3d'
    assert sha(D/'original_grid.tsv')=='70c0a214d73c964e11d7e13343240607eb3cdabdc49d4492ee0794bfd129df7c'
    assert sha(D/'cell.cpp')=='abb1b01622893319402e119e9a5a832b1696db57b6d37fe2ac71d69342216bc0'
    assert sha(book)=='4123c2b4f02eb0cf90712de5102ac184a9f9de55e48a402543fcecff047bb655'
    def read(s):return list(csv.DictReader(io.StringIO(s),delimiter='\t'))
    with zipfile.ZipFile(book) as z:
        def rows(k):return read(z.read(k+'.tsv').decode())
        grid=rows('mixed/source_frames')
        refs=rows('time/restrained')
        primary=rows('time/diagonal')
        ex=rows('time/mixed')
    def gridref(a):return [[int(r[k]) for k in ['U','I','L_all']] for r in sorted(a,key=lambda t:int(t['t_ps']))]
    with TemporaryDirectory() as tmp:
        lib=str(Path(tmp)/'graph.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-ffp-contract=off','-fPIC','-dynamiclib' if sys.platform=='darwin' else '-shared',str(D/'cell.cpp'),'-o',lib],check=True)
        jobs=[]
        for row in read((D/'legacy126.tsv').read_text()):
            if row['group']!='19':continue
            name=row['run_id'][4:]
            data=[[float(q[k]) for k in ['U_all','I_all','G']] for q in refs if q['arm']==name]
            jobs.append((lib,tmp,tar,name,row['xtc_locator'].split('::')[1],row['xtc_sha256'],'restrained',data))
        for row in read((D/'original_grid.tsv').read_text()):
            name=Path(row['file']).stem
            data=gridref(r for r in primary if r['model']=='native' and float(r['r_nm'])==.60 and int(r['t_ps'])>=50500 and r['arm']==name[-1] and r['start']==name[1])
            jobs.append((lib,tmp,native,name,None,row['sha256'],'native',data))
        for row in grid:
            name=row['arm']
            jobs.append((lib,tmp,mixed,name,None,row['grid_sha256'],'mixed',gridref(r for r in ex if r['arm']==name)))
        assert len(jobs)==42
        with ProcessPoolExecutor(max_workers=4) as pool: assert len(set(pool.map(one,jobs)))==42
    print('PASS: 24 restrained XTC x six blocks; 6 original + 12 crossed grids x 300 frames. U, I and G at 0.60 nm only.')
if __name__=='__main__':main()
