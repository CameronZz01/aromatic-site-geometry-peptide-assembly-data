"""Library calls and starting contacts of the check; molecule and bead indices start at zero."""
import os,sys,ctypes as ct,tempfile,subprocess
from pathlib import Path
from contextlib import contextmanager
from concurrent.futures import ProcessPoolExecutor
BASE=Path(__file__).resolve().parent
OLD=BASE.parents[1]/'paper2_P0P1_WFD_20261219/science/branch'
sys.path.insert(0,str(OLD))
from inputs import *
import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile,TRRFile
def bound():
    need(sha(BASE.parent/'SCOPE.md')=='599605cbb2770c91544dced1f7116657c9e7c22e69be8fc4cba63fa979115248','SCOPE')
    need(D==OLD and pins()==js(D/'start.json')['inputs'],'inputs changed')
    receipt=js(D/'readout.json')
    need(sha(D/'start.json')==receipt['start'] and sha(D/'core/checks.json')==receipt['checks'],'receipts')
    records=attach(static())
    checked=js(D/'core/checks.json')['sources']
    for r in records.values():
        r['checked']=checked[r['name']]
        need(r['files']==r['checked']['files'],r['name'])
    return records
def load_lib(lib):
    global kern
    kern=ct.CDLL(str(lib))
    kern.nearest.restype=ct.c_double
    kern.wet.restype=None
@contextmanager
def pool():
    with tempfile.TemporaryDirectory(dir=BASE) as td:
        lib=Path(td)/'calc.dylib'
        flags=['/usr/bin/clang++','-std=c++17','-O3','-ffp-contract=off','-dynamiclib','-I',str(CELL.parent)]
        subprocess.run(flags+[str(BASE/'direct.cpp'),str(D/'branch.cpp'),'-o',str(lib)],cwd=td,
            env={**os.environ,'TMPDIR':td,'CLANG_MODULE_CACHE_PATH':td},check=True)
        with ProcessPoolExecutor(max_workers=4,initializer=load_lib,initargs=(lib,)) as proc:
            yield proc
def ptr(x):
    need(x.flags.c_contiguous and x.dtype in (np.int32,np.float64,np.float32),'input')
    return ct.c_void_p(x.ctypes.data)
def check(f,n,ps):
    need(f.time==ps and f.step==50*ps and f.x.shape==(n,3) and f.x.dtype==np.float32 and np.isfinite(f.x).all(),ps)
    b=np.diag(f.box).astype('f8')
    need(np.array_equal(np.diag(b),f.box) and b.min()>10 and b.max()<100,'box')
    return b
def args(r):
    d=RAW/r['host']/'short'/r['name']
    mask=np.zeros(600,dtype='i4')
    mask[r['a']]=1;mask[r['b']]=2
    return d,mask
def physical(trr):
    return np.ascontiguousarray(trr.x[:7800].reshape(600,13,3)[:,:12,:].reshape(7200,3))
def nearest(x,b,mask):
    out=np.full(4,-1,'i4'); inside=np.zeros(600,'i4')
    dist=kern.nearest(ptr(x),ptr(b),ptr(mask),ptr(out),ptr(inside))
    sets=[np.flatnonzero((mask==s)&(inside>0)).tolist() for s in (1,2)]
    need(all(p in g for p,g in zip(out,sets)),dist)
    return dict(d=dist,i=int(out[0]),j=int(out[1]),p=int(out[2]),q=int(out[3]),A=sets[0],B=sets[1])
def initial_graph(x,b,mask):
    edges=np.empty(180000,'i4')
    comp,num,den=np.empty((3,600),'i4')
    n=kern.graph(ptr(b),ptr(x),ptr(edges),ptr(comp),ptr(num),ptr(den))
    for group in (1,2):
        inside=mask==group
        need(np.array_equal(inside,comp==comp[inside][0]),'t0 members')
    return [hashlib.sha256(array.tobytes()).hexdigest() for array in (edges[:n]//2,edges[:n])]
def string(ids):return ','.join(map(str,ids))
def initial(r):
    name=r['name']
    d,mask=args(r)
    for f in ('md.xtc','md.trr'):need(sha(d/f)==r['files'][f],(name,f))
    with XTCFile(str(d/'md.xtc'),'r') as xp, TRRFile(str(d/'md.trr'),'r') as tp:
        need(len(xp)==1251 and len(tp)==51,name)
        xt,tr=xp.read(),tp.read()
        b=check(xt,7200,0)
        need(tr.hasx and np.array_equal(b,check(tr,r['n'],0)),name)
        need(hashlib.sha256(xt.x.tobytes()+tr.x.tobytes()+b.tobytes()).hexdigest()==r['checked']['initial'],name)
        tx=physical(tr)
        delta=max(abs(tx-xt.x).ravel())
        need(delta<.00051,name)
        row=dict(name=name,xtc_sha=r['files']['md.xtc'],trr_sha=r['files']['md.trr'],compression_max_nm=float(delta))
        for tag,x in (('trr',tx),('xtc',xt.x)):
            info=nearest(x,b,mask)
            g,ga=initial_graph(x,b,mask)
            row.update({tag+'_'+k:(v if type(v)!=list else string(v)) for k,v in info.items()})
            row[tag+'_graph']=g;row[tag+'_graph_ar']=ga
        return row,tx,xt.x,b
def entry():
    arms=bound();rows=[]
    with pool() as proc:
        checks=dict(zip(arms,proc.map(initial,arms.values())))
    for name,r in arms.items():
        row,tx,xx,b=checks[name]
        ref,ty,xy,c=checks[r['mother']+'_v1_to25']
        need(np.array_equal(b,c),name)
        for tag,x,y in (('trr',tx,ty),('xtc',xx,xy)):
            delta=x.astype(float)-y
            delta-=np.rint(delta/b)*b
            row[tag+'_max_dist_ref_nm']=float(np.linalg.norm(delta,axis=1).max())
            for k in ['graph','graph_ar','i','j','p','q','A','B']:
                row[tag+'_match_'+k]=int(row[tag+'_'+k]==ref[tag+'_'+k])
        rows.append(row)
    tsv(BASE/'initial.tsv',rows)
    print('N',len(rows),flush=True)
    for k in rows[0]:
        if 'match_' in k:print(k,sum(row[k] for row in rows))
        if 'max_' in k:print(k,max(row[k] for row in rows))
if __name__=='__main__':entry()
