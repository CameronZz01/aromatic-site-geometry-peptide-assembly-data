"""Extract edges, water contacts and energies of the branch runs; --test runs constructed controls."""
from inputs import *
import ctypes as ct, sys, tempfile, subprocess, time
from concurrent.futures import ProcessPoolExecutor
import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile,TRRFile

TS=np.arange(1251)*20
AR=[1,2,3,4,5,7,8,9]
COLS="direct n_links two n_arom parts_a parts_b largest_a largest_b".split()
def build(tmp):
    lib=Path(tmp)/'kernel.dylib'
    subprocess.run(['/usr/bin/clang++','-std=c++17','-O3','-ffp-contract=off','-dynamiclib',
        '-I',str(CELL.parent),str(D/'branch.cpp'),'-o',str(lib)],cwd=tmp,check=True)
    return lib
def init(lib):
    global kernel
    kernel=ct.CDLL(str(lib))
    kernel.water.restype=None
def ptr(a):
    need(a.flags.c_contiguous,'C layout')
    return ct.c_void_p(a.ctypes.data)
def graph(x,b,mask):
    x=np.ascontiguousarray(x,dtype=np.float32)
    out=np.empty(8,dtype='i4')
    e=np.empty(90000,dtype='i4')
    need(x.shape==(7200,3) and mask.dtype==np.int32 and mask.shape==(600,) and b.dtype==np.float64,'shape')
    n=kernel.branch(ptr(b),ptr(x),ptr(mask),ptr(out),ptr(e))
    need(out[1]==n and 0<=out[3]<=n<=90000 and out[2]*2<=n and out[0]==int(n>0),'cross edges')
    return out,e[:n].copy()
def water(x,b,mask):
    x=np.ascontiguousarray(x,dtype=np.float32)
    need(x.shape[1]==3 and len(x)>9846 and b.dtype==np.float64,'water input')
    w=np.empty((600,12),dtype='i4')
    kernel.water(ptr(b),ptr(x),ct.c_int(len(x)-9846),ptr(w))
    per_pep=(w[:,AR]>0).mean(axis=1)
    a,bw=[per_pep[mask==g].mean() for g in (1,2)]
    return [a,bw,(a+bw)/2,per_pep.mean()],w
def check_water(x,b,w):
    y=x.astype(float);h=y[7800:-2046]
    for i,j in ((0,1),(599,9),(117,3)):
        d=h-y[13*i+j];d-=np.rint(d/b)*b
        need(np.sum((d*d).sum(1)<=.36)==w[i,j],'water direct check')
def temp(path):
    with tempfile.TemporaryDirectory(dir=D) as td:
        sub=subprocess.run([str(GMX),'energy','-f',str(path),'-o','temperature.xvg','-xvg','none'],
             cwd=td,capture_output=True,text=True,input='Temperature\n0\n')
        need(sub.returncode==0,sub.stderr[-500:])
        a=np.loadtxt(Path(td)/'temperature.xvg')
    need(a.shape==(1251,2) and np.isfinite(a).all() and np.array_equal(a[:,0],TS),'thermal series')
    return a[:,1]
def validate(u,n,ps):
    need(u.time==ps and u.step==ps*50 and u.x.shape==(n,3) and np.isfinite(u.x).all(),('grid',ps))
    b=np.diag(u.box).astype(float)
    need(np.array_equal(u.box,np.diag(b)) and b.min()>10 and b.max()<100,'box')
    return b
def one(r):
    started=stamp()
    name=r['name'];a=RAW/r['host']/'short'/name
    for f,h in r['files'].items():need(sha(a/f)==h,(name,f))
    n=r['n'];mask=np.zeros(600,dtype='i4')
    mask[r['a']]=1;mask[r['b']]=2
    data=[];edges=[];wrows=[];boxes=[];errors=[]
    temperatures=temp(a/'md.edr')
    with XTCFile(str(a/'md.xtc'),'r') as xt, TRRFile(str(a/'md.trr'),'r') as tr:
        need(len(xt)==1251 and len(tr)==51,(name,'nframes'))
        for i,ps in enumerate(TS):
            u=xt.read()
            b=validate(u,7200,ps)
            boxes.append(b)
            row,e=graph(u.x,b,mask)
            data.append(row);edges.append(e)
            if i%25==0:
                f=tr.read()
                need(f.hasx and np.array_equal(b,validate(f,n,ps)),(name,ps))
                phys=f.x[:7800].reshape(600,13,3)[:,:12].reshape(-1,3)
                err=float(np.abs(phys-u.x).max())
                need(err<.00051,(name,ps,'TRR-XTC',err))
                errors.append(err)
                if i==0:
                    t0=hashlib.sha256(u.x.tobytes()+f.x.tobytes()+b.tobytes()).hexdigest()
                ww,w=water(f.x,b,mask)
                if i in (0,50,1250):check_water(f.x,b,w)
                wrows.append(ww)
    out=D/'core'/(name+'.npz')
    with out.open('xb') as fp:
        np.savez_compressed(fp,name=name,ps=TS,boxes=boxes,temperature=temperatures,w=wrows,
            data=data,fields=COLS,edge=np.concatenate(edges),offset=np.cumsum([0]+[len(e) for e in edges]))
    return dict(name=name,started=started,finished=stamp(),initial=t0,max_error_nm=max(errors),
                digest=sha(out),files=r['files'])
def run(lib,workers):
    need(1<=workers<=5,'1..5 workers')
    records=attach(static());bound=pins()
    (D/'core').mkdir()
    write(D/'start.json',dict(time=stamp(),inputs=bound,workers=workers,python=sys.version,
        mda=MDAnalysis.__version__,numpy=np.__version__,gmx_sha=sha(GMX),kernel_sha=sha(lib)))
    collected={}
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(lib,)) as pool:
        for i,row in enumerate(pool.map(one,records.values()),1):
            collected[row['name']]=row
            if i==1 or i%8==0:print(stamp(),i,'/96',flush=True)
    for name,r in records.items():
        mate=f"{r['mother']}_v{r['v']}_to{30-r['target']}"
        need(collected[name]['initial']==collected[mate]['initial'],name+' paired t0')
    need(pins()==bound,'inputs changed')
    write(D/'core/checks.json',dict(time=stamp(),start=sha(D/'start.json'),sources=collected))
def test(lib):
    init(lib);static()
    b=np.array([20.,21.,22.])
    mask=np.zeros(600,dtype='i4');mask[[0,2]]=1;mask[[1,3]]=2
    x=np.zeros((7200,3),dtype='f4')
    x[:]=np.stack(np.unravel_index(np.arange(600),(10,10,6)),axis=-1).repeat(12,0)*1.8+1
    x[:12]=[0.,0.,0.];x[12]=[19.5,0.,0.]
    need(graph(x,b,mask)[0][1]==0,'single shared right bead')
    x[13]=[19.6,0.,0.]
    need(graph(x,b,mask)[0].tolist()==[1,1,0,1,2,2,1,1],'aromatic PBC')
    x[1:12]=[5,5,5]
    need(graph(x,b,mask)[0][1]==0,'single shared left bead')
    x[10]=[0.,0.,0.]
    need(graph(x,b,mask)[0][3]==0,'nonaromatic')
    x[24:36]=[19.2,0.,0.]
    need(graph(x,b,mask)[0].tolist()==[1,2,0,1,2,2,1,1],'shared peptide')
    x[36:48]=[19.1,0.,0.]
    need(graph(x,b,mask)[0].tolist()==[1,3,1,2,2,1,1,2],'disjoint peptides')
    y=np.full((12000,3),12.,dtype='f4')
    y[:7800].reshape(600,13,3)[:,:12]=x.reshape(600,12,3)
    y[7800]=[19.51,0.,0.]
    w,c=water(y,b,mask)
    need(c[0,0]==1 and c[0,1]==0,'periodic water')
    check_water(y,b,c)
    t=time.perf_counter()
    for _ in range(60):graph(x,b,mask)
    print('Static identities, PBC, graph, water OK. Synthetic ms/frame:',(time.perf_counter()-t)*1000/60)
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=D) as td:
        lib=build(td)
        if sys.argv[1:]==['--test']:test(lib)
        elif len(sys.argv)==3 and sys.argv[1]=='--read':run(lib,int(sys.argv[2]))
        else:raise ValueError('use --test or --read WORKERS')
