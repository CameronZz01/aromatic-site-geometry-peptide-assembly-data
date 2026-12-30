"""Second calculation of Section S57 with the rigid-probe kernel on subsets of the coordinates."""
from pathlib import Path
import sys, subprocess, tempfile, csv, math, statistics as st, importlib.util, ctypes as ct
import numpy as np
D=Path(__file__).resolve().parent
R=D.parent/'section_S55'
spec=importlib.util.spec_from_file_location('original',R/'replay_joint.py')
o=importlib.util.module_from_spec(spec); spec.loader.exec_module(o)
p=o.p
def read(name):
    with (D/'results'/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def same(a,b):
    if not math.isclose(float(a),float(b),abs_tol=1.e-11,rel_tol=0):
        raise ValueError((a,b))
def signchecks():
    arms={v['arm']:v for v in read('arms')}
    diffs=read('changes')
    stats=read('summary')
    assert len(arms)==24 and len(diffs)==24 and len(stats)==32
    for row in stats:
        c,m=row['contrast'],row['metric']
        a,b={'weak95':('k5_F','k25_F'),'weak80':('k5_N','k25_N'),
             'short25':('k25_N','k25_F'),'short5':('k5_N','k5_F')}[c]
        v=[float(arms[f's{i}_{a}'][m])-float(arms[f's{i}_{b}'][m]) for i in range(1,7)]
        for x,d in zip(v,[d for d in diffs if d['contrast']==c],strict=True): same(x,d[m])
        avg=st.mean(v)
        err=2.570581835636305*st.stdev(v)/math.sqrt(6)
        for k,q in zip(['mean_pp','lo','hi','minimum','maximum','nplus','nminus'],
                       [avg,avg-err,avg+err,min(v),max(v),sum(x>0 for x in v),sum(x<0 for x in v)]):
            same(row[k],q)
    for row in diffs:
        for k in ('P','R'):
            same(row['flip_'+k],int(float(row['S'])>0>float(row['A']) and float(row['A_'+k])<0))
    return arms
def verify():
    arms=signchecks()
    frames=read("frames")
    count=0
    with np.load(D/'results/counts_by_peptide.npz') as data:
        assert len(frames)==720 and set(data.files)==set(arms)
        for ai,arm in enumerate(sorted(arms)):
            H=data[arm]
            assert H.shape==(30,600,5) and np.all(H.sum(2)==384)
            for j,((x,L),(u,r)) in enumerate(zip(p.frame_set(arm),o.pat,strict=True)):
                f=frames[ai*30+j]
                assert f['arm']==arm and int(f['ps'])==50500+10000*j
                assert np.array_equal(H[j].sum(0),[int(f[k]) for k in ('open','P','R','both','self_block')])
                ref=o.refs[arm,j]
                assert H[j,:,:4].sum()==int(ref['self_open']) and H[j,:,0].sum()==int(ref['all_open'])
                xyz=x.astype(float).reshape(600,12,3)
                box=L.astype(float)
                i=(131*ai+47*j)%600
                d=xyz[:,p.A,None,:]-xyz[i,p.A,:]
                d-=box*np.rint(d/box)
                partner=np.linalg.norm(d,axis=3).min(axis=(1,2))<=.60
                for cls,idx in [(partner,2),(~partner,1)]:
                    cls[i]=False
                    selected=np.vstack((xyz[i],xyz[cls].reshape(-1,3)))
                    y=p.probe(selected,box,p.A,u,r)
                    assert (y[:,:,3]>=2).sum()==int(H[j,i,0]+H[j,i,idx]),(arm,j,i,idx)
                    count+=384
            a,P,Q,b,z=map(int,H.sum((0,1)))
            s=6912000-z
            for k,n in dict(S=s,A_P=a+Q,A_R=a+P,A=a).items():same(arms[arm][k],n/69120)
            for k,n in dict(P_only=P,R_only=Q,both=b,B=s-a).items():same(arms[arm][k],100*n/s)
    print('PASS S38 unmodified kernel, two subsets:',count,'path checks; full counts, arm means and 32 summaries')
if __name__=='__main__':
    if not __debug__:raise ValueError('do not disable assertions')
    with tempfile.TemporaryDirectory() as td:
        lib=Path(td)/'s38.so'
        subprocess.run(['c++','-std=c++17','-O3','-ffp-contract=off','-fPIC',
                        '-dynamiclib' if sys.platform=='darwin' else '-shared',str(o.R/'sweep.cpp'),'-o',str(lib)],check=True)
        p.kernel=ct.CDLL(str(lib)).run
        p.kernel.argtypes=[ct.c_int]*3+[ct.c_void_p]*6
        p.kernel.restype=None
        verify()
