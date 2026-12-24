"""Same-start WFD: the footprint is defined once, before any target comparison.
Original run IDs, native tpr/trajectory identities, and six-packing unit are required.
"""
import os, sys, csv, json, itertools, statistics, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
D=Path(__file__).resolve().parent
src=D.parent/'paper2_P0P1_WFD_20261219'/'science/branch'
sys.path.insert(0,str(src))
import inputs as inp
import numpy as np
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import TRRFile,XTCFile
assert __debug__
AR=[1,2,3,4,5,7,8,9]
names=['both','one','neither','unlinked']
definitions=['nearest','patch']
def startkeys(x,b,A,B):
    u=(np.array(A)[:,None]*12+np.arange(12)).ravel()
    v=(np.array(B)[:,None]*12+np.arange(12)).ravel()
    t=cKDTree(x[v]%b,boxsize=b)
    idx=t.query_ball_point(x[u]%b,1.00000001)
    near=[]
    for i,js in zip(u,idx):
        for j in v[js]:
            z=x[i]-x[j];z-=b*np.rint(z/b)
            q=float(z@z)
            if q<=1:near.append((q,int(i//12),int(j//12),int(i%12),int(j%12)))
    d,i,j,a,c=min(near)
    assert .0<d<=.802**2
    return dict(distance=float(np.sqrt(d)),beads=[a,c],nearest=[[i],[j]],
                patch=[sorted({q[k] for q in near}) for k in (1,2)])
def read0(w,ref):
    with TRRFile(str(w/'md.trr'),'r') as f:
        fr=f.read()
        assert fr.time==0 and fr.hasx
        x=fr.x[:7800].reshape(600,13,3)[:,:12].reshape(-1,3)
        b=np.diag(fr.box).astype(float)
        assert np.array_equal(fr.box,np.diag(b))
        coord=hashlib.sha256(fr.x.tobytes()+b.tobytes()).hexdigest()
    with XTCFile(str(w/'md.xtc'),'r') as f:
        g=f.read()
        assert g.time==0 and np.array_equal(g.box,fr.box)
        assert np.max(abs(x-g.x))<=.00051
    assert hashlib.sha256(g.x.tobytes()+fr.x.tobytes()+b.tobytes()).hexdigest()==ref
    return x.astype(float),g.x.astype(float),b,coord
def getwater(fr,m,keys):
    box=np.diag(fr.box).astype(float)
    assert fr.hasx and fr.x.shape==(m['n'],3) and np.array_equal(fr.box,np.diag(box))
    water=fr.x[7800:-2046].astype(float)
    t=cKDTree(water%box,boxsize=box)
    arom=fr.x[:7800].reshape(600,13,3)[:,AR,:].astype(float)
    near=(t.query(arom.reshape(-1,3)%box,workers=1,distance_upper_bound=.6000001)[0]<=.6).reshape(600,8).mean(1)
    return [float(np.mean([near[s].mean() for s in z])) for z in (keys['nearest'],keys['patch'],[m['a'],m['b']])]
def classify(e,o,A,B):
    sel=np.zeros((2,600),bool);sel[0,A]=True;sel[1,B]=True
    x,y=np.divmod(e//2,600)
    score=sel[0,x].astype(int)+sel[1,y].astype(int)
    s=np.zeros(1251,dtype=int)-1
    np.maximum.at(s,np.repeat(np.arange(1251),np.diff(o)),score)
    return 2-s[1:]
def compute(job):
    mother,arms,sources=job
    ref=next(t for t in arms if t['target']==25 and t['v']==1)
    ta=inp.RAW/ref['host']/'short'/ref['name']
    x,y,b,h=read0(ta,sources[ref['name']]['initial'])
    k0=startkeys(x,b,ref['a'],ref['b'])
    kx=startkeys(y,b,ref['a'],ref['b'])
    result=[]
    for m in arms:
        name=m['name'];w=inp.RAW/m['host']/'short'/name
        fp=src/'core'/(name+'.npz')
        bound=sources[name]
        assert inp.sha(fp)==bound['digest'] and inp.sha(w/'md.trr')==m['files']['md.trr']==bound['files']['md.trr']
        assert inp.sha(w/'md.xtc')==m['files']['md.xtc']==bound['files']['md.xtc']
        z,_,b1,h1=read0(w,bound['initial'])
        assert h1==h and np.array_equal(x,z) and np.array_equal(b,b1),(mother,name,'not identical starting coordinates')
        with np.load(fp,allow_pickle=False) as f:
            e,o,d,wb=f['edge'],f['offset'],f['data'],f['w']
            assert np.array_equal(f['ps'],np.arange(1251)*20)
            assert not d[0,0] and o[0]==0 and o[-1]==len(e)
            assert np.array_equal(d[:,1],np.diff(o))
            assert np.all(np.isin((e//2)//600,m['a'])) and np.all(np.isin((e//2)%600,m['b']))
        first=np.flatnonzero(d[1:,0])
        details={}
        for mode in definitions:
            c=classify(e,o,*k0[mode])
            assert np.array_equal(c<3,d[1:,0]>0)
            details[mode]={'first':names[c[first[0]]] if len(first) else 'unlinked',
                  **dict(zip(names,np.bincount(c,minlength=4).tolist()))}
        with TRRFile(str(w/'md.trr'),'r') as f:
            assert len(f)==51
            raw=[]
            for t in range(51):
                fr=f.read()
                assert fr.time==t*500
                raw.append(getwater(fr,m,k0))
        assert np.allclose(np.array(raw)[:,2],wb[:,2],rtol=0,atol=1.e-11)
        result.append(dict(arm=name,mother=mother,packing=m['start'],source=m['source'],target=m['target'],band=m['band'],velocity=m['v'],
          first_ps=20*int(first[0]+1) if len(first) else None,direct=int(len(first)),**details,water=raw))
    return dict(mother=mother,A=len(ref['a']),B=len(ref['b']),reference=h,full=k0,xtc=kx,arms=result)

if __name__=='__main__':
    assert inp.sha(D/'SCOPE.md')=='599605cbb2770c91544dced1f7116657c9e7c22e69be8fc4cba63fa979115248'
    cp=src/'core/checks.json'
    assert inp.sha(cp)=='d6873e03581733b42a6c4c25e9265d1c0b0e3acb1253298abac20ef711428e38'
    jobs=inp.attach(inp.static())
    sources=inp.js(cp)['sources']
    groups={}
    for m in jobs.values():groups.setdefault(m['mother'],[]).append(m)
    assert len(groups)==24 and all(len(g)==4 for g in groups.values())
    results=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for data in pool.map(compute,[(a,b,sources) for a,b in sorted(groups.items())]):
            results.append(data);print('ok',data['mother'],flush=True)
    inp.write(D/'raw.json',results)
    inp.write(D/'meta.json',dict(scope=inp.sha(D/'SCOPE.md'),checks=inp.sha(cp),code=inp.sha(Path(__file__)),raw=inp.sha(D/'raw.json')))
