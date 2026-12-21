"""Independent exhaustive all-obstacle check with explicit periodic wrap."""
from probe import *
def check(x,L,t,u,r):
    y=probe(x,L,t,u,r)
    slow=np.zeros_like(y)
    for a,site in enumerate(t):
        for j,v in enumerate(u):
            start=x[site]+1.05*v+r[j]
            finish=x[site]+.55*v+r[j]
            d=finish-start
            # all 12 x N bead pairs; project onto segment using [0,1] parameter
            w=x[None,:,:]-start[:,None,:]
            w=(w+L/2)%L-L/2
            b=np.clip((w*d[:,None,:]).sum(2)/(d*d).sum(1)[:,None],0,1)
            m=np.linalg.norm(w-b[:,:,None]*d[:,None,:],axis=2)
            for k,(rows,cols) in enumerate([(1,True),(1,False),(12,True),(12,False)]):
                h=m[:rows,np.arange(len(x))//12==site//12] if cols else m[:rows]
                slow[a,j,k]=(h.min()>=np.array([.35,.40,.45])).sum()
    np.testing.assert_array_equal(y,slow)
    return y
if __name__=='__main__':
    # Endpoints >0.45, midpoint <0.40; across the right periodic face.
    L=np.array([15.,13.,12.])
    x=np.array([[14.5,1.,1.]]*12+[[.30,1.39,1.]]*12)
    u=np.array([[1.,0,0],[-1.,0,0]])
    r=np.zeros((2,12,3))
    y=check(x,L,[1],u,r)
    np.testing.assert_array_equal(y,[[[3,1,3,1],[3,3,3,3]]])
    r[1,8,:]=[1.60,0,0]
    y=check(x,L,[1],u,r)
    np.testing.assert_array_equal(y[0,1],[3,3,3,1])
    # Replicate first production frame orientation panel for the check.
    data={}
    for a in arms_order:
        with XTCFile(str(path(a)/'md.xtc'),'r') as src:
            src.seek(50500//20)
            f=src.read()
            data[a]=[(f.x.astype(float),np.diag(f.box).astype(float))]
    u,r=patterns(data)[0]
    x,L=data['s1_k5_N'][0]
    ids=T[[0,1,4,7,1777,4799]]
    y=check(x,L,ids,u[:12],r[:12])
    shifted=probe((x+L/3)%L,L,ids,u[:12],r[:12])
    np.testing.assert_array_equal(y,shifted)
    record(Q/'check.json',dict(timestamp=now(),synthetic='PASS',periodic_translation='PASS',real_trials=int(y.size//4),obstacles=7200,beads=12,agreement='exact in all four outputs, all three thresholds',counts=(y[:,:,:,None]>=np.arange(1,4)).sum((0,1)).tolist(),source=sha(Q/'check.py'),kernel=sha(Q/'sweep.dylib')))
    print('PASS')
