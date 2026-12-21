"""Original 350-ns frames, no new coordinates; near08 is missing (255)."""
from extract_graphs import *
def early(name):
    out=D/'early'/(name+'.npz')
    if out.exists():return
    f,=[q for q in csv.DictReader((B/'results/sources.tsv').open(),delimiter='\t') if q['source'].endswith('/'+out.name)]
    p=D.parents[1]/f['source']
    check(digest(p)==f['sha256'],name)
    with np.load(p) as z:
        t,ep,a,b,kp,key,s0,s1,shared=[z[k] for k in ['time_ps','eg_ptr','eg_u','eg_v','sk_ptr','sk_key','n_site0','n_site1','n_shared']]
    rows=[]
    ids=np.where(t>0)[0]
    check(np.array_equal(t[ids],np.arange(500,350000,1000)),'time')
    for h in ids:
        sl=slice(ep[h],ep[h+1]);e=np.sort(a[sl].astype('i4')*N+b[sl])
        r=key[kp[h]:kp[h+1]].astype('i4')
        m,n=r//1200,r%1200
        arom=m//2*N+n//2
        c=np.union1d(e,arom)
        g=np.zeros_like(c,'u1');g[np.searchsorted(c,e)]=2
        pos=np.searchsorted(c,arom)
        u,v=np.zeros((2,len(c)),dtype='u1')
        for x,y in [(u,m),(v,n)]:np.bitwise_or.at(x,pos,1<<(y%2))
        arr=(c,g,u,v,np.full_like(u,255))
        verify(arr,e,s0[h].astype(int)+s1[h]-shared[h],shared[h])
        rows.append(arr)
    save(out,t[ids]/1000,rows,f)
if __name__=='__main__':
    for name in runs:early(name)
