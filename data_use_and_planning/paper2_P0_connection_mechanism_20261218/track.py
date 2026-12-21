"""Track two labelled sets, not rank identities. All probabilities descriptive, windows never crossed."""
from extract_graphs import *
import itertools
import pandas as pd
from scipy.sparse import csr_matrix,csgraph
from collections import Counter
from functools import lru_cache
V=D.parent/'paper2_manuscript_v0.23.3'
OUT=D/'P0a'
WINDOWS=[(0,50),(50,350),(350,500),(500,700)]
def get_frames(run,phase,bit):
    orig_t=0 if phase=='early' else 350
    with np.load(D/phase/(run+'.npz')) as f:
        t,ptr,c,g,u,v,m=[f[key] for key in ['t','ptr','code','g','u','v','near08']]
    check(np.array_equal(t,np.arange(orig_t,orig_t+350)+.5) and len(ptr)==351 and ptr[0]==0 and ptr[-1]==len(c),'grid')
    a=[]
    for h,tm in enumerate(t):
        z=slice(ptr[h],ptr[h+1]);e=np.ascontiguousarray(c[z][g[z]&bit!=0],dtype='i4')
        lab=np.empty(N,'i4');vals=np.empty(10,'i8')
        check(orig.L.snapshot(N,len(e),e.ctypes.data,lab.ctypes.data,vals.ctypes.data)==0,'kernel')
        i,j=e//N,e%N
        if bit==2 or h%20==0:
            cc,ids=csgraph.connected_components(csr_matrix((np.ones(len(e)),(i,j)),shape=(N,N)),directed=False)
            check(cc==vals[2] and np.array_equal(np.unique(lab,return_inverse=True)[1],ids),'cc')
        bins=np.bincount(lab,minlength=N)
        p,q=np.argsort(-bins,kind='stable')[:2]
        check(vals[0]==bins[p] and vals[1]==bins[q],'sizes')
        arm=dict(t=tm,lab=lab,p=p,q=q,xi=i,xj=j,n=len(e),l1=bins[p],l2=bins[q],nc=vals[2],bridges=vals[8],big=vals[9],closure=vals[7]/vals[6],degree=len(e)*2/N)
        if phase!='early':
            arm.update(k=c[z],near=m[z])
        a.append(arm)
    return a
def co(lab,a,b):
    """≥80% from each old component in one now, independently of shared nodes' contact."""
    j=np.bincount(lab[a]);q=j.argmax()
    return int(5*j[q]>=4*len(a) and 5*np.sum(lab[b]==q)>=4*len(b))
def cross(z,left,right):
    i,j=z['xi'],z['xj']
    m=left[i]&right[j];n=left[j]&right[i]
    a=np.r_[i[m],j[n]];b=np.r_[j[m],i[n]]
    return len(a),len(np.unique(a)),len(np.unique(b))
def opportunity(block,h):
    z=block[h];left=z['lab']==z['p'];right=z['lab']==z['q']
    a,b=np.flatnonzero(left),np.flatnonzero(right)
    near08=near1=None
    if 'k' in z:
        i=z['k']//N;j=z['k']%N
        m=(left[i]&right[j])|(left[j]&right[i])
        near08=int(np.any(z['near'][m]));near1=int(np.any(m))
    fut=block[h+1:h+11]
    y=[co(f['lab'],a,b) for f in fut]
    ne,na,nb=cross(fut[0],left,right)
    return dict(t=z['t'],n1=len(a),n2=len(b),close08=near08,close10=near1,
                join1=y[0],first_join=y.index(1)+1 if sum(y) else None,by10=max(y),
                through5=min(y[:5]),through10=min(y),at10=y[-1],
                direct1=ne,ends1a=na,ends1b=nb,multi1=int(min(na,nb)>=2),co_bits=''.join(map(str,y)))
def streaks(bits):
    return [len(list(g)) for b,g in itertools.groupby(bits) if b]
def tabulate(block):
    one=np.array([z['l1']==600 for z in block])
    x=np.array([z['big']>0 for z in block])
    stats={key:np.mean([z[key] for z in block])for key in ['l1','l2','nc','closure','degree']}
    return dict(frames=len(block),**stats,full=one.sum(),cut_full=(one&x).sum(),
                into_full=(one[1:]&~one[:-1]).sum(),out_full=(one[:-1]&~one[1:]).sum(),
                longest_full=max(streaks(one),default=0),two60=sum(int(z['l2']>=60)for z in block),
                two120=sum(int(z['l2']>=120)for z in block))

def rate(a,b):return a/b if b else None
def reduce_opp(rows):
    def count(key):return sum(q[key] for q in rows)
    f=count("join1")
    return dict(origin=len(rows),by10=count("by10"),join1=f,through5=count("through5"),through10=count("through10"),
                at10=count("at10"),pjoin1=rate(f,len(rows)),p5_if1=rate(count('through5'),f),
                direct_given1=sum(r['direct1']>0 and r['join1'] for r in rows),
                multi_given1=sum(r['multi1']*r['join1'] for r in rows),
                direct_nojoin=sum(int(r['direct1']>0 and not r['join1']) for r in rows))
def build():
    series=[];roll=[];opp=[];counts=[]
    reference=pd.read_table(V/'tables/p1/frames.tsv')
    for run in runs:
        ft=reference.loc[reference.run.eq(run)].sort_values('i')
        check(len(ft)==700,run)
        for cut,bit in [(60,2),(55,1),(65,4)]:
            trace=(get_frames(run,'early',bit) if bit==2 else [])+get_frames(run,'cache',bit)
            if bit==2:
                for k,c in [('t','t_ns'),('l1','largest'),('l2','second'),('nc','components'),('n','edges'),('bridges','bridges'),('big','bulk_bridges'),('closure','transitivity')]:
                    check(np.allclose([z[k] for z in trace],ft[c].values,atol=1e-9,rtol=0),(run,k))
            for lo,hi in WINDOWS:
                block=[z for z in trace if lo<=z['t']<hi]
                if not block:continue
                check(len(block)==hi-lo,run)
                name=dict(run=run,seq=run[:3],arm=run[-1],start=int(run[-3]),nm=cut/100,lo=lo,hi=hi)
                roll.append(dict(**name,**tabulate(block)))
                for z in block:
                    series.append(dict(**name,**{k:z[k] for k in ['t','l1','l2','nc','n','degree','closure','bridges','big']}))
                rows=[opportunity(block,h)for h in range(len(block)-10) if block[h]['l2']>=60]
                opp.extend([dict(**name,**r)for r in rows])
                for size in [60,120]:
                    pool=[q for q in rows if q['n2']>=size]
                    for split in (['any'] if hi<=350 else ['any','close08','close10']):
                        for flag in ([None] if split=='any' else [0,1]):
                            group=pool if flag is None else [q for q in pool if q[split]==flag]
                            counts.append(dict(**name,threshold=size,group=split if flag is None else split+'_'+str(flag),
                                               **reduce_opp(group)))
        print(run,'ok',flush=True)
    OUT.mkdir(exist_ok=True)
    for k,a in [('trace',series),('summary',roll),('opportunities',opp),('counts',counts)]:
        pd.DataFrame(a).to_csv(OUT/(k+'.tsv'),sep='\t',na_rep='NA',index=False,float_format='%.10g')
if __name__=='__main__':
    build()
