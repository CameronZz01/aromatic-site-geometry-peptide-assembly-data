"""Only in the 500-700 ns window. Compare per-network-edge chemistry in an identical frame."""
from bridges import *
from P0b.roles import TRIANGLE,BRIDGE
def compare():
    d=pd.read_table(OUT/'bridge_identity.tsv').query('nm==.60')
    rec=[]
    for run,g in d.groupby('run'):
        nb,arom,_,_=orig.mapping(run[:3]);names=labels(run,nb)
        a=np.zeros(nb,bool);a[arom[0]+arom[1]]=1
        with np.load(D/'cache'/(run+'.npz')) as f:
            c,flags,ptr=[f[k] for k in ['code','g','ptr']]
        for ps,x,box in subframes(run,set(g.ps)):
            h=ps//1000-350;sl=slice(ptr[h],ptr[h+1]);keys=c[sl][flags[sl]&2>0]
            roles=np.asarray(classify(N,keys))
            q=annotate(keys,x,box,nb,a,names,.6)
            y=x.reshape(N,nb,3)
            delta=y[keys//N,:,None]-y[keys%N,None,:];delta-=box*np.rint(delta/box)
            bead=((delta**2).sum(axis=-1)<=.36).sum(axis=(1,2))
            for item in g[g.ps==ps].itertuples():
                p,=np.where(keys==(item.i-1)*N+item.j-1)[0]
                check(roles[p]&BIG and all(v[p]==getattr(item,k) for k,v in q.items()),'class')
                for lvl in range(3):
                    valid=roles&BRIDGE==0
                    if lvl>=1:valid&=bead==bead[p]
                    if lvl>=2:valid&=roles&TRIANGLE==0
                    rec.append(dict(run=run,ps=ps,i=item.i,j=item.j,n_bead=bead[p],level=lvl,n_control=sum(valid),
                                    **{k:int(v[p])for k,v in q.items()},
                                    **{'ctrl_'+k:np.mean(v[valid])if valid.any() else None for k,v in q.items()}))
    tab=pd.DataFrame(rec);check(len(tab)==3*len(d),'coverage')
    tab.to_csv(OUT/'edge_controls.tsv',sep='\t',index=False,na_rep='NA')
    for (s,l),z in tab.groupby([tab.run.str[:3],'level']):
        ok=z[z.n_control>0]
        print(s,l,len(ok),'of',len(z),'ctrl aromatic,DK',ok.ctrl_ring_ring.mean(),ok.ctrl_DK_SC.mean())
def audit_early():
    tr=pd.read_table(OUT/'trace.tsv').query('nm==.60 and lo>0')
    s=pd.concat([pd.read_table(D/'P0b'/p/'support.tsv') for p in ('early','late')])
    o=[]
    for (run,lo),g in tr.groupby(['run','lo']):
        t=s[(s.run==run)&s.window.str.startswith(str(lo)+'-')];n=t.bridge8.sum()
        check(len(t)==2 and n%2==0 and 0<=n<=2*g.big.sum(),'role')
        o.append(dict(run=run,seq=run[:3],arm=run[-1],lo=lo,E=g.n.sum(),arom_E=t.edge.sum()//2,
                      cuts=g.big.sum(),arom_cuts=n//2))
    frame=pd.DataFrame(o)
    frame.to_csv(OUT/'bridge_windows.tsv',sep='\t',index=False)
    print(frame.groupby(['seq','lo','arm'])[['E','arom_E','cuts','arom_cuts']].sum())
if __name__=='__main__':audit_early();compare()
