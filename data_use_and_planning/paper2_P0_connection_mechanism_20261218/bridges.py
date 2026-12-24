"""Contact composition of the edges whose loss splits a cluster, against all edges of the same frames."""
from fine import *
from P0b.roles import classify,BIG
def annotate(c,x,box,nb,site,resid,cut):
    i,j=c//N,c%N
    coords=x.reshape(N,nb,3)
    w=coords[i,:,None,:]-coords[j,None,:,:];w-=box*np.rint(w/box)
    hit=(w*w).sum(3)<=cut**2
    def ok(m):
        return (np.sum(np.any(m,axis=2),axis=1)>=2)&(np.sum(np.any(m,axis=1),axis=1)>=2)
    check(ok(hit).all(),'qualified')
    def present(m):
        return np.any(hit&m,axis=(1,2))
    def any_pair(v):return v[:,None]|v[None,:]
    both=site[:,None]&site[None,:]
    dk=np.array([q[:3] in ('ASP','LYS') and '.SC' in q for q in resid])
    bb=np.array(['.BB' in q for q in resid])
    check(np.all(site.astype('i4')+dk+bb==1),'atom grouping')
    return dict(ring_ring=present(both),ring_any=present(any_pair(site)),DK_SC=present(any_pair(dk)),
                BB=present(any_pair(bb)),lost_no_DK_SC=~ok(hit&~any_pair(dk)),
                lost_no_ring_SC=~ok(hit&~any_pair(site)),lost_no_BB=~ok(hit&~any_pair(bb)))
def main():
    tr=pd.read_table(OUT/'trace.tsv').query('lo==500')
    sp=pd.read_table(D/'P0b/late/support.tsv').query('window=="500-700"')
    rows=[];detail=[]
    for run in runs:
        data=tr[tr.run==run];ts=set((data[data.big>0].t*1000).astype(int))
        nb,s,_,_=orig.mapping(run[:3]);a=np.zeros(nb,bool);a[s[0]+s[1]]=True
        names=labels(run,nb)
        with np.load(D/'cache'/(run+'.npz')) as f:
            c,g,ptr,u,v=[f[key] for key in ['code','g','ptr','u','v']]
        tally=Counter();pairs={i:set() for i in (55,60,65)}
        for ps,x,box in subframes(run,ts):
            h=ps//1000-350;sl=slice(ptr[h],ptr[h+1])
            for row in data[(data.t*1000==ps)&(data.big>0)].itertuples():
                k=round(row.nm*100);mask=(g[sl]&{55:1,60:2,65:4}[k])>0
                key=c[sl][mask];cut=np.array(classify(N,key))&BIG>0
                check(cut.sum()==row.big,'cut count')
                tab=annotate(key,x,box,nb,a,names,row.nm)
                if k==60:check(np.array_equal(tab['ring_ring'],u[sl][mask]>0),'ring')
                for idx in np.where(cut)[0]:
                    pairs[k].add(key[idx])
                    if k==60:
                        for q in (u,v):tally[int(q[sl][mask][idx])]+=1
                    detail.append(dict(run=run,ps=ps,nm=row.nm,i=int(key[idx]//N)+1,j=int(key[idx]%N)+1,
                                       **{name:int(val[idx])for name,val in tab.items()}))
                tally[k,'all']+=len(key)
                for name,val in tab.items():
                    tally[k,'all',name]+=int(val.sum());tally[k,'bridge',name]+=int(val[cut].sum())
        for label,t in [('shared',tally[3]),('unshared',tally[1]+tally[2])]:
            check(t==sp[(sp.run==run)&(sp.group==label)].bridge8.item(),'P0b overlap')
        for k in [55,60,65]:
            part=data[data.nm==k/100]
            for scope in ['bridge','all']:
                rows.append(dict(run=run,nm=k/100,scope=scope,frames=sum(part.big>0),whole_edges=part.n.sum(),
                                 tested=part.big.sum() if scope=='bridge' else tally[k,'all'],
                                 unique_bridge_pairs=len(pairs[k]),**{name:tally[k,scope,name] for name in
                                 ['ring_ring','ring_any','DK_SC','BB','lost_no_DK_SC','lost_no_ring_SC','lost_no_BB']}))
    pd.DataFrame(rows).to_csv(OUT/'bridge_profile.tsv',sep='\t',index=False)
    pd.DataFrame(detail).to_csv(OUT/'bridge_identity.tsv',sep='\t',index=False)
    print(len(detail),'bridges all cutoffs, P0b OK')
if __name__=='__main__':main()
