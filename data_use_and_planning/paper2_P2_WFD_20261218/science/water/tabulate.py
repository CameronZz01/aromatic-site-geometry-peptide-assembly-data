"""Tables of water contacts, their sensitivity checks and the breakdown by component size."""
from read_water import *
import pandas as pd
from collections import Counter
from itertools import product
groups={'aromatic':AR,'Trp':[1,2,3,4,5],'Phe':[7,8,9],'without_Trp4':[1,2,4,5,7,8,9],
        'BB':[0,6,10],'Asp':[11],'all':list(range(12))}
bands={'1':(1,1),'2-5':(2,5),'6-20':(6,20),'21-100':(21,100),'101-600':(101,600)}
K=[5,25]
B=['N','F']
def save(name,data):
    df=pd.DataFrame(data)
    with (D/(name+'.tsv')).open('x') as out:df.to_csv(out,index=False,sep='\t',na_rep='NA',lineterminator='\n')
    return df
def input_data():
    ext=j(D/'extraction.json')
    need(ext['inputs']==pins,'extraction pins')
    by={a['arm']:a for a in ext['arms']}
    need(set(by)==set(ARMS),'arm list')
    for arm in ARMS:
        p=D/(arm+'.npz')
        need(by[arm]['sha256']==sha(p) and by[arm]['script']==sha(D/'read_water.py'),'water cache')
        with np.load(p) as d:
            need(np.array_equal(d['t_ps'],T) and np.array_equal(d['i'],I) and np.array_equal(d['r_nm'],R),'stored grid')
            q=I%10==0
            c=d['water_count'][q]
            w=d['w'][q]
            need(np.array_equal(w,(c[:,1][:,:,AR]>0).mean(2)) and np.array_equal(d['n'][q],c[:,1][:,:,AR].mean(2)),'W/n')
        need(c.shape==(30,3,600,12) and w.shape==(30,600),'primary dimensions')
        yield arm,c,w
def report():
    rows=[];sens=[];frames=[]
    for arm,c,w in input_data():
        geom=V/'geometry'/(arm+'.json')
        need(sha(geom)==receipt['sha256'][str(geom.relative_to(P))],'geometry binding')
        ref=j(geom)
        row={'arm':arm,'W':float(w.mean(1).mean()),'phi_in30_xtc':ref['water30']['phi_within_30deg_fraction']}
        for g,ix in groups.items():
            for z,r in enumerate(R):
                sub=c[:,z][:,:,ix]
                hits=(sub>0).sum((1,2))
                counts=sub.sum((1,2))
                den=600*len(ix)
                water=(hits/den).mean()
                per=(counts/den).mean()
                if g=='aromatic' and z==1:need(abs(row['W']-water)<1e-14,'W check')
                row[g+'_W_'+str(round(r*100))]=water
                row[g+'_n_'+str(round(r*100))]=per
                sens.append(dict(arm=arm,group=g,r_nm=r,W=water,n=per))
                for ix_t,ps in enumerate(T[I%10==0]):
                    frames.append(dict(arm=arm,group=g,r_nm=r,t_ps=ps,beads=den,hit_beads=hits[ix_t],water_pairs=counts[ix_t],
                       W=hits[ix_t]/den,n=counts[ix_t]/den,phi_in30_xtc=ref['water_by_ps'][str(ps)]['phi_within_30deg_fraction']))
        rows.append(row)
    out=save('arm',rows)
    save('beads',frames)
    need(len(out)==24 and len(frames)==24*30*3*7,'arm lengths')
    stat=pd.DataFrame(sens).set_index(['arm','group','r_nm'])
    v=[]
    for i,g,r in product(range(1,7),groups,R):
        a=lambda k,b:stat.loc[(f's{i}_k{k}_{b}',g,r),:]
        a5N,a5F,a25N,a25F=[a(k,b) for k,b in product(K,B)]
        for name,x in [('N:k5-k25',a5N-a25N),('F:k5-k25',a5F-a25F),
                ('k5:N-F',a5N-a5F),('k25:N-F',a25N-a25F),('mean:N-F',(a5N-a5F+a25N-a25F)/2)]:
            v.append(dict(start=i,group=g,r_nm=r,contrast=name,W_pp=100*x['W'],n=x['n']))
    tab=save('sensitivity_pairs',v)
    save('sensitivity_means',tab.groupby(['group','r_nm','contrast'],sort=False)[['W_pp','n']].mean().reset_index())
    print('bead and sensitivity checks pass',flush=True)
def size_per_arm(arm,c,w):
    p=D.parent/'core'/(arm+'.npz')
    bind,=[q for q in j(p.parent/'checks.json')['sources'] if q['arm']==arm]
    need(sha(p)==bind['digest'],'core signature')
    with np.load(p) as d:
        comp=d['comp']
        need(np.array_equal(d['time_ps'],50500+1000*np.arange(300)),'core time axis')
        need(comp.shape==(300,600),'comp shape')
        need(comp.dtype.kind in 'iu' and comp.min()>=0 and comp.max()<600,'comp id')
        need(np.all(np.take_along_axis(comp,comp,axis=1)==comp) and np.all(comp<=np.arange(600)),'comp labels')
    byframe=[];hist=[];mono=[]
    for t,labels in enumerate(comp[::10]):
        ps=50500+10000*t
        block=t//5+1
        m=np.bincount(labels,minlength=600)
        h=Counter(m[m>0].tolist())
        need(sum(s*n for s,n in h.items())==600,'sizes')
        hist.extend(dict(arm=arm,t_ps=ps,block=block,size=s,components=h[s],chains=h[s]*s) for s in sorted(h))
        wc=np.bincount(labels,weights=w[t],minlength=600)
        for band,(lo,hi) in bands.items():
            group=(m>=lo)&(m<=hi)
            mask=group[labels]
            ng=group.sum();nc=mask.sum()
            need(nc==m[group].sum(),'component membership')
            chain_avg=w[t,mask].mean() if nc else np.nan
            group_avg=(wc[group]/m[group]).mean() if ng else np.nan
            byframe.append(dict(arm=arm,t_ps=ps,block=block,band=band,chains=nc,components=ng,
                                chain_W=chain_avg,group_W=group_avg))
            if band=='1':
                for typ,ix in groups.items():
                    for z,r in enumerate(R):
                        sub=c[t,z,mask][:,ix]
                        mono.append(dict(arm=arm,t_ps=ps,group=typ,r_nm=r,chains=nc,beads=sub.size,hit_beads=np.count_nonzero(sub),water_pairs=sub.sum(),
                          W=(sub>0).mean() if nc else np.nan,n=sub.mean() if nc else np.nan))
    return byframe,hist,mono
def bysize():
    allfr=[];allhist=[];allmono=[];sources={}
    for arm,c,w in input_data():
        rows,hist,mono=size_per_arm(arm,c,w)
        allfr+=rows;allhist+=hist;allmono+=mono
        sources[arm]=sha(D.parent/'core'/(arm+'.npz'))
    fr=save('size_frames',allfr)
    save('size_hist',allhist)
    mono=save('isolated_frames',allmono)
    mono=mono.groupby(['arm','group','r_nm'],sort=False).agg(frames=('W','count'),chains=('chains','sum'),W=('W','mean'),n=('n','mean'))
    save('isolated_arm',mono.reset_index())
    need(len(fr)==24*30*5 and len(mono)==24*7*3,'strata count')
    def stats(g):
        active=g[g.chains>0]
        return dict(frames=len(active),components=int(g.components.sum()),chains=int(g.chains.sum()),
                  blocks=';'.join(map(str,sorted(active.block.unique()))) or 'NA',
                  chain_W=active.chain_W.mean(),group_W=active.group_W.mean())
    levels=[];pairs=[]
    for block,period in [(0,fr)]+list(fr.groupby('block')):
        mats=dict(list(period.groupby(['arm','band'])))
        for (arm,band),g in mats.items():
            levels.append(dict(arm=arm,block=block,band=band,**stats(g)))
        for i,band in product(range(1,7),bands):
            for name,l,r in [('N:k5-k25','k5_N','k25_N'),('F:k5-k25','k5_F','k25_F'),
                             ('k5:N-F','k5_N','k5_F'),('k25:N-F','k25_N','k25_F')]:
                left,right=[mats[(f's{i}_{u}',band)].reset_index(drop=True) for u in (l,r)]
                need(left.t_ps.equals(right.t_ps),'time alignment')
                mask=(left.chains>0)&(right.chains>0)
                sl,sr=stats(left[mask]),stats(right[mask])
                q=dict(start=i,block=block,band=band,contrast=name,common_frames=int(mask.sum()),
                       t_ps=';'.join(map(str,left.t_ps[mask])) or 'NA',covered_blocks=sl['blocks'])
                q.update({'left_'+x:sl[x] for x in ['components','chains','chain_W','group_W']})
                q.update({'right_'+x:sr[x] for x in ['components','chains','chain_W','group_W']})
                for k in ('chain_W','group_W'):
                    q[k+'_pp']=100*(left.loc[mask,k]-right.loc[mask,k]).mean()
                pairs.append(q)
    lv=save('size_levels',levels)
    pr=save('size_pairs',pairs)
    need(len(pr)==6*5*4*7 and len(lv)==24*5*7,'matched strata')
    means=[]
    for (b,s,h),g in pr.groupby(['block','band','contrast'],sort=False):
        n=int((g.common_frames>0).sum())
        need(len(g)==6 and n==g.chain_W_pp.count()==g.group_W_pp.count(),'complete sets')
        means.append(dict(block=b,band=s,contrast=h,paired_starts=n,
                          min_frames=g.common_frames.min(),max_frames=g.common_frames.max(),
                          chain_W_pp=g.chain_W_pp.mean() if n==6 else np.nan,group_W_pp=g.group_W_pp.mean() if n==6 else np.nan))
    save('size_means',means)
    with (D/'strata_inputs.json').open('x') as f:json.dump(dict(core=sources,script=sha(Path(__file__)),pandas=pd.__version__,end=now()),f,indent=2)
    print('size checks pass',flush=True)
if __name__=='__main__':
    {'--levels':report,'--size':bysize}[sys.argv[1]]()
