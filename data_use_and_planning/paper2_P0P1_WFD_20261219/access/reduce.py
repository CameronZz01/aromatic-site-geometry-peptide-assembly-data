from probe import *
from setup_io import js,read
from scipy.stats import t
need(js(Q/'check.json')['agreement'].startswith('exact'),'exhaustive')
need(sha(Q/'frames.tsv')==js(Q/'audit.json')['hashes']['frames.tsv'],'source')
grid={}
for z in read(Q/'frames.tsv'):
    key=z['arm'],z['probe'],float(z['cut_nm']),int(z['j'])
    n,s,b,e=map(int,[z[k] for k in ('n','self_open','all_open','extra_blocked')])
    need(key not in grid and n==230400 and s==b+e and 0<=b<=s<=n,'row')
    grid[key]=100*np.array([s,b,e])/n
need(len(grid)==4320,'coverage')
out=[];levels=[];contrasts=[]
crit=t.ppf(.975,5)
for p in ['bead','WFD']:
    for h in [.40,.35,.45]:
        for window,J in [('all',range(30)),('j_even',range(0,30,2)),('j_odd',range(1,30,2))]:
            vals={a:np.mean([grid[a,p,h,j] for j in J],axis=0) for a in arms_order}
            base=dict(probe=p,cut_nm=h,window=window)
            for a,v in vals.items():
                out.append(dict(**base,arm=a,S=v[0],A=v[1],E=v[2]))
            groups={}
            for k in [5,25]:
                for band in 'NF':
                    g=np.stack([vals[f's{i}_k{k}_{band}'] for i in range(1,7)])
                    groups[k,band]=g
                    v=g.mean(axis=0)
                    levels.append(dict(**base,k=k,band=band,S=v[0],A=v[1],E=v[2]))
            rn,rf=[groups[5,b]-groups[25,b] for b in 'NF']
            d5,d25=[groups[k,'N']-groups[k,'F'] for k in (5,25)]
            np.testing.assert_allclose(rn-rf,d5-d25,atol=1e-12)
            for label,x in [('RN',rn),('RF',rf),('D5',d5),('D25',d25),('mean_D',(d5+d25)/2),('interaction',rn-rf)]:
                for m,a in zip('SAE',x.T):
                    delta=a.mean();err=crit*a.std(ddof=1)/np.sqrt(6)
                    contrasts.append(dict(**base,contrast=label,metric=m,mean=delta,lo=delta-err,hi=delta+err,neg=int((a<0).sum()),**{f's{i+1}':v for i,v in enumerate(a)}))
for name,rows in [('arms',out),('levels',levels),('contrasts',contrasts)]:
    write(Q/(name+'.tsv'),rows)
for z in contrasts:
    if z['contrast'] in ['RN','RF','mean_D'] and (z['window']=='all' or z['cut_nm']==.4 and z['metric']=='A'):
        print('{probe} {cut_nm} {window} {contrast} {metric} {mean:+.4f} [{lo:+.4f},{hi:+.4f}] neg={neg}'.format(**z))
