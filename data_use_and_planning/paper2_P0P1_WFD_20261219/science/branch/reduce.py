"""Re-evaluate the contact flags, apply the time windows and average over velocities, parent frames and packings."""
from inputs import *
from extract import COLS,TS
from scipy.stats import t
import sys,scipy

WINS={'all':(1,1251),'first':(1,51),'later':(51,1251)}
ID='name host start source band mother ps v seed target na nb'.split()
METRICS=('occupancy two_frac arom_any_frac split_a split_b split_either retained_a retained_b '
         'w_a w_b w_ab w_all mean_K').split()
ENDPOINTS='reached reached_two wait25_ns wait25_two_ns end5_abs every5_abs drift_K'.split()
def ratio(n,d):return n/d if d else None
def events(data):
    d=data[:,0];two=data[:,2]
    def onset(z):
        k=np.flatnonzero(z[1:])
        return int(k[0])+1 if len(k) else None
    s=onset(d);s2=onset(two)
    ok=s is not None and s<=1000
    return dict(t0_direct=int(d[0]),reached=int(s is not None),first_ps=s*20 if s else None,
        reached_two=int(s2 is not None),first_two_ps=s2*20 if s2 else None,
        wait25_ns=(s or 1250)*.02,wait25_two_ns=(s2 or 1250)*.02,
        first_rr=int(data[s,3]>0) if s else None,complete5=int(ok),
        short_follow=int(s is not None and not ok),end5_first=int(d[s+250]) if ok else None,
        every5_first=int(d[s:s+251].all()) if ok else None,
        end5_abs=int(d[250]),every5_abs=int(d[1:251].all()))
def windows(data,w,temp,r):
    res={}
    for win,(lo,hi) in WINS.items():
        q=data[lo:hi];t=temp[lo:hi]
        ww=w[(np.arange(51)*25>=lo)&(np.arange(51)*25<hi)]
        need(len(q)==len(t)==25*len(ww)==hi-lo,'window')
        n=int(q[:,0].sum());nl=int(q[:,1].sum())
        rr=int((q[:,3]>0).sum());re=int(q[:,3].sum())
        res[win]=dict(window=win,frames=len(q),occupied=n,occupancy=n/len(q),
            two_frames=int(q[:,2].sum()),two_frac=q[:,2].mean(),arom_frames=rr,
            arom_any_frac=rr/len(q),arom_given_direct=ratio(rr,n),edge_count=nl,
            rr_count=re,rr_given_edge=ratio(re,nl),split_a=(q[:,4]>1).mean(),split_b=(q[:,5]>1).mean(),
            split_either=(q[:,4:6]>1).any(1).mean(),retained_a=q[:,6].mean()/r['na'],
            retained_b=q[:,7].mean()/r['nb'],water_frames=len(ww),
            w_a=ww[:,0].mean(),w_b=ww[:,1].mean(),w_ab=ww[:,2].mean(),w_all=ww[:,3].mean(),
            mean_K=t.mean(),deviation_K=t.mean()-303,min_K=t.min(),max_K=t.max())
    need(res['all']['occupied']==res['first']['occupied']+res['later']['occupied'],'window sums')
    return res

def replay(r,c):
    name=r['name'];f=D/'core'/(name+'.npz')
    need(sha(f)==c['digest'] and c['files']==r['files'] and c['name']==name,'binding '+name)
    with np.load(f,allow_pickle=False) as q:
        need(q['name']==name and np.array_equal(q['ps'],TS) and list(q['fields'])==COLS,'key')
        data,temp,w,e,idx=[q[k] for k in ('data','temperature','w','edge','offset')]
    need(data.shape==(1251,8) and temp.shape==(1251,) and w.shape==(51,4)
         and np.isfinite(temp).all() and (w>=0).all() and (w<=1).all(),'shape')
    need(idx[0]==0 and idx[-1]==len(e) and np.array_equal(np.diff(idx),data[:,1]),name+' edges')
    need(np.array_equal(data[:,1]>0,data[:,0]) and (data[:,4:]>0).all(),'flags')
    for j,n in enumerate((r['na'],r['nb'])):
        ncomp,largest=data[:,4+j],data[:,6+j]
        need((ncomp*largest>=n).all() and (largest+ncomp<=n+1).all(),name+' components')
    if len(e):
        i,j=divmod(e//2,600)
        need(np.isin(i,r['a']).all() and np.isin(j,r['b']).all(),name+' masks')
        start=idx[:-1][data[:,0]==1]
        def diverse(q):
            return np.minimum.reduceat(q,start)!=np.maximum.reduceat(q,start)
        need(np.array_equal(diverse(i)&diverse(j),data[data[:,0]==1,2]),name+' two')
        need(np.array_equal(np.add.reduceat(e%2,start),data[data[:,0]==1,3]),name+' rr')
    need(np.all(data[:,3]<=data[:,1]) and (data[:,2]*2<=data[:,1]).all(),'edge counts')
    attrs={k:r[k] for k in ID}
    ev=events(data)
    wins=windows(data,w,temp,r)
    ev.update(t0_K=temp[0],t0_w=w[0,2],drift_K=wins['later']['mean_K']-wins['first']['mean_K'],
              t0_parts_a=data[0,4],t0_parts_b=data[0,5])
    arm={**attrs,**wins['all'],**ev}
    rows=[{**attrs,**rec} for rec in wins.values()]
    rows[0].update({k:ev[k] for k in ENDPOINTS})
    return arm,rows,data,temp,w
def frames(readings):
    for name,(arm,rows,data,t,w) in readings.items():
        for i,row in enumerate(data):
            yield dict(name=name,ps=20*i,**dict(zip(COLS,row)),temperature_K=t[i],
                **dict(zip(('w_a','w_b','w_ab','w_all'),w[i//25] if i%25==0 else [None]*4)))

STRATA=[('all',None,None),('k5',5,None),('k25',25,None),('N',None,'N'),('F',None,'F')]
STRATA+=[(f'k{k}_{b}',k,b) for k,b in product((5,25),'NF')]
def subset(rows,k,b):
    return [r for r in rows if (k is None or r['source']==k) and (b is None or r['band']==b)]
def pooled(arms):
    for level,k,b in STRATA:
        for target in (5,25):
            g=[r for r in subset(arms,k,b) if r['target']==target]
            def total(field):return sum(row[field] or 0 for row in g)
            def median(field):
                vals=[row[field] for row in g if row[field] is not None]
                return np.median(vals) if vals else None
            need(total('complete5')+total('short_follow')==total('reached'),'follow censor')
            yield dict(stratum=level,target=target,n=len(g),t0_direct=total('t0_direct'),
                reached=total('reached'),unreached=len(g)-total('reached'),
                unreached_frac=1-total('reached')/len(g),first_median_ps_hits=median('first_ps'),
                reached_two=total('reached_two'),unreached_two=len(g)-total('reached_two'),
                unreached_two_frac=1-total('reached_two')/len(g),two_median_ps_hits=median('first_two_ps'),
                first_rr=total('first_rr'),complete5=total('complete5'),short_follow=total('short_follow'),
                end5_first=total('end5_first'),every5_first=total('every5_first'),
                end5_abs=total('end5_abs'),every5_abs=total('every5_abs'),
                occupied=total('occupied'),frames=total('frames'),arom_frames=total('arom_frames'),
                arom_given_direct=ratio(total('arom_frames'),total('occupied')),
                rr_count=total('rr_count'),edge_count=total('edge_count'),
                rr_given_edge=ratio(total('rr_count'),total('edge_count')))

def compare(rows):
    pairs=[];moms=[];packs=[];summary=[]
    lookup={(r['mother'],r['v'],r['target'],r['window']):r for r in rows}
    need(len(lookup)==len(rows)==288,'grid')
    critical=t.ppf(.975,5)
    for window in WINS:
        for metric in METRICS+(ENDPOINTS if window=='all' else []):
            info=dict(window=window,metric=metric)
            group=[]
            for start,k,b in product([f's{i}' for i in range(1,7)],(5,25),'NF'):
                m=f'{start}_k{k}_{b}'
                attr=dict(**info,mother=m,start=start,source=k,band=b)
                linked=[]
                for v in (1,2):
                    a,c=[lookup[m,v,target,window] for target in (5,25)]
                    need(a['seed']==c['seed'],m)
                    x,y=a[metric],c[metric]
                    linked.append((x,y,x-y))
                    pairs.append(dict(**attr,v=v,seed=a['seed'],k5=x,k25=y,delta=x-y))
                x,y,d=np.mean(linked,0)
                group.append(dict(**attr,k5=x,k25=y,delta=d))
            moms.extend(group)
            for level,k,b in STRATA:
                g=subset(group,k,b)
                selected=[]
                for i in range(1,7):
                    start=f's{i}'
                    block=[r for r in g if r['start']==start]
                    need(len(block)==(2 if k is None else 1)*(2 if b is None else 1),'stratum')
                    x,y,d=[np.mean([r[key] for r in block]) for key in ('k5','k25','delta')]
                    need(abs(x-y-d)<1e-10,'paired subtraction')
                    selected.append((x,y,d))
                    packs.append(dict(**info,stratum=level,start=start,n_mothers=len(block),k5=x,k25=y,delta=d))
                x,y,d=np.mean(selected,0)
                diffs=np.array(selected)[:,2]
                hw=critical*diffs.std(ddof=1)/np.sqrt(6)
                lo,hi=d-hw,d+hw
                summary.append(dict(**info,stratum=level,n_packs=6,df=5,k5=x,k25=y,delta=d,
                    low95=lo,high95=hi,negative=int((diffs<0).sum()),positive=int((diffs>0).sum()),
                    direction='lower' if hi<0 else 'higher' if lo>0 else 'unresolved',
                    **{f's{i+1}':v for i,v in enumerate(diffs)}))
    return pairs,moms,packs,summary

def run():
    start=js(D/'start.json');checks=js(D/'core/checks.json')
    need(pins()==start['inputs'] and checks['start']==sha(D/'start.json'),'frozen inputs')
    records=attach(static())
    need(set(records)==set(checks['sources']),'all arms')
    results={name:replay(r,checks['sources'][name]) for name,r in records.items()}
    arms=[v[0] for v in results.values()]
    rows=[r for v in results.values() for r in v[1]]
    pairs,moms,packs,summary=compare(rows)
    pool=list(pooled(arms))
    for rec in summary:
        if rec['window']=='all' and rec['metric']=='occupancy':
            for k in (5,25):
                g=next(r for r in pool if r['target']==k and r['stratum']==rec['stratum'])
                need(abs(g['occupied']/g['frames']-rec[f'k{k}'])<1e-12,'count replay')
            print(rec,flush=True)
    tables=dict(frames=frames(results),arms=arms,windows=rows,paired=pairs,mothers=moms,
                packings=packs,contrasts=summary,events=pool)
    for name,z in tables.items():tsv(D/(name+'.tsv'),z)
    write(D/'readout.json',dict(stamp=stamp(),scipy=scipy.__version__,arms=len(arms),primary_frames=96*1250,
          start=sha(D/'start.json'),checks=sha(D/'core/checks.json'),files={n+'.tsv':sha(D/(n+'.tsv')) for n in tables}))

def test():
    data=np.zeros((1251,8),int)
    data[:,4:]=1;data[0,0]=1
    e=events(data)
    need(e['reached']==0 and e['first_ps'] is None and e['end5_first'] is None,'t0 exclusion')
    data[1001:,0]=1
    e=events(data)
    need(e['short_follow']==1 and e['first_ps']==20020 and e['every5_first'] is None,'censor')
    data[1000,0]=1
    need(events(data)['every5_first']==1,'right boundary')
    data[1020,0]=0
    e=events(data)
    need(e['end5_first']==1 and e['every5_first']==0,'gap')
    data[50,0]=1
    a=windows(data,np.zeros((51,4)),np.full(1251,303.),dict(na=1,nb=1))
    need(a['first']['occupancy']==.02 and a['later']['occupied']==250 and a['all']['occupied']==251,'windows')
    rows=[]
    for r in static().values():
        for win in WINS:
            x=r['v']*.1+int(r['start'][1])*.01 if r['target']==5 else 0.
            rows.append(dict(**{k:r[k] for k in ID},window=win,**{m:x for m in METRICS+ENDPOINTS}))
    p,m,b,c=compare(rows)
    need(np.isclose(c[0]['delta'],.185) and np.isclose(c[0]['s1'],.16) and
         np.isclose(c[0]['high95'],.185+2.57058184*np.sqrt(.00035/6)),'equal weights')
    print('onset, censoring, windows, denominator and pairing checks OK')
if __name__=='__main__':{'--test':test,'--reduce':run}[sys.argv[1]]()
