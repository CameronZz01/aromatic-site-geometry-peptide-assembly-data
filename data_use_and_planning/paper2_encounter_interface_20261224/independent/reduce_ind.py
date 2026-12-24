"""Reconcile every branch and the six packing endpoints; fixed SCOPE only."""
from bind import *
from collections import Counter,defaultdict
from statistics import fmean,stdev
from math import sqrt
from scipy.stats import t
CATS=('none','bypass','one','both')
SETS=('index','neighborhood')
WINDOWS={'t0':(0,0),'all':(500,25000),'first':(500,1000),'later':(1500,25000)}
def read(p):
    rows=table(p)
    db={r['name']:r for r in rows}
    need(len(db)==len(rows)==96,p)
    return db
def collect():
    records=bound()
    arms=read(BASE/'arms.tsv')
    receipt=js(D/'readout.json')
    for f in ('arms.tsv','packings.tsv','windows.tsv'):need(sha(D/f)==receipt['files'][f],f)
    old=read(D/'arms.tsv')
    old_w={(r['name'],r['window']):float(r['w_ab']) for r in table(D/'windows.tsv')}
    water=defaultdict(dict)
    for row in table(BASE/'water.tsv'):
        name=row['name']
        water[name][int(row['ps'])]={k:(float(row[k+'_a'])+float(row[k+'_b']))/2 for k in (*SETS,'group')}
    numeric={}; starts={}
    for name,r in records.items():
        a=arms[name];o=old[name];w=water[name]
        need(sorted(w)==list(range(0,25001,500)),name)
        need(a['first_ps']==o['first_ps'] and a['edge_total']==o['edge_count'],name)
        starts.setdefault(r['mother'],w[0])
        need(starts[r['mother']]==w[0],name)
        vals={}
        for s in SETS:
            counts=[int(a[s+'_'+c]) for c in CATS]
            need(sum(counts)==1250 and sum(counts[1:])==int(o['occupied']),name)
            for k,c in enumerate(CATS):
                vals[s+'_first_'+c]=int(int(a[s])==k)
                vals[s+'_occ_'+c]=counts[k]/1250
        for tag,(lo,hi) in WINDOWS.items():
            for s in (*SETS,'group'):
                key=s+'_water_'+tag
                vals[key]=fmean(w[ps][s] for ps in range(lo,hi+1,500))
            prev=float(o['t0_w']) if tag=='t0' else old_w[(name,tag)]
            need(abs(vals['group_water_'+tag]-prev)<2e-15,name)
        numeric[name]=vals
    return records,arms,numeric
def aggregates(records,numeric):
    metrics=list(next(iter(numeric.values())))
    original={(r['start'],r['stratum']):r for r in table(D/'packings.tsv') if r['window']=='all' and r['metric']=='occupancy'}
    crit=t.ppf(.975,5)
    for stratum in ('all','k5','k25','N','F','k5_N','k5_F','k25_N','k25_F'):
        bypack=defaultdict(list)
        for name,r in records.items():
            if r['v']!=1 or r['target']!=25:continue
            if stratum in ('all','k'+str(r['source']),r['band'],r['mother'][3:]):
                bypack[r['start']].append(r['mother'])
        need(len(bypack)==6,stratum)
        out=[]
        for metric in metrics:
            k5=[];k25=[];diff=[]
            for start,moms in sorted(bypack.items()):
                paired=[[(numeric[m+'_v'+str(v)+'_to5'][metric],numeric[m+'_v'+str(v)+'_to25'][metric]) for v in (1,2)] for m in moms]
                k5.append(fmean(fmean(p[0] for p in m) for m in paired))
                k25.append(fmean(fmean(p[1] for p in m) for m in paired))
                diff.append(fmean(fmean(a-b for a,b in m) for m in paired))
                if metric.endswith('_occ_none'):
                    p=original[(start,stratum)]
                    err=max(abs(float(p['k5'])+k5[-1]-1),abs(float(p['k25'])+k25[-1]-1),abs(float(p['delta'])+diff[-1]))
                    need(err<2e-15,(metric,start,stratum,err))
            mid=fmean(diff); half=crit*stdev(diff)/sqrt(6)
            out.append(dict(stratum=stratum,metric=metric,k5=fmean(k5),k25=fmean(k25),delta=mid,low=mid-half,high=mid+half,
                **{s:v for s,v in zip(sorted(bypack),diff)}))
        for s in SETS:
            rows=[r for r in out if r['metric'].startswith(s+'_occ_')]
            for stat in ('k5','k25','delta',*bypack):
                need(abs(sum(r[stat] for r in rows)-int(stat in ('k5','k25')))<2e-15,(stratum,stat))
        yield from out
def report():
    records,arms,numeric=collect()
    out=list(aggregates(records,numeric))
    tsv(BASE/'summary.tsv',out)
    tsv(BASE/'arm_metrics.tsv',(dict(name=k,**v) for k,v in numeric.items()))
    totals=[]
    for target in (5,25):
        rows=[arms[n] for n,r in records.items() if r['target']==target]
        for s in SETS:
            for k,c in enumerate(CATS):
                totals.append(dict(target=target,selection=s,category=c,first=sum(int(r[s])==k for r in rows),arms=len(rows),
                    count=sum(int(r[s+'_'+c]) for r in rows),frames=len(rows)*1250))
    tsv(BASE/'totals.tsv',totals)
    print(len(out),'summaries checked')
if __name__=='__main__':report()
