"""Recompute the branch results from per-frame edge lists and the measured water and thermal arrays."""
from inputs import D,sha,js,write,stamp,tsv,table,need,pins
from collections import defaultdict
from statistics import mean,stdev
from math import isclose,sqrt
from itertools import combinations,product
from csv import DictReader
import numpy as np

def equal(x,y):
    if y is None:need(x=='',(x,y))
    else:need(isclose(float(x),y,abs_tol=2e-12,rel_tol=1e-12),(x,y))

def replay(name,source,arm,trace,wins):
    p=D/'core'/(name+'.npz')
    need(sha(p)==source['digest'],name)
    with np.load(p) as z:
        ix=z['offset'].tolist()
        edges=z['edge'].tolist()
    links=[];pairs=[];rr=[]
    for i in range(1251):
        frame=next(trace)
        codes=edges[ix[i]:ix[i+1]]
        ab=[divmod(e//2,600) for e in codes]
        need(len(ab)==len(set(ab)) and frame['name']==name and int(frame['ps'])==20*i,name)
        if ab:links.append(20*i)
        if any(a!=u and b!=v for (a,b),(u,v) in combinations(ab,2)):pairs.append(20*i)
        if any(e%2 for e in codes):rr.append(20*i)
        need(int(frame['n_links'])==len(codes) and int(frame['n_arom'])==sum(e%2 for e in codes)
            and int(frame['direct'])==bool(ab) and int(frame['two'])==bool(pairs and pairs[-1]==20*i),name)
    equal(arm['t0_direct'],int(0 in links))
    links=set(links)-{0};pairs=set(pairs)-{0};rr=set(rr)-{0}
    first=min(links,default=None)
    equal(arm['first_ps'],first)
    equal(arm['first_two_ps'],min(pairs,default=None))
    equal(arm['occupied'],len(links))
    equal(arm['first_rr'],int(first in rr) if first else None)
    complete=first is not None and first<=20000
    equal(arm['complete5'],int(complete))
    equal(arm['end5_first'],int(first+5000 in links) if complete else None)
    equal(arm['every5_first'],int(len({i for i in links if first<=i<=first+5000})==251) if complete else None)
    equal(arm['end5_abs'],int(5000 in links))
    equal(arm['every5_abs'],int(len({i for i in links if i<=5000})==250))
    counts=[]
    for window,lo,hi in [('all',0,25000),('first',0,1000),('later',1000,25000)]:
        row=wins[name,window]
        n=sum(lo<i<=hi for i in links)
        equal(row['frames'],(hi-lo)/20)
        equal(row['occupied'],n)
        equal(row['arom_frames'],sum(lo<i<=hi for i in rr))
        equal(row['two_frames'],sum(lo<i<=hi for i in pairs))
        counts.append(n)
    return counts

def run():
    result=js(D/'readout.json')
    need(pins()==js(D/'start.json')['inputs'] and result['start']==sha(D/'start.json')
        and result['checks']==sha(D/'core/checks.json'),'input binding')
    for f,h in result['files'].items():need(sha(D/f)==h,f)
    checks=js(D/'core/checks.json')['sources']
    arms=table(D/'arms.tsv')
    wins={(r['name'],r['window']):r for r in table(D/'windows.tsv')}
    need(len(arms)==96 and len(wins)==288,'arms')
    counts={}
    with (D/'frames.tsv').open() as fp:
        trace=DictReader(fp,delimiter='\t')
        for arm in arms:
            n=arm['name']
            counts[n]=replay(n,checks[n],arm,trace,wins)
        need(next(trace,None) is None,'unexpected frames')
    rows=[r for r in table(D/'contrasts.tsv') if r['metric']=='occupancy']
    need(len(rows)==27,'strata')
    for row in rows:
        level=row['stratum'];window=row['window']
        col=('all','first','later').index(window)
        k=[5,25] if 'k' not in level else [int(level.split('_')[0][1:])]
        b=['F','N'] if level[-1] not in 'FN' else [level[-1]]
        diffs=[]
        for i in range(1,7):
            x,y=[sum(counts[f's{i}_k{q}_{z}_v{v}_to{target}'][col] for q,z,v in product(k,b,(1,2))) for target in (5,25)]
            d=(x-y)/(len(k)*len(b)*2*(1250,50,1200)[col])
            equal(row['s'+str(i)],d)
            diffs.append(d)
        m=mean(diffs);hw=2.570581835636314*stdev(diffs)/sqrt(6)
        equal(row['delta'],m);equal(row['low95'],m-hw);equal(row['high95'],m+hw)
    receipt=dict(time=stamp(),status='matched',scope='arithmetic replay, not independent trajectory read',
        arms=96,edge_lists=96*1251,occupancy_intervals=len(rows),primary_frames=120000,
        sha256={'readout.json':sha(D/'readout.json'),'audit.py':sha(D/'audit.py')})
    write(D/'audit.json',receipt)
    print(receipt)
if __name__=='__main__':run()
