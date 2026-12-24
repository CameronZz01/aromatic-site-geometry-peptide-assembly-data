"""Recompute from compact candidate/event records, not from panel-level summaries."""
from pathlib import Path
from collections import defaultdict, Counter
import csv, gzip
import numpy as np

ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Do not use python -O: validation requires assertions.')
def read(file):
    with (ROOT/(file+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def eq(a,b):
    np.testing.assert_allclose(a,np.asarray(b,float),atol=1e-9,rtol=0,equal_nan=True)
def mean(x):
    return float(np.mean(x)) if len(x) else np.nan
def paired(r,arm):
    return '|'.join([r['beads'],r['peptides'],r['sequence'],arm,r['packing']])
def group(keys):
    return [np.mean([values[k][name] for k in keys]) for name in ('conn','lag1','direct','direct1')]

tables=defaultdict(list)
for r in read('runs'):
    tables[r['archive']].append(r)
events=defaultdict(list)
with gzip.open(ROOT/'events.tsv.gz','rt') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        events[row['archive']].append(row)
values={}
thresholds={}
with np.load(ROOT/'opportunities.npz',allow_pickle=False) as data:
    assert set(tables)==set(events)==set(data.files)=={'cc5','cc10','cc2.5','cco6','cco10'}
    for code,rows in tables.items():
        ids=[r['run_id'] for r in rows]
        assert len(ids)==len(set(ids))
        box,t,small,large,hit,apart=data[code]
        assert box.max()<len(ids) and np.all((apart>=1)&(apart<=21)&(hit<=1))
        ns=np.array([int(k.split('|')[1]) for k in ids])[box]
        stop=np.where(ns==200,600,350)
        cut={'cc5':ns/20,'cc10':ns/10,'cc2.5':ns/40,'cco6':6,'cco10':10}[code]
        assert np.all((t>=1)&(t<stop)&(small>=cut)&(large>=small)&(large+small<=ns))
        eligible=apart>10
        if code=='cco6':
            for i,k in enumerate(ids):
                for size in (6,10,30):
                    use=(box==i)&eligible&(small>=size)
                    n=int(use.sum())
                    joins=int(hit[use].sum())
                    thresholds[k,size]=(n,joins,1000*joins/n if n else np.nan)
        if code=='cc5':
            for name,mask in [('short history',t<=10),('first selection',t==1),('last possible join',t==stop-1)]:
                print('5%',name,'eligible pair-ns, joins:',(mask&eligible).sum(),hit[mask&eligible].sum())
        candidates=np.flatnonzero((hit==1)&(apart>5))
        assert len(candidates)==len(events[code])
        byrun=defaultdict(list)
        for j,(idx,e) in enumerate(zip(candidates,events[code])):
            k=ids[box[idx]]
            assert k==e['run_id']
            assert [idx,j,t[idx]-.5,t[idx]+.5,small[idx],large[idx],apart[idx],int(eligible[idx])]==[
                float(e[v]) for v in 'risk_row0 contact_row0 select_ns join_ns small large apart eligible10'.split()]
            y,l=[[float(e[p+str(i)] or 'nan') for i in range(20)] for p in ('S','links')]
            observed=t[idx]+np.arange(20)<stop[idx]
            assert np.array_equal(observed,np.isfinite(y)) and np.array_equal(observed,np.isfinite(l))
            assert int(e['complete20'])==observed.all() and y[0]>=.5-1e-12
            assert all(0<=a<=1+1e-12 and b>=0 and int(b)==b for a,b in zip(y,l) if np.isfinite(a))
            if eligible[idx] and observed.all():
                byrun[k].append([t[idx]+.5,small[idx],*y,*l])
        for i,r in enumerate(rows):
            k=ids[i]
            raw=box==i
            ok=raw&eligible
            n=int(ok.sum())
            joins=int(hit[ok].sum())
            rate=1000*joins/n if n else np.nan
            a=np.asarray(byrun[k]).reshape(-1,42)
            y,l=a[:,2:22],a[:,22:]
            direct=l[:,0]>0
            eq([raw.sum(),raw.sum()-n,n,(ok&(t<=10)).sum(),joins,len(a),joins-len(a),rate,mean(y)],
               [r[f] for f in 'raw_pair_ns excluded_history eligible_pair_ns short_history_pair_ns new_joins complete20 truncated20 rate_per_1000 connected_fraction'.split()])
            values[code,k]=dict(conn=mean(y),rate=rate,n=len(a),one=float(r['one_site']),direct_n=int(direct.sum()),
                               lag1=mean(y[:,1:]),direct=mean(y[direct]),direct1=mean(y[direct,1:]),Y=y,L=l,
                               join=a[:,0],small=a[:,1])
        print(code, 'runs, eligible pair-ns, joins, complete:',len(rows),eligible.sum(),hit[eligible].sum(),sum(map(len,byrun.values())))

def check_pair(r):
    code={'5%':'cc5','6 peptides':'cco6'}[r['size_limit']]
    keys=[(code,paired(r,arm)) for arm in ('unmodified',r['change'])]
    for k,side in zip(keys,('before','after')):
        v=values[k]
        eq([v['n'],v['rate'],v['conn']],[r[f+'_'+side] for f in ('followed','meetings','kept')])
    a,b=(values[k] for k in keys)
    return keys,100*(b['conn']-a['conn']),b['rate']/a['rate']

fig=read('fig6cd')
assert len(fig)==18
for code,bead,count in [('cc5','adapted',12),('cco6','adapted',3),('cco6','original',3)]:
    pairs=[p for r in fig for p,d,ratio in [check_pair(r)] if p[0][0]==code and r['beads']==bead]
    assert len(pairs)==count and len(set(map(tuple,pairs)))==count
    m=np.array([[values[k]['conn'] for k in p] for p in pairs])
    print('Fig.6',code,bead,'means %',100*m.mean(0),'lower',sum(m[:,1]<m[:,0]),'/',len(pairs))
    if code=='cc5':
        for keys in zip(*pairs):
            print('  complete/direct at join:',sum(values[k]['n'] for k in keys),sum(values[k]['direct_n'] for k in keys),
                  'mean % [all, no lag0, direct, direct no lag0]',np.array(group(keys))*100)
        assert all(np.all(np.array(group([a]))>group([b])) for a,b in pairs)
curves=read('fig6_lags')
assert len(curves)==720
for r in curves:
    code={'5%':'cc5','6 peptides':'cco6'}[r['size_limit']]
    v=values[code,paired(r,r['change'])]
    i=int(r['ns_after_contact'])
    links=v['L'][:,i]
    eq([v['n'],mean(v['Y'][:,i]),mean(links),np.median(links),mean(links==0)],
       [r[k] for k in ('contacts','together','links_mean','links_median','no_link')])

groups=defaultdict(list)
controls=Counter()
for r in read('S15ab'):
    keys,d,ratio=check_pair(r)
    eq([d,ratio],[r['delta'],r['ratio']])
    controls[keys[0]]+=1
    label='separated' if r['sequence'] in ['WDF','WKW','FKF'] else r['change']
    groups[label].append((d<0,ratio<1))
assert Counter(controls.values())=={1:9,2:12,3:12}
for label,rows in groups.items():
    print('S15',label,'pairs, lower connectivity, lower rate:',len(rows),*np.sum(rows,axis=0))
whole=groups['aromatic term']+groups['both terms']
assert len(whole)==36 and tuple(np.sum(whole,axis=0))==(35,34)
assert sum(map(len,groups.values()))==69
print('S15: 69 comparisons, 33 controls; 36 adjacent whole-box pairs: 35 and 34 lower.')
for side,expected in [('unmodified',[166,69,26]),('removed',[482,268,101])]:
    counts=np.zeros(3,dtype=int)
    zeros=defaultdict(list)
    for (code,k),v in values.items():
        bead,n,seq,arm,pk=k.split('|')
        if code!='cc5' or seq not in ('WFD','KWW','KFF','FFK') or arm not in ('unmodified','aromatic term','both terms'):
            continue
        if (side=='unmodified')!=(arm=='unmodified'):
            continue
        counts+=np.histogram(v['small']/int(n),[.05,.10,.20,.50])[0]
        if n!='200' and arm!='both terms':
            zeros[seq].append(mean(v['L'][:,19]==0))
    eq(counts,expected)
    print('S15c/d',side,'sizes:',counts,'zero links at lag 19 (%):',
          {seq:round(100*mean(xx),2) for seq,xx in zeros.items()})

conditions=defaultdict(list)
for (code,k),v in values.items():
    if code=='cc5' and np.isfinite(v['one']):
        conditions[k.rsplit('|',1)[0]].append([v['one'],100*v['conn']])
assert len(conditions)==30 and sum(map(len,conditions.values()))==114
points=[]
for r in read('S17a'):
    k='|'.join(r[f] for f in ('beads','peptides','sequence','arm'))
    a=conditions.pop(k)
    assert len(a)==int(r['packings'])
    points.append(np.mean(a,axis=0))
    eq(points[-1],[r['one'],r['kept_pct']])
assert not conditions
print('S17a: 30 condition means; Pearson r =',np.corrcoef(np.array(points).T)[0,1])

for r in read('S90a'):
    key='|'.join([r['bead'],'600','WFD',r['term'],r['packing']])
    v=values['cco6',key]
    size=int(r['minimum'])
    y=v['Y'][v['small']>=size]
    n,joins,rate=thresholds[key,size]
    eq([n,joins,joins-len(y),rate],[r[f] for f in ('eligible_pair_ns','new_joins','truncated20','rate_per_1000')])
    eq([len(y),100*mean(y)],[r['n'],r['connectivity']])
    if size==10:
        vv=values['cco10',key]
        eq([len(y),mean(y)],[vv['n'],vv['conn']])
for r in read('S89c'):
    for suffix,start in [('full',0),('matched',50.5)]:
        p=[]
        for strength in ['25','5']:
            k=f"adapted|600|WFD|{strength} at {r['target_nm']} nm|{r['packing']}"
            v=values['cc5',k]
            y=v['Y'][v['join']>=start]
            p.append(100*mean(y))
            eq([len(y),p[-1]],[r['n'+strength+'_'+suffix],r['p'+strength+'_'+suffix]])
        eq(p[1]-p[0],r[suffix])
print('PASS: runs, Fig.6c/d, 720 lag rows, S15a/b, S17a, S89c connectivity, S90a.')

