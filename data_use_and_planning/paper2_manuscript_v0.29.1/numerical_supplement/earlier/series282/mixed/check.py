from pathlib import Path
import csv, math
from statistics import mean
D=Path(__file__).resolve().parent
def records(p):
    with (D/(p+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def check(x,y,tol=1e-8):
    x,y=float(x),float(y)
    assert (math.isnan(x) and math.isnan(y)) or abs(x-y)<tol,(x,y)
runs=records('runs');pairs=records('pairs');e=records('events');events=records('contact_pairs');factors=records('factor')
assert [len(arr) for arr in (runs,pairs,e,events,factors)]==[72,36,48,24,12]
new=['Q5_SC4','Q4_TC5'];cells=['Q5_TC5',*new,'Q4_SC4'];P=['1','2','3'];T=['0.55','0.6','0.65']
def keyed(t,k):
    d={(x['cell'],x['packing'],x['arm'],x[k]):x for x in t}
    assert len(d)==len(t)
    return d
R=keyed(runs,'cutoff');E=keyed(e,'minimum')
for x in runs:
    u,i,h,o,w,v,g,l=[float(x[k]) for k in 'U I one O_pct W F G_pct linked_pct'.split()]
    assert u>=i>=0 and 0<=o<=100 and 100/600<=g<=100 and 0<=l<=100
    check(u-i,h);check(u+i,x['sites'])
    if x['cell'] in new or x['cutoff']=='0.6':check(w+v,u+i)
    for a,b in [(u,180000),(i,180000),(g,1800),(l,1800)]:check(a*b,round(a*b))
def diff(d,b,p,k,f):
    return float(d[b,p,'H',k][f])-float(d[b,p,'A',k][f])
for a in e:
    ro,co,fu=map(int,(a['opportunities'],a['contacts'],a['complete']))
    assert ro>=co>=fu>=0
    check(1000*co/ro if ro else math.nan,a['per1000'])
    assert (0<=float(a['kept_pct'])<=100) if fu else math.isnan(float(a['kept_pct']))
def cmp(x,y,z=True):
    if not z:return 'LOW_SUPPORT'
    if not math.isfinite(y):return 'MISSING'
    if x*y==0:return 'ZERO'
    return 'MATCH' if x*y>0 else 'OPPOSITE'
pmap={}
for a in pairs:
    b,p,k=a['cell'],a['packing'],a['cutoff']
    for u,v in zip('D_pp d_one d_sites d_I d_U d_O_pp'.split(),'G_pct one sites I U O_pct'.split()):
        check(a[u],diff(R,b,p,k,v))
    check(a['G75'],R[b,p,'A',k]['G_pct']);check(a['G0'],R[b,p,'H',k]['G_pct'])
    check(a['linked75'],R[b,p,'A',k]['linked_pct'])
    assert cmp(float(a['d_one']),float(a['D_pp']))==a['match_G']
    pmap[b,p,k]=a
assert len(pmap)==36
for a in events:
    b,p,m=a['cell'],a['packing'],a['minimum']
    au=E[b,p,'A',m];hu=E[b,p,'H',m]
    for f,t in ((au,'75'),(hu,'0')):
        check(a['kept'+t],f['kept_pct']);check(a['complete'+t],f['complete'])
    check(diff(E,b,p,m,'kept_pct'),a['d_kept_pp'])
    check(diff(E,b,p,m,'per1000'),a['d_rate'])
    check(a['d_one'],pmap[b,p,'0.6']['d_one'])
    assert cmp(float(a['d_one']),float(a['d_kept_pp']),min(int(au['complete']),int(hu['complete']))>=5)==a['match_kept']
for k in T:
    rows=[a for a in factors if a['cutoff']==k]
    for p in P:
        x,=[row for row in rows if row['packing']==p]
        a,b,c,d=[diff(R,cell,p,k,'G_pct') for cell in cells]
        for z,val in zip(cells+['ring_Q5','ring_Q4','terminal_TC5','terminal_SC4','difference'],[a,b,c,d,b-a,d-c,c-a,d-b,(d-b)-(c-a)]):
            check(x[z],val)
    m,=[x for x in rows if x['packing']=='mean']
    for key in list(m)[2:]:check(m[key],mean(float(x[key]) for x in rows if x['packing']!='mean'))
    sign,=[x for x in records('signs') if x['cutoff']==k]
    for cell in cells:
        data=[float(pmap[cell,p,k]['D_pp']) for p in P]
        assert sign[cell]==('+' if min(data)>0 else '-' if max(data)<0 else '?')
for v in records('checks'):
    isG=v['endpoint']=='G'
    cc=([a['match_G'] for a in pairs if a['cell'] in new and a['cutoff']=='0.6'] if isG else
        [a['match_kept'] for a in events if a['cell'] in new and a['minimum']==v['endpoint'].split('_')[1]])
    assert len(cc)==6
    for k in ('match','opposite','low_support','zero','missing'):check(v[k],cc.count(k.upper()))
    assert v['all6']==str(cc.count('MATCH')==6)
for r in records('signs'):
    assert [r[k] for k in cells]==['+','-','+','-'] and r['pattern']=='ring_setting'
print('PASS: mixed paired arithmetic: 72 arm-cutoff rows, 48 event rows, 36 G comparisons, 24 event comparisons, 12 factor rows')
