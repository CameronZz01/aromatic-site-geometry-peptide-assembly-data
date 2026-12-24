"""Rebuild descriptive estimates from frozen same-start paths. No trajectory frame is treated as a replicate."""
from statistics import mean, stdev
from math import sqrt
import json,csv,hashlib
from pathlib import Path
from scipy.stats import t
D=Path(__file__).resolve().parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((D/p).read_text())
def write(f,rows):
    with (D/f).open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
meta=read('meta.json')
for k,f in [('scope','SCOPE.md'),('code','interface.py'),('raw','raw.json')]:assert meta[k]==digest(D/f)
raw=read('raw.json')
modes=['nearest','patch'];names=['both','one','neither','unlinked']
arms={a['arm']:a for r in raw for a in r['arms']}
assert len(arms)==96
src=D.parent/'paper2_P0P1_WFD_20261219/science/branch/frames.tsv'
assert digest(src)=='e32477aeade3e137a43dac69060c47977eda21c5eb690eca7c7b19fd261972d6'
orig={a:[] for a in arms}
with src.open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if int(row['direct']):orig[row['name']].append(int(row['ps']))
        if row['w_ab']:assert abs(arms[row['name']]['water'][int(row['ps'])//500][2]-float(row['w_ab']))<1e-10
keys=[];obs={};summary=[];packed=[];pairs=[];first=[];water=[]
for r in raw:
    assert all(r['full'][k]==r['xtc'][k] for k in modes+['beads'])
    keys.append(dict(mother=r['mother'],A=r['A'],B=r['B'],d_nm=r['full']['distance'],na=len(r['full']['patch'][0]),nb=len(r['full']['patch'][1]),**{k:json.dumps(r['full'][k]) for k in modes}))
    for a in r['arms']:
        d=orig[a['arm']]
        assert (d[0] if d else None)==a['first_ps'] and len(d)==a['direct']
        o={'direct':100*len(d)/1250}
        for k in modes:
            z=a[k]
            assert sum(z[n] for n in names)==1250 and sum(z[n] for n in names[:3])==len(d)
            for n in names:
                o[k+'_first_'+n]=100.*(z['first']==n)
                o[k+'_frame_'+n]=100*z[n]/1250
        for i,k in enumerate(modes+['groups']):
            for wnd,sl in [('initial',slice(0,1)),('early',slice(1,3)),('late',slice(3,51)),('full',slice(1,51))]:
                o[k+'_'+wnd]=100*mean(w[i] for w in a['water'][sl])
        obs[a['arm']]=o
        if a['target']==25:
            for metric,v in o.items():pairs.append(dict(packing=a['packing'],source=a['source'],band=a['band'],mother=a['mother'],velocity=a['velocity'],metric=metric,k25=v,other=a['arm'][:-2]+'5'))
for p in pairs:
    p['k5']=obs[p.pop('other')][p['metric']];p['delta']=p['k5']-p['k25']
    if p['metric'].endswith('initial'):assert p['delta']==0
for k in modes:
    for coef in [25,5]:
        sub=[r for r in arms.values() if r['target']==coef]
        first.append(dict(mode=k,target=coef,**{n:sum(a[k]['first']==n for a in sub) for n in names},direct=mean(obs[a['arm']]['direct'] for a in sub),
             **{l:mean(obs[a['arm']][k+'_frame_'+n] for a in sub) for n,l in zip(names,['through','touch','bypass'])}))
for metric in next(iter(obs.values())):
    for lab in ['all','F','N','25','5','25_F','25_N','5_F','5_N']:
        by=[]
        for j in range(1,7):
            sub=[p for p in pairs if p['metric']==metric and p['packing']==f's{j}' and lab in ['all',p['band'],str(p['source']),str(p['source'])+'_'+p['band']]]
            assert len(sub)==(8 if lab=='all' else 2 if '_' in lab else 4)
            d={k:mean(p[k] for p in sub) for k in ('k25','k5','delta')}
            packed.append(dict(scope=lab,metric=metric,packing=j,**d))
            by.append(d)
        z=[r['delta'] for r in by]
        w=stdev(z)*t.ppf(.975,5)/sqrt(6)
        out={k:mean(r[k] for r in by) for k in by[0]}
        out.update(low=mean(z)-w,high=mean(z)+w)
        summary.append(dict(scope=lab,metric=metric,negative=sum(x<0 for x in z),**out))
        if lab=='all' and metric.endswith('_full'):water.append(dict(mode=metric.split('_')[0],**out))
for s in summary:
    if s['metric']!='direct':continue
    for m in modes:
        for k in ['delta','k5','k25']:
            assert abs(sum(x[k] for x in summary if x['scope']==s['scope'] and x['metric'] in [m+'_frame_'+n for n in names[:3]])-s[k])<1e-9
for f,tbl in zip(['keys','first','water','paired','per_packing','summary'],[keys,first,water,pairs,packed,summary]):write(f+'.tsv',tbl)
print((D/'first.tsv').read_text(),(D/'water.tsv').read_text())
