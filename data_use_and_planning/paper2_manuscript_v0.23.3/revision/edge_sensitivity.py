"""All late frames: targeted vs uniform single-edge deletion, in peptide units."""
from pathlib import Path
import csv, sys
from statistics import mean
from collections import defaultdict
import numpy as np
sys.setrecursionlimit(4000)
D=Path(__file__).resolve().parents[1]
CACHE=D.parent/'paper2_P1_science_readout_20261218'/'cache'
OUT=D/'tables'/'edge_test'
N=600

def tab(name,rows):
    with (OUT/(name+'.tsv')).open('w') as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

def measure(codes,n=N):
    """Use bridge subtrees in every component. Allow another component to take over."""
    adj=[[] for i in range(n)]
    assert len(codes)==len(set(codes))
    for c in codes:
        x,y=divmod(c,n)
        assert 0<=x<y<n
        adj[x].append(y)
        adj[y].append(x)
    entry=[-1]*n
    low=[-1]*n
    timer=0
    sizes=[]
    pieces=[]
    def visit(v,parent):
        nonlocal timer
        low[v]=entry[v]=timer
        timer+=1
        for w in adj[v]:
            if w==parent:continue
            if entry[w]<0:
                visit(w,v)
                if low[w]>entry[v]:
                    sub.append(timer-entry[w])
                if low[w]<low[v]:low[v]=low[w]
            elif entry[w]<low[v]:low[v]=entry[w]
    for v in range(n):
        if entry[v]!=-1:continue
        sub=[]
        visit(v,-1)
        s=timer-entry[v]
        sizes.append(s)
        pieces.extend((s,min(q,s-q)) for q in sub)
    sizes.sort(reverse=True)
    L,S=(sizes+[0])[:2]
    losses=[min(L-S,q) for s,q in pieces if s==L]
    total=sum(losses)
    return dict(largest=L,second=S,edges=len(codes),components=len(sizes),
                bridges=len(pieces),bulk_bridges=sum(q>=8 for s,q in pieces),
                worst=max(losses,default=0),sum_loss=total,
                random_loss=total/len(codes) if codes else 0.)

# A chain of six and a chain of five: cutting the long chain cannot cost more than one.
edges=[(i,i+1) for i in (0,1,2,3,4,6,7,8,9)]
assert measure([11*i+j for i,j in edges],11)['worst']==1
assert measure([12*i+j for i,j in edges+[(10,11)]],12)['worst']==0
assert measure([],5)['random_loss']==0
assert measure([1,2,5],3)['worst']==0
assert measure([1,7,13,19],5)['worst']==2

with (D/'tables/p1/frames.tsv').open() as file:
    ref=[r for r in csv.DictReader(file,delimiter='\t') if int(r['i'])>=500]
with (OUT/'independent.tsv').open() as file:
    alt={(r['run'],float(r['t_ns'])):r for r in csv.DictReader(file,delimiter='\t')}
assert len(alt)==len(ref)==2400
runs=defaultdict(list)
for r in ref:runs[r['run']].append(r)
assert len(runs)==12
frames=[]
summaries={}
for name,rows in sorted(runs.items()):
    with np.load(CACHE/(name+'.npz')) as z:
        e,ptr,t=z['e'],z['ptr'],z['time_ps']
    data=[]
    for r in sorted(rows,key=lambda r:int(r['i'])):
        i=int(r['i'])-350
        ns=float(r['t_ns'])
        assert abs(t[i]/1000-ns)<.001 and r['grid']=='std'
        m=measure(e[ptr[i]:ptr[i+1]].tolist())
        for k in ('largest','second','edges','components','bridges','bulk_bridges'):
            assert int(r[k])==m[k],(k,r[k],m[k])
        for k in ('largest','edges','worst','sum_loss','random_loss'):
            assert abs(float(alt[name,ns][k])-m[k])<1e-12
        data.append(dict(run=name,t_ns=ns,**m))
    assert [x['t_ns'] for x in data]==[i+.5 for i in range(500,700)]
    frames.extend(data)
    for block,L in [('full',data),('first',data[:100]),('second',data[100:])]:
        big=[x for x in L if x['worst']>=8]
        summaries[name,block]=dict(run=name,block=block,n=len(L),
          worst=mean(x['worst'] for x in L),random_loss=mean(x['random_loss'] for x in L),
          peak=max(x['worst'] for x in L),any_loss=sum(x['worst']>0 for x in L),
          ge8=len(big),ge8_nonfull=sum(x['largest']<600 for x in big))
tab('per_frame',frames)
tab('run_summary',list(summaries.values()))

paired=[]
for prefix in ('WFD_r','KWW_slo'):
    for block in ('full','first','second'):
        for j in (1,2,3):
            name=prefix+str(j)
            a,h=[summaries[name+'_'+u,block] for u in 'AH']
            paired.append(dict(pair=name,block=block,**{k:h[k]-a[k] for k in ('worst','random_loss','ge8','ge8_nonfull')}))
        for u in 'AH':
            ss=[summaries[prefix+str(j)+'_'+u,block] for j in (1,2,3)]
            print(prefix,block,u,*(f"{k}={mean(x[k] for x in ss):.7f}" for k in ('worst','random_loss')),
                  *(f"{k}={sum(x[k] for x in ss)}" for k in ('ge8','ge8_nonfull')))
tab('paired',paired)
print('Verified 2400 frames against source tables and independent graph deletions.')

