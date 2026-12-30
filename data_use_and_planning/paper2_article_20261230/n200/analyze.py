"""Joint two-site participation in the 200-peptide boxes: levels, contrasts and summaries."""
from pathlib import Path
import csv, json
from fractions import Fraction
from statistics import mean
from itertools import product
here=Path(__file__).resolve().parent
SOURCE=here.parents[2]/'peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json'
arms=['X|X','Y|X','X|Y','Y|Y']
windows=['primary','late']
seqs=['WFD','KWW']
bins=['E1','COL2','ROW2','SAME','CROSS','E3','E4']
def emit(name,records):
    with (here/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for r in records:
            w.writerow({k:(f'{float(x):.12f}' if isinstance(x,Fraction) else x) for k,x in r.items()})
def extract(path):
    parts=json.loads(Path(path).read_bytes())['parts']
    result=[]
    for s in seqs:
        part,=[p for p in parts if 'earlier '+s+' term-operation' in p['label']]
        for r in part['runs']:
            if r['lag_ns']!=1 or r['window'] not in windows: continue
            row=dict(window=r['window'],sequence=s,start=r['block'],arm=r['cell'],
                     total=r['M'],**{b:r['n.'+b] for b in bins})
            assert abs(row['total']/299-r['pairs_per_time'])<1e-11
            result.append(row)
    assert len(result)==96
    emit('counts.tsv',result)
extract(SOURCE)
levels={}
with (here/'counts.tsv').open() as f:
    for r in csv.DictReader(f,delimiter='\t'):
        w,s,b,c=[r[x] for x in ['window','sequence','start','arm']]
        n=int(r['total'])
        counts={k:int(r[k]) for k in bins}
        assert n==sum(counts.values()) and n>0 and min(counts.values())>=0
        m=sum(counts[k] for k in ['SAME','CROSS','E3','E4'])
        t,p=[counts[k] for k in ('COL2','ROW2')]
        if c!='Y|X': t,p=p,t
        x=Fraction(t+m,n)
        y=Fraction(p+m,n)
        joint=Fraction(m,n)
        ref=x*y
        assert 0<=joint<=min(x,y)<=max(x,y)<=1
        assert joint-ref==Fraction(m*counts['E1']-t*p,n*n)
        n2=t+p+counts['SAME']+counts['CROSS']
        within=-Fraction(t*p,n*n2) if n2 else Fraction(0)
        high=counts['E3']+counts['E4']
        between=Fraction(high,n)+(Fraction((n2-p)*(n2-t),n*n2) if n2 else 0)-ref
        assert within+between==joint-ref
        key=(w,s,b,c)
        assert key not in levels
        levels[key]=dict(window=w,sequence=s,start=b,arm=c,n=n,
            target=x,partner=y,target_only=x-joint,observed=joint,
            product=ref,residual=joint-ref,within=within,between=between,disjoint=Fraction(counts['SAME']+counts['CROSS'],n),
            dense=Fraction(counts['E3']+counts['E4'],n),joint_per_time=Fraction(m,299))
assert len(levels)==96
emit('levels.tsv',list(levels.values()))
out=[]
for w,s,b,i in product(windows,seqs,'AB','123'):
    four=[levels[w,s,b+i,c] for c in arms]
    rec=dict(window=w,sequence=s,start=b+i)
    for k in ('target','target_only','observed','product','residual','disjoint','dense','within','between','joint_per_time'):
        a,t,p,y=[arm[k] for arm in four]
        scale=1 if k.endswith('_time') else 100
        rec[k+'_retained']=scale*(t-a)
        rec[k+'_removed']=scale*(y-p)
        rec[k+('_diff' if scale==1 else '_pp')]=scale*((y-p)-(t-a))
    assert rec['residual_pp']==rec['observed_pp']-rec['product_pp']
    assert rec['target_pp']==rec['observed_pp']+rec['target_only_pp']
    assert rec['observed_pp']==rec['disjoint_pp']+rec['dense_pp']
    assert rec['within_pp']+rec['between_pp']==rec['residual_pp']
    out.append(rec)
emit('starts.tsv',out)
summary=[]
for w,s,b in product(windows,seqs,['A','B','all']):
    sub=[v for v in out if v['window']==w and v['sequence']==s and (b=='all' or v['start'][0]==b)]
    z=dict(window=w,sequence=s,batch=b,n=len(sub))
    for key in ('observed_pp','product_pp','residual_pp','target_only_pp','target_pp','disjoint_pp','dense_pp','within_pp','between_pp'):
        vals=[r[key] for r in sub]
        z[key]=mean(vals)
        z[key+'_min']=min(vals)
        z[key+'_max']=max(vals)
        z[key+'_positive']=sum(v>0 for v in vals)
    summary.append(z)
    print(w,s,b,*(f'{float(z[k]):.4f}' for k in ('observed_pp','product_pp','residual_pp')))
emit('summary.tsv',summary)
