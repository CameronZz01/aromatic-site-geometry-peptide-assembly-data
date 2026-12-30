"""Paired differences plotted in Figures 2 and 3."""
import csv
from itertools import product
from pathlib import Path
import statistics as st
import math
import json
import hashlib

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
M29=ROOT.parent/'paper2_manuscript_v0.29.1'
DATA=HERE/'data'
QA=HERE/'qa'
OUT=ROOT/'figures'
INPUT={'across_sequences':ROOT/'kww_beads',**dict.fromkeys(('arms','contrasts','primary','probes'),ROOT/'kww')}
FILES={'wfd_paths':M29/'source/arms.tsv','wfd_sites':M29/'assets/data/recount_three_cutoffs.tsv'}
for p in (QA,OUT): p.mkdir(exist_ok=True)
SEQ=('WFD','KWW')
CELLS=('Q5_TC5','Q4_TC5','Q5_SC4','Q4_SC4')
CONTRASTS={'RF':('F25','F5'),'RN':('N25','N5'),'D25':('F25','N25'),'D5':('F5','N5')}
METRICS='UISAG'
account={}

def read(name):
    f=FILES.get(name) or INPUT[name]/(name+'.tsv')
    with f.open() as stream:
        rows=list(csv.DictReader(stream,delimiter='\t'))
    account[name]={'raw_rows':len(rows),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
    return rows

def write(name,rows):
    with (DATA/(name+'.tsv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)

def same(a,b):
    assert math.isclose(a,b,rel_tol=0,abs_tol=2e-11),(a,b)

def beads():
    rows=read('across_sequences')
    store={}
    for r in rows:
        k=(float(r['cut_nm']),r['cell'],r['sequence'],int(r['packing']))
        assert k not in store
        missing=k[2]=='WFD' and k[0]!=.60
        assert all((r[site+'_'+a]=='NA')==missing for site in ('site1','site2') for a in ('A','H','delta'))
        for arm in 'AH':
            def v(x):return float(r[x+'_'+arm])
            same(v('U'),v('L')-v('I'))
            if not missing: same(v('L'),v('site1')+v('site2'))
            same(v('one'),v('U')-v('I'))
        keys=('U','I','L','one','G_pct')+(() if missing else ('site1','site2'))
        d={x:float(r[x+'_H'])-float(r[x+'_A']) for x in keys}
        for x in d: same(d[x],float(r[x+'_delta']))
        assert 0<=float(r['G_pct_A'])<=100 and 0<=float(r['G_pct_H'])<=100
        assert d['I']>0 and all(d[x]*(1 if k[1].endswith('TC5') else -1)>0 for x in ['U','G_pct'])
        store[k]=dict(sequence=k[2],cell=k[1],packing=k[3],GI=float(r['G_pct_A']),GF=float(r['G_pct_H']),**d)
    assert set(store)==set(product([.55,.60,.65],CELLS,SEQ,range(1,4)))
    selected={(cell,seq):[store[.60,cell,seq,i] for i in range(1,4)] for cell,seq in product(CELLS,SEQ)}
    write('figure2_values',[row for g in selected.values() for row in g])
    account['across_sequences'].update(display=24,sensitivity_only=48,unavailable_site_splits='24 non-primary WFD rows only; no imputation')
    return selected

def grid():
    arms={}
    def insert(key,**measure):
        rec=arms.setdefault(key,{})
        assert not rec.keys() & measure.keys()
        rec.update(measure)
    for r in read('wfd_sites'):
        if (r['beads'],r['seq'],float(r['cutoff_nm']))!=('adapted','WFD',.60):continue
        if r['arm'] not in ('N5','F5','N25','F25'):continue
        insert(('WFD',r['arm'],int(r['start'])),I=float(r['I']),U=float(r['U']),G=100*float(r['G']))
    for r in read('wfd_paths'):
        if r['probe']!='WFD' or r['window']!='all' or float(r['cut_nm'])!=.4:continue
        s,k,b=r['arm'].split('_')
        insert(('WFD',b+k[1:],int(s[1:])),S=float(r['S']),A=float(r['A']))
    for r in read('arms'):
        insert(('KWW',r['band']+r['k'],int(r['start'])),**{m:float(r[m]) for m in 'UIG'})
    for r in read('probes'):
        if r['probe']!='WFD' or float(r['cut_nm'])!=.4:continue
        assert int(r['trials'])==8640000
        for m in 'SA':same(float(r[m]),100*int(r[m.lower()])/int(r['trials']))
        insert(('KWW',r['band']+r['k'],int(r['start'])),S=float(r['S']),A=float(r['A']))
    assert set(arms)==set(product(SEQ,['F5','N5','F25','N25'],range(1,7)))
    for v in arms.values():
        assert set(v)==set(METRICS) and 0<=v['A']<=v['S']<=100 and 0<=v['I']<=v['U'] and 0<=v['G']<=100
    for tag in ('arms','probes','wfd_sites','wfd_paths'): account[tag]['display_arms']=24
    groups={}
    for (tag,(before,after)),seq in product(CONTRASTS.items(),SEQ):
        g=[]
        for i in range(1,7):
            lo,hi=arms[seq,before,i],arms[seq,after,i]
            row=dict(contrast=tag,sequence=seq,packing=i,reference=before,comparison=after)
            for m in METRICS:row.update({m+'_before':lo[m],m+'_after':hi[m],m:hi[m]-lo[m]})
            g.append(row)
        groups[tag,seq]=g
    for name,n in [('contrasts',20),('primary',6)]:
        combos=set()
        for r in read(name):
            m,t=r['metric'],r['contrast']
            if m not in list(METRICS) or t not in CONTRASTS:continue
            if m in 'SA' and (r['probe']!='WFD' or float(r['cut_nm'])!=.4):continue
            if m not in 'SA' and r['probe']:continue
            assert (m,t) not in combos
            combos.add((m,t))
            values=[u[m] for u in groups[t,'KWW']]
            for i,x in enumerate(values,1):same(x,float(r['s'+str(i)]))
            same(st.mean(values),float(r['mean']))
            if name=='primary':
                assert r['decision']=='PASS'
                assert all(x*(1 if m!='A' else -1)>0 for x in values)
        assert len(combos)==n
        account[name]['crosschecks']=len(combos)
    for t,row in zip(CONTRASTS,[(.667,.349,.061,-.248,-9.03),(.787,.259,.188,-.414,-7.58),(-.730,.497,-1.026,-.104,-5.90),(-.610,.407,-.899,-.270,-4.44)]):
        for m,ref in zip(METRICS,row):
            assert round(st.mean(r[m] for r in groups[t,'WFD']),2 if m=='G' else 3)==ref,(m,t,ref)
    write('figure3_values',[r for g in groups.values() for r in g])
    summary=[]
    for (t,seq),g in groups.items():
        for m in METRICS:
            x=[r[m] for r in g]
            summary.append(dict(contrast=t,sequence=seq,measure=m,mean=st.mean(x),minimum=min(x),maximum=max(x),positive=sum(j>0 for j in x),negative=sum(j<0 for j in x)))
    write('figure3_summary',summary)
    return groups

if __name__=='__main__':
    beads();grid()
    (QA/'input_checks.json').write_text(json.dumps(account,indent=2)+'\n')
    print('Verified 72 rows at three cutoffs, 24 illustrated pairs, 48 within-packing contrasts and five measurements.')
