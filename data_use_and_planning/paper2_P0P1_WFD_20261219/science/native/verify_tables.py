"""Sum the per-frame tables with separate code, including the earlier contrasts at 0.60 nm."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import fmean

d=Path(__file__).resolve().parent
def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def verify():
    assert __debug__
    for file,h in json.loads((d/'results.json').read_text())['sha256'].items():
        assert hashlib.sha256((d/file).read_bytes()).hexdigest()==h
    frames=read(d/'frames.tsv')
    data={}
    for row in frames:
        key=(row['name'],float(row['r_nm']),int(row['t_ps']))
        assert key not in data
        data[key]=row
    historical=read(d.parents[2]/'paper2_P1_science_readout_20261218/results/contrasts.tsv')
    history={(int(x['start']),int(x['lo']),int(x['hi'])):x for x in historical
             if x['seq']=='WFD' and x['from_k']=='75' and x['to_k']=='0' and int(x['hi'])<=350}
    assert len(history)==24 and len(frames)==6300
    keys={'O':'share','G':'lcc','I':'I','U':'U','degree':'degree','q':'q','d_nm':'d',
          'closure':'transitivity','second':'lcc2','W':None,'n_water':None}
    pairs=read(d/'paired.tsv')
    for row in pairs:
        start,lo,hi=[int(row[k]) for k in ['start','lo','hi']]
        model=row['model']
        r=float(row['r_nm'])
        def series(arm):
            return [data[f'r{start}_{arm}',r,i*1000+500] for i in range(lo,hi)]
        H,A=series('H'),series('A')
        for metric,prev in keys.items():
            new=fmean(float(h[metric])-float(a[metric]) for h,a in zip(H,A))
            if model!='native' and prev is None:
                assert row[metric]=='NA'
                continue
            old=float(history[start,lo,hi][prev]) if prev else None
            value=new if model=='native' else old if model=='adapted' else new-old
            assert abs(float(row[metric])-value)<1e-9,(model,start,r,metric)
    means=read(d/'means.tsv')
    for row in means:
        peers=[p for p in pairs if all(p[k]==row[k] for k in ('lo','hi','model','r_nm'))]
        assert sorted(p['start'] for p in peers)==['1','2','3']
        for metric in keys:
            if row[metric]!='NA':
                assert abs(float(row[metric])-fmean(float(p[metric]) for p in peers))<1e-9
    print('PASS:',len(frames),'frame-radius rows;',len(history),'historical H-A windows;',len(pairs),'paired rows;',len(means),'means.')

if __name__=='__main__':
    verify()
