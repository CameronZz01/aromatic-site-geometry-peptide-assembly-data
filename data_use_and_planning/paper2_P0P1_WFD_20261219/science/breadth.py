"""Composition of partner counts in the WFD runs (post hoc); U - I is a count."""
from pathlib import Path
from statistics import mean
import csv
D=Path(__file__).resolve().parent
def rows(path):
 with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
old=rows(D.parent.parent/'paper2_manuscript_v0.23.3/tables/network_paired.tsv')
r=rows(D/'native/paired.tsv')
l=rows(D/'native/windows.tsv')
out=[]
for model in ['adapted','native']:
 for i in ['1','2','3']:
  a,b=sorted([v for v in l if v['model']==model and float(v['r_nm'])==.6 and v['lo']=='50' and v['hi']=='350' and v['start']==i],key=lambda x:x['arm'])
  assert a['arm']=='A' and b['arm']=='H'
  pair,=[v for v in r if v['model']==model and float(v['r_nm'])==.6 and v['lo']=='50' and v['hi']=='350' and v['start']==i]
  v={'model':model,'packing':i}
  for k in ['I','U','degree','G','O','closure','noarom']:
   v[k]=float(b[k])-float(a[k]);assert abs(v[k]-float(pair[k]))<1e-8
  v['one_site_only']=v['U']-v['I'];v['site_partner_sum']=v['I']+v['U']
  assert abs(v['one_site_only']-((float(b['U'])-float(b['I']))-(float(a['U'])-float(a['I']))))<1e-9
  out.append(v)
 sub=out[-3:]
 out.append(dict(model=model,packing='mean',**{k:mean(s[k] for s in sub) for k in list(sub[0])[2:]}))
for x in out:
 if x['packing']=='mean':print(x)
with (D/'composition.tsv').open('x') as f:
 t=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t');t.writeheader();t.writerows(out)
print('Old single-term perturbations, different N for Phe sequences')
for seq in ['WFD','KWW','KFF','FFK']:
 m=[v for v in old if v['seq']==seq and v['window']=='main' and v['arm']=='H' and v['lag']=='1']
 assert {v['start'] for v in m}==set('123') and len(m)==3
 print(seq,[(key,round(mean(float(v[key])for v in m),6),sum(float(v[key])>0 for v in m)) for key in ('degree','transitivity','lcc')])
