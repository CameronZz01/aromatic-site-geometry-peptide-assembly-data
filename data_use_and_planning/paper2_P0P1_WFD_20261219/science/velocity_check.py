"""Differences between branches that share the parent frame and the velocities (descriptive)."""
from pathlib import Path
from statistics import mean,stdev
import csv,hashlib,json
d=Path(__file__).resolve().parent
p=d/'branch'/'arms.tsv'
assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads((d/'branch'/'readout.json').read_text())['files']['arms.tsv']
with p.open() as f:r=list(csv.DictReader(f,delimiter='\t'))
assert len(r)==96
rows=[]
for m in sorted(set(x['mother'] for x in r)):
 rec=dict(mother=m,start=m[:2])
 for var in ['occupancy','w_ab']:
  z=[]
  for v in ['1','2']:
   a,b=sorted([x for x in r if x['mother']==m and x['v']==v],key=lambda x:int(x['target']))
   assert (a['target'],b['target'])==('5','25') and a['seed']==b['seed']
   assert int(a['frames'])==int(b['frames'])==1250
   rec[var+'_v'+v]=100*(float(a[var])-float(b[var]))
   z.append(rec[var+'_v'+v])
  rec[var+'_mean']=mean(z)
  rec[var+'_sign']='opposite' if z[0]*z[1]<0 else ('both_negative' if max(z)<0 else ('both_positive' if min(z)>0 else 'zero_present'))
 rows.append(rec)
assert len(rows)==24
for var in ['occupancy','w_ab']:
 from collections import Counter
 print(var,Counter(x[var+'_sign'] for x in rows))
 s=[mean(x[var+'_mean'] for x in rows if x['start']=='s'+str(i)) for i in range(1,7)]
 print(s,mean(s),stdev(s)/6**.5*2.570581835636)
with (d/'velocity_check.tsv').open('x') as f:
 w=csv.DictWriter(f,delimiter='\t',fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
