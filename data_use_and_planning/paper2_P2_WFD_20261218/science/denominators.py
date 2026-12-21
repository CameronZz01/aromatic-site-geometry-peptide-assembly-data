"""Post-read arithmetic only. Rates per eligible unordered original component-pair time are not kinetic rates."""
from setup_io import *
import numpy as np
from statistics import mean
a=read(D/'arms.tsv')
count=read(D/'contacts.tsv')
grp=read(D/'groups.tsv')
out=[];levels=[]
for r in count:
 name=r["arm"];m=int(r['minimum']);z=np.load(D/'core'/(name+'.npz'))
 sizes=[np.bincount(v,minlength=600)for v in z['comp'][:-1]]
 n=[int(np.sum(s>=m))for s in sizes]
 opportunities=sum(q*(q-1)//2 for q in n)
 G=[v for v in grp if v['arm']==name and min(int(v['size_a']),int(v['size_b']))>=m]
 hits=sum(int(v['n_RR'])>0 for v in G)
 need(opportunities==int(r['pairs']) and hits==int(r['yes']) and len(G)==int(r['m']),'denominator')
 out.append(dict(arm=name,k=int(name.split('_')[1][1:]),band=name[-1],minimum=m,pairs=opportunities,connected=len(G),RR=hits,none=len(G)-hits,**{k:1000*v/opportunities if opportunities else None for k,v in [('any_per1000',len(G)),('RR_per1000',hits),('nonRR_per1000',len(G)-hits)]}))
for m in (8,60):
 for k in (5,25):
  for b in 'NF':
   x=[r for r in out if (r['k'],r['band'],r['minimum'])==(k,b,m)]
   need(len(x)==6,'n')
   levels.append(dict(k=k,band=b,minimum=m,**{q:sum(r[q] for r in x)for q in ('pairs','connected','RR','none')},**{q:mean(r[q] for r in x) if all(r[q]!=None for r in x) else 'NA' for q in ['any_per1000','RR_per1000','nonRR_per1000']}))
write(D/'opportunity_by_arm.tsv',out);write(D/'opportunity.tsv',levels)
time=[]
for k in ('5','25'):
 for b in 'NF':
  for i in range(6):
   sub=[r for r in read(D/'blocks.tsv') if (r['band'],r['k'],float(r['t0']))==(b,k,50.5+i*50)]
   need(len(sub)==6,'time')
   time.append(dict(k=k,band=b,start_ns=sub[0]['t0'],end_ns=sub[0]['t1'],**{q:mean(float(r[q]) for r in sub) for q in ['O','G','degree','second','closure','I_all','U_all']}))
write(D/'timeline.tsv',time)
