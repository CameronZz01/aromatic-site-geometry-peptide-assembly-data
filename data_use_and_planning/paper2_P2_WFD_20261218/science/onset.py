"""C. Count original unordered component-pair opportunities without a proximity filter."""
from setup_io import *
import numpy as np
from collections import Counter,defaultdict
def compute(a):
 z=np.load(D/'core'/(a+'.npz')); e=z['edge'].astype(np.int64); lab=z['comp']
 rows=[];opps=defaultdict(list)
 for t,sl in enumerate(np.split(e,np.searchsorted(e[:,0],np.arange(1,300)))[:-1]):
  c=lab[t];n=np.bincount(c,minlength=600)
  for m in (8,60):
   nc=int((n>=m).sum());opps[m].append(nc*(nc-1)//2)
 use=e[:,0]>0
 t,i,j,flag=e[use].T;t=t-1
 lo,hi=np.sort([lab[t,i],lab[t,j]],axis=0)
 keep=lo<hi; items=defaultdict(list)
 for idx in np.flatnonzero(keep):
  items[int(t[idx]),int(lo[idx]),int(hi[idx])].append(idx)
 for (fr,x,y),ids in sorted(items.items()):
  c=lab[fr];l=(c==x).sum();r=(c==y).sum()
  if min(l,r)<8:continue
  yes=int(flag[ids].sum());total=len(ids)
  rows.append(dict(arm=a,frame=fr,ca=x,cb=y,size_a=l,size_b=r,t_ns=50.5+fr,n_edges=total,n_RR=yes,
   status='mixed' if 0<yes<total else 'all_RR' if yes else 'no_RR',edges=';'.join(f'{i[h]}:{j[h]}:{flag[h]}' for h in ids)))
 out=[]
 for m in (8,60):
  rr=[z for z in rows if min(z['size_a'],z['size_b'])>=m]
  count=Counter(row['status'] for row in rr); ht=Counter(row['frame'] for row in rr)
  n0=len(rr);yes=n0-count['no_RR']; le=sum(v['n_edges'] for v in rr); aa=sum(v['n_RR'] for v in rr)
  need(len(opps[m])==299 and all(ht[fr]<=cnt for fr,cnt in enumerate(opps[m])),'opportunities')
  out.append(dict(arm=a,minimum=m,pairs=sum(opps[m]),frames_with_pairs=sum(u>0 for u in opps[m]),onset_frames=len(ht),m=n0,
    max_count=max(ht.values(),default=0),max_weight=max(ht.values())/n0 if n0 else 'NA',
    all_RR=count['all_RR'],mixed=count['mixed'],no_RR=count['no_RR'],yes=yes,C=yes/n0 if n0 else 'NA',
    onset_edges=le,RR=aa,edge_RR=aa/le if le else 'NA'))
 return out,rows
if __name__=='__main__':
 results=[];groups=[]
 for a in sorted(arms):
  x,y=compute(a);results.extend(x);groups.extend(y)
 write(D/'contacts.tsv',results);write(D/'groups.tsv',groups)
 print(now(),len(results),len(groups))
