"""Average over frames, then over boxes; each packed box is followed through all four settings."""
from setup_io import *
import numpy as np
from scipy.stats import t
from statistics import mean,stdev
from math import sqrt
T=float(t.ppf(.975,5)); B=3.8100047
need(abs(B-float(t.ppf(.99375,5)))<1e-6,'Bonferroni')
def old_scale():
 w=[float(r['pct_water']) for r in read(P/'surface/paired_k5_minus_k25.tsv') if r['scope']=='all' and r['group']=='aromatic' and float(r['nm'])==.60]
 cc={(int(r['start']),int(r['k'])):100*(1-int(r['no_RR'])/int(r['onset_groups'])) for r in read(P/'P0d2/support.tsv') if r['minimum']=='8'}
 need(len(w)==3 and len(cc)==6,'history')
 return {'W':abs(mean(w)),'C':abs(mean(cc[i,5]-cc[i,25] for i in range(1,4)))}
def get():
 g=js(V/'geometry/summary.json')
 wt={r['arm']:r for r in read(D/'water/arm.tsv')}
 c={r['arm']:r for r in read(D/'contacts.tsv') if r['minimum']=='8'}
 blocks=[];data={}
 core=js(D/'core/checks.json')
 for z in core['sources']:
  a=z['arm'];f=D/'core'/(a+'.npz')
  need(sha(f)==z['digest'] and arms[a]['traj_sha']==z['source'],a)
  p=np.load(f)
  need(np.array_equal(p['time_ps'],np.arange(50500,350000,1000)),a)
  s=int(a[1]);k=int(a.split('_')[1][1:]);b=a[-1]
  z0=dict(arm=a,start=s,k=k,band=b)
  y={q:p[q] for q in ['O','G','degree','second','closure','components','isolates']}
  y['U_all']=p['U'].mean(1);y['I_all']=p['I'].mean(1);y['no_arom']=(p['U']==0).mean(1)
  for j in range(6):
   blocks.append(dict(**z0,t0=50.5+j*50,t1=99.5+j*50,**{q:v[50*j:50*(j+1)].mean() for q,v in y.items()}))
  d=dict(**z0,**{q:v.mean() for q,v in y.items()},W=float(wt[a]['W']),C=float(c[a]['C']) if c[a]['m']!='0' else np.nan)
  for n,x in [('300','primary300'),('30','water30')]:
   h=g[x]['arms'][a]; d['d_nm_'+n]=h['d_mean_nm'];d['phi30_'+n]=h['phi_within_30deg_fraction']
  need(abs(float(wt[a]['phi_in30_xtc'])-d['phi30_30'])<1.e-9,a)
  for key in 'pairs onset_frames m yes no_RR'.split():d[key]=int(c[a][key])
  data[a]=d
 need(len(data)==24,'cohort')
 return data,blocks
def contrast(x):
 a,b,c,d=x
 return {'mean_D':(a-b+c-d)/2,'D5':a-b,'D25':c-d,'RN':a-c,'RF':b-d,'interaction':(a-c)-(b-d)}
def judgement(lo,hi,delta):
 if lo>-delta and hi<delta:return 'small'
 if hi< -delta:return 'large_negative'
 if lo>delta:return 'large_positive'
 return 'undecided'
def process():
 data,blocks=get()
 old=old_scale();con=[];checks=[];levels=[]
 sets=[[data[f's{s}_k{k}_{b}'] for s in range(1,7)] for k in (5,25)for b in 'NF']
 for S in sets:
  levels.append(dict(k=S[0]['k'],band=S[0]['band'],**{q:mean(float(r[q])for r in S) for q in list(data[S[0]['arm']])[4:] if q not in ('m','yes','pairs','no_RR','onset_frames')},
   **{'pool_'+q:sum(r[q] for r in S) for q in ('m','yes','pairs','no_RR','onset_frames')}))
 for q in ['O','G','W','C','degree','closure','second','I_all','U_all']:
  factor=100 if q in ['O','G','W','C','closure','second'] else 1
  values=np.array([[float(h[q])*factor for h in S] for S in sets])
  for key,x in contrast(values).items():
   ind={'mean_D':[0,1,2,3],'D5':[0,1],'D25':[2,3],'interaction':[0,1,2,3],'RN':[0,2],'RF':[1,3]}[key]
   involved=[r for i in ind for r in sets[i]]
   def support(div):
    return q!='C' or all(r['onset_frames']>=2 and r['m']*old[q]/div>100 for r in involved)
   r=dict(metric=q,contrast=key,units='pp' if factor==100 else 'count')
   valid=bool(np.isfinite(x).all())
   est=mean(x) if valid else np.nan
   sd=stdev(x) if valid else np.nan
   ok=valid and sd>0 and support(4)
   r.update(mean=est,sd=sd,lo=est-T*sd/sqrt(6) if ok else 'NA',hi=est+T*sd/sqrt(6) if ok else 'NA',
            n_pos=int((x>0).sum()),n_neg=int((x<0).sum()),support=int(ok))
   r.update({f's{s+1}':v for s,v in enumerate(x)})
   r.update({f'omit{s+1}':mean(np.delete(x,s)) for s in range(6)})
   con.append(r)
   if q in old and key in ('RN','RF'):
    for div in [5,4,3]:
     good=ok and support(div)
     lo=est-B*sd/sqrt(6);hi=est+B*sd/sqrt(6)
     checks.append(dict(metric=q,contrast=key,mean=est,H=old[q],divisor=div,delta=old[q]/div,bonf_lo=lo if good else 'NA',bonf_hi=hi if good else 'NA',minimum_m=min(h['m'] for h in involved) if q=='C' else 'NA',decision=judgement(lo,hi,old[q]/div) if good else 'not_evaluable'))
 for f,r in [('levels',levels),('arms',list(data.values())),('blocks',blocks),('contrasts',con),('residual',checks)]:
  write(D/(f+'.tsv'),r)
 print('six packings',now(),old)
if __name__=='__main__':process()
