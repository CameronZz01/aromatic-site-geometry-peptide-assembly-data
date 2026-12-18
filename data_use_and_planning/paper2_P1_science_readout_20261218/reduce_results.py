from extract import *
from scipy.optimize import linear_sum_assignment
OUT=D/'results'
cols=['d','q','share','degree','transitivity','lcc','lcc2','isolate_fraction','reach','components','k_sd','wedges','triangles','U','I','noarom','two_nontrivial','R']
def save(n,df):df.to_csv(OUT/(n+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.12g')
def data():
 f0=original()
 s0=pd.read_csv(P/'results/steps.tsv',sep='\t')
 m=pd.read_csv(P/'results/sources.tsv',sep='\t')
 names=sorted(pd.read_csv(M/'acceptance.tsv',sep='\t').run)
 need(len(names)==len(list(Z.glob('*.s.tsv')))==18,'incomplete')
 F=[];S=[];geomraw={}
 for n in sorted(f0.run.unique())+names:
  base=len(F)<12
  if base:
   f=f0[f0.run==n].sort_values('i').copy()
   s=s0[(s0.run==n)&(s0.grid=='std')].copy()
   path=m[m.source.str.endswith('/'+n+'.npz')& ~m.source.str.contains('early')].iloc[0]
   p=P.parent.parent/path.source; need(sha(p)==path.sha256,p)
   with np.load(p) as raw:
    t=raw['time_ps'];sel=np.flatnonzero(t>0)
    need(np.array_equal(t[sel]/1000,f.t_ns),n)
    dist=raw['d_nm'][sel];phi=raw['phi_deg'][sel,:,0 if n.startswith('WFD') else 1]
    I=raw['n_shared'][sel].astype(int);U=raw['n_site0'][sel]+raw['n_site1'][sel]-I
  else:
   f=pd.read_csv(Z/(n+'.f.tsv'),sep='\t');s=pd.read_csv(Z/(n+'.s.tsv'),sep='\t')
   with np.load(Z/(n+'.npz')) as raw:
    dist,phi,U,I=(raw[c] for c in ['d_nm','phi','arom_U','arom_I'])
    need(np.array_equal(raw['time_ps']/1000,f.t_ns),n)
  need(len(f)==350 and len(s)==689 and phi.shape==dist.shape==(350,600) and np.isfinite(dist).all() and np.isfinite(phi).all(),n)
  d=dist.astype(float);a=phi.astype(float)
  fr=np.nanmean(np.divide(I,U,out=np.full(I.shape,np.nan),where=U>0),axis=1)
  need(np.allclose(fr,f.share,atol=1e-10,rtol=0),n+' O')
  f['U']=U.mean(axis=1);f['I']=I.mean(axis=1);f['noarom']=(U==0).mean(axis=1)
  f['d']=d.mean(1);f['q']=(abs((a-mapping(n[:3])[3]+180)%360-180)<=30).mean(1)
  f['R']=abs(np.exp(1j*np.deg2rad(a)).mean(axis=1))
  f['triangles']=f.closed/3;f['two_nontrivial']=(f.components-f.isolates>=2)*1.
  for df in [f,s]:
   df['k']={'A':75,'H':0,'k5':5,'k25':25}[n.split('_')[-1]]
  geomraw[n,base]=d,a
  F.append(f);S.append(s)
 f=pd.concat(F,ignore_index=True);s=pd.concat(S,ignore_index=True)
 need(not f.duplicated(['run','i']).any() and len(f)==10500,'grid')
 need(not s.duplicated(['run','i','lag']).any(),'step duplicate')
 save('frames',f)
 return f,s,geomraw
def ranges(f,s,raw):
 rows=[];dyn=[];hists=[]
 for run,df in f.groupby('run'):
  by=s[s.run==run]
  row=df.iloc[0];meta=dict(run=run,seq=row.seq,start=row.start,k=row.k,arm=row.arm)
  limits=[(a,a+50) for a in range(0,int(df.i.max())+1,50)]+[(50,350)]
  if df.i.max()>350:limits+=[(350,700),(500,600),(600,700),(500,700)]
  for lo,hi in limits:
   a=df[(df.i>=lo)&(df.i<hi)]
   need(len(a)==hi-lo,'grid sizes')
   d,phi=raw[run,lo<350 and row.arm in ('A','H')]
   dr=d[lo%350:lo%350+hi-lo].ravel()
   m=dict(**meta,lo=lo,hi=hi,frames=len(a))
   q=np.quantile(dr,[.1,.25,.5,.75,.9])
   rows.append(dict(**m,**a[cols].mean().to_dict(),**dict(zip(['d10','d25','d50','d75','d90'],q))))
   if hi-lo>=200:
    bins=np.arange(0,3.01,.05);counts=np.histogram(dr,bins)[0]
    need(sum(counts)==len(dr),'hist range')
    hists.extend(dict(**m,left_nm=bins[j],right_nm=bins[j+1],count=c,fraction=c/len(dr)) for j,c in enumerate(counts))
   for tau in (1,10):
    g=by[(by.i>=lo)&(by.i+tau<hi)&(by.lag==tau)].sort_values('i')
    need(len(g)==hi-lo-tau,'step count')
    z=g[r.dc].copy()
    z.iloc[-tau:,9:13]=0;z.iloc[-tau:,14]=0
    t=z.sum().to_dict()
    need(t['G']-t['L']==a.same.tail(tau).sum()-a.same.head(tau).sum(),run+' gain loss')
    rec=dict(**m,lag=tau,**t)
    for key,i,j in [('cross_rate','cross','cross_opp'),('p_gain','G','cross_opp'),('p_loss','L','same0'),('loss_edge','lost','E0'),('cross_ret','cross_kept','cross_test'),('gain_ret','G_kept','G_test')]:
     rec[key]=r.div(t[i],t[j])
    rec['cross_per_step']=t['cross']/len(g)
    dyn.append(rec)
 w=pd.DataFrame(rows);end=pd.DataFrame(dyn)
 save('run_windows',w);save('endpoints',end);save('distance_hist',pd.DataFrame(hists))
 save('means',w.groupby(['seq','lo','hi','k'])[cols+['d10','d50','d90']].mean().reset_index())
 main=w[(w.lo==50)&(w.hi==350)]
 for seq,arm,expect in [('WFD','A',[1.124,.1712,.804]),('WFD','H',[.601,.3606,.411]),('KWW','A',[1.153,.1397,.818]),('KWW','H',[.611,.3686,.310])]:
  obs=main[(main.seq==seq)&(main.arm==arm)][['d','share','lcc']].mean()
  need(np.allclose(obs,expect,atol=.00051),(seq,arm,obs))
 return w

def compare(f,w):
 allpairs=[];ms=[];raw=[]
 for seq in ['KWW','WFD']:
  for start in [1,2,3]:
   windows=w[(w.seq==seq)&(w.start==start)]
   frames=f[(f.seq==seq)&(f.start==start)]
   for hiK,loK in itertools.combinations([75,25,5,0] if seq=='WFD' else [75,0],2):
    desc=dict(seq=seq,start=start,from_k=hiK,to_k=loK)
    a=windows[windows.k==hiK].set_index(['lo','hi'])
    h=windows[windows.k==loK].set_index(['lo','hi'])
    for lo,hi in a.index.intersection(h.index):
     raw.append(dict(**desc,lo=lo,hi=hi,**{c:h.loc[(lo,hi),c]-a.loc[(lo,hi),c] for c in cols}))
    for lo,hi in ([(50,350),(500,700)] if (hiK,loK)==(75,0) else [(50,350)]):
     for band,tol,dt in [('main',.10,5),('wide',.20,10)]:
      sub=[];ct=[]
      for left in range(lo,hi,50):
       block=frames[(frames.i>=left)&(frames.i<left+50)]
       x,y=[block[block.k==val].sort_values('i').reset_index(drop=True) for val in (loK,hiK)]
       need(len(x)==len(y)==50,'incomplete block')
       de=abs(np.subtract.outer(x.edges.values,y.edges.values))
       tm=abs(np.subtract.outer(x.i.values,y.i.values))
       ok=(2*de<=tol*600+1e-9)&(tm<=dt)
       row,col=linear_sum_assignment(np.where(ok,de*1000+tm,100000000))
       ij=[(i,j) for i,j in zip(row,col) if ok[i,j]]
       ct.append(len(ij))
       for i,j in ij:
        sub.append(dict(**desc,lo=lo,hi=hi,band=band,block=left,from_ns=y.t_ns[j],to_ns=x.t_ns[i],
         abs_dt=tm[i,j],abs_dk=de[i,j]/300,**{c:x[c][i]-y[c][j] for c in cols}))
      good=sum(ct)>=(hi-lo)//2 and min(ct)>=10
      mt=dict(**desc,lo=lo,hi=hi,band=band,pairs=len(sub),per_block=','.join(map(str,ct)),ok=int(good))
      if sub:mt.update(pd.DataFrame(sub)[['abs_dk','abs_dt']+cols].mean().to_dict())
      ms.append(mt);allpairs.extend(sub)
 raw=pd.DataFrame(raw);ms=pd.DataFrame(ms)
 save('contrasts',raw);save('matched',ms);save('frame_pairs',pd.DataFrame(allpairs))
 key=['seq','from_k','to_k','lo','hi']
 ave=raw.groupby(key)[cols].mean().reset_index()
 save('contrast_means',ave)
 d=ms[(ms.band=='main')&(ms.from_k==75)&(ms.to_k==0)]
 for seq,lo,support in [('WFD',50,[217,223,194]),('WFD',500,[109,143,145]),('KWW',50,[0,0,0])]:
  need(d[(d.seq==seq)&(d.lo==lo)].pairs.tolist()==support,'original supports')
 for seq in ('KWW','WFD'):
  part=raw[(raw.seq==seq)&(raw.lo==500)&(raw.hi==700)]
  two=ave[(ave.seq==seq)&(ave.hi-ave.lo==100)]
  need(len(part)==3 and len(two)==2,'n')
  sustained=bool((two.lcc<=-.10).all() and (part.lcc<0).all() and (two.transitivity>=.02).all())
  narrow=bool((two.lcc.abs()<=.05).all() and (part.lcc.abs()<=.1).all())
  match=d[(d.seq==seq)&(d.lo==500)]
  print('P1a',seq,'sustained',sustained,'narrow',narrow,'matched support',match.ok.tolist(),'counts',match.pairs.tolist())
  print(part[['start','lcc','degree','share','transitivity','lcc2','reach']].round(5).to_string(index=False))
 print('P1b')
 print(raw[(raw.seq=='WFD')&(raw.lo==50)&(raw.hi==350)][['start','from_k','to_k','d','q','share','degree','transitivity','lcc']].round(5).to_string(index=False))
if __name__=='__main__':
 OUT.mkdir(exist_ok=True)
 f,s,geomraw=data()
 w=ranges(f,s,geomraw)
 compare(f,w)
 print('OK')


