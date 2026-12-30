"""Run totals and paired differences of the common probe, and surface areas on the same 30 frames (Figures 4c,d and S28)."""
from pathlib import Path
import numpy as np
import pandas as pd

D=Path(__file__).resolve().parent
P=D.parents[1]
SURFACE=P/'paper2_manuscript_v0.29.1/source/surface'
OUT=D.parent/'figure_source/data/cross'

f=pd.read_csv(D/'frames.tsv',sep='\t',keep_default_na=False)
keys=['seq','mode','start','probe','cut_nm']
assert len(f)==16200 and not f.duplicated(keys+['j']).any()
assert f.groupby(keys).size().eq(30).all() and (f.ps==50500+10000*f.j).all()
assert (f.a<=f.s).all() and (f.s<=f.trials).all() and (f.a>=0).all()
for metric in ('s','a'):
    g=f.pivot(index=['uid','j','probe'],columns='cut_nm',values=metric)
    assert (np.diff(g.to_numpy(),axis=1)<=0).all()
    g=f.pivot(index=['uid','j','cut_nm'],columns='probe',values=metric)
    assert (g.bead>=g.own).all() and (g.bead>=g.fixed_WFD).all()
z=f.groupby(keys)[['s','a','trials']].sum()
z['S']=100*z.s/z.trials
z['A']=100*z.a/z.trials
z['E']=z.S-z.A
z['B']=100*(1-z.a/z.s)
z.to_csv(OUT/'runs.tsv',sep='\t')
rows=[]
for idx,r in z.iterrows():
    seq,arm,k,typ,t=idx
    if arm=='A':continue
    ctrl=z.loc[(seq,'A',k,typ,t)]
    rows.append(dict(zip(keys,idx),**{col:r[col]-ctrl[col] for col in 'SAEB'}))
q=pd.DataFrame(rows)
assert len(q)==351
q.to_csv(OUT/'pairs.tsv',sep='\t',index=False)

f2=pd.read_csv(SURFACE/'pairs.tsv',sep='\t')
base=f2[f2.operation.isin(['single','double'])].copy()
base['mode']=base.difference.str.split('-').str[0]
assert len(base)==42
tab=base.groupby(['seq','mode','probe_nm'])[['aro_self','aro_full','aro_buried','aro_share_pct','total_full','aro_minus_other_buried_pp']].mean()
tab.to_csv(OUT/'sasa_context.tsv',sep='\t')

f=pd.read_csv(SURFACE/'frames.tsv.gz',sep='\t')
q=pd.read_csv(P/'paper2_mixed_beads_surface_and_probe_20261223/sasa/qc.tsv',sep='\t')
a=f.merge(q[['uid','sequence','arm','start']],on='uid',validate='many_to_one')
a=a[a.arm.isin(['A','H','OFF'])]
cols=['aro_self','aro_full','aro_buried','aro_share_pct','total_full','aro_minus_other_buried_pp']
prior=pd.read_csv(SURFACE/'pairs.tsv',sep='\t')
g=[]
for r in [300,30]:
    x=a if r==300 else a[(a.time_ns-50.5)%10==0]
    assert len(x)==42*r*2
    m=x.groupby(['sequence','start','probe_nm','arm'])[cols].mean()
    for (seq,j,p,arm),v in m.iterrows():
        if arm=='A':continue
        z=v-m.loc[(seq,j,p,'A')]
        if r==300:
            old=prior[(prior.seq==seq)&(prior.start==j)&(prior.probe_nm==p)&(prior.difference==arm+'-A')]
            assert len(old)==1 and np.allclose(z.to_numpy(),old[cols].to_numpy()[0],rtol=0,atol=1e-10)
        g.append(dict(seq=seq,mode=arm,frames=r,probe_nm=p,start=j,**z.to_dict()))
df=pd.DataFrame(g)
df.to_csv(OUT/'sameframes.tsv',sep='\t',index=False)
print('wrote runs, pairs, sasa_context, sameframes')
