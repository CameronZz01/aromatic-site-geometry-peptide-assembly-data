"""Feasibility only. Overlap mass on the existing primary-window .05 nm distance grid."""
import numpy as np
from pathlib import Path
import pandas as pd
import itertools
D=Path(__file__).resolve().parent
P=D.parent/'paper2_P1_science_readout_20261218'
a=pd.read_table(P/'results/distance_hist.tsv').query('seq=="WFD" and lo==50 and hi==350')
rows=[]
for s in [1,2,3]:
    h={}
    for k in [75,25,5,0]:
        z=a[(a.start==s)&(a.k==k)].sort_values('left_nm')
        assert z['count'].sum()==180000 and len(z)==60
        h[k]=z['count'].values/180000
    for x,y in itertools.combinations(h,2):
        rows.append([s,x,y,'distance',np.minimum(h[x],h[y]).sum()])
    joint=[]
    for k in [25,5]:
        with np.load(P/'cache'/f'WFD_r{s}_k{k}.npz') as z:
            t=z['time_ps'];ii=(t>=50000)&(t<350000)
            d=z['d_nm'][ii].ravel().astype(float);phi=z['phi'][ii].ravel().astype(float)
            assert len(d)==180000 and np.all(np.isfinite(phi))
            two=np.histogram2d(d,(phi+167.7+180)%360,bins=(np.arange(61)*.05,np.arange(0,361,30)))[0]/len(d)
            assert abs(two.sum()-1)<1e-10 and abs(two.sum(1)-h[k]).sum()<0.001
            joint.append(two)
    rows.append([s,25,5,'distance_phi30',np.minimum(*joint).sum()])
f=pd.DataFrame(rows,columns=['start','from_k','to_k','bins','overlap'])
f.to_csv(D/'feasibility.tsv',sep='\t',index=False)
print(f.groupby(['from_k','to_k','bins']).overlap.agg(['min','max']))
