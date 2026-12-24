"""Overlap of the per-frame measures of the two bead assignments, used to choose a later design."""
from pathlib import Path
import pandas as pd
root = Path(__file__).resolve().parent
x = pd.read_csv(root.parent / "paper2_manuscript_v0.25.1/revision/wfd25/readout/frames.tsv", sep="\t")
z=x[(x.r_nm==0.60)&(x.t_ps.between(50500,349500))].copy()
assert len(z)==3600 and not z.duplicated(['model','arm','start','t_ps']).any()
assert ((z.nW+z.nF-z.I)==z.U).all()
z["U_per"]=z.U/600
z["G_pct"]=z.L_all/6
z["degree"]=z.E_all/300
z["zero_pct"]=z.n_zero/6
summary=[]
for arm in ('A','H'):
    for v in ('U_per','G_pct','degree','zero_pct'):
        a,b=(z[(z.arm==arm)&(z.model==m)][v] for m in ('native','adapted'))
        assert len(a)==len(b)==900
        lo,hi=max(a.min(),b.min()),min(a.max(),b.max())
        summary.append([arm,v,a.min(),a.max(),b.min(),b.max(),int(a.between(lo,hi).sum()),int(b.between(lo,hi).sum())])
res=pd.DataFrame(summary,columns=['arm','metric','native_min','native_max','adapted_min','adapted_max','native_inside','adapted_inside'])
print(res.to_string(index=False))
res.to_csv(root/'support.tsv',sep='\t',float_format='%.9f',index=False,mode='x')
