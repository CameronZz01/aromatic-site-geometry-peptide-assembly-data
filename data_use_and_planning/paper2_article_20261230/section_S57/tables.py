"""Levels, paired changes and summaries of Section S57 from counts_by_peptide.npz."""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import t as student

D=Path(__file__).resolve().parent
def require(cond,why):
    if not cond:raise ValueError(why)
def dump(dest,rows):
    with dest.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def levels(h):
    a,p,r,b,z=map(int,h)
    n=a+p+r+b+z
    s=n-z
    require(s>0 and a<=s,'counts')
    return dict(S=100*s/n,A_P=100*(a+r)/n,A_R=100*(a+p)/n,A=100*a/n,
                P_only=100*p/s,R_only=100*r/s,both=100*b/s,B=100*(s-a)/s)


def emit(data,out):
    rows=[]; arms=[]; changes=[]; summary=[]
    for arm,h in sorted(data.items()):
        for j,z in enumerate(h.sum(1)):
            rows.append(dict(arm=arm,ps=50500+j*10000,open=z[0],P=z[1],R=z[2],both=z[3],self_block=z[4]))
        arms.append(dict(arm=arm,**levels(h.sum((0,1)))))
    M={x['arm']:x for x in arms}
    metrics=list(arms[0])[1:]
    for c,left,right in [('weak95','k5_F','k25_F'),('weak80','k5_N','k25_N'),
                         ('short25','k25_N','k25_F'),('short5','k5_N','k5_F')]:
        dif=[]
        for i in range(1,7):
            a=M[f's{i}_{left}'];b=M[f's{i}_{right}']
            dx={m:a[m]-b[m] for m in metrics}
            flips=dx['S']>0>dx['A']
            changes.append(dict(contrast=c,packing=i,**dx,flip_P=int(flips and dx['A_P']<0),
                                flip_R=int(flips and dx['A_R']<0)))
            dif.append(dx)
        for m in metrics:
            v=np.array([d[m] for d in dif])
            err=student.ppf(.975,5)*v.std(ddof=1)/np.sqrt(6)
            summary.append(dict(contrast=c,metric=m,mean_pp=v.mean(),lo=v.mean()-err,hi=v.mean()+err,
                                minimum=v.min(),maximum=v.max(),nplus=(v>0).sum(),nminus=(v<0).sum()))
    out.mkdir(exist_ok=True)
    for name,value in [('frames',rows),('arms',arms),('changes',changes),('summary',summary)]:
        dump(out/(name+'.tsv'),value)


if __name__=='__main__':
    with np.load(D/'results/counts_by_peptide.npz',allow_pickle=False) as z:
        emit({a:z[a] for a in z.files},D/'results')
