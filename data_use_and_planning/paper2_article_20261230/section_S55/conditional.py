"""Obstruction compared over shared strata of partner count, cluster size and time (Section S55)."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
D=Path(__file__).resolve().parent
modes={'time':['block'],'U':['block','U'],'size':['block','band'],
       'primary':['block','U','band'],'degree':['block','U','band','degree'],
       'frame':['j','U','band'],'exact':['block','U','size']}
def cells(data,group):
    a=pd.DataFrame(data.reshape(-1,5).astype('int64'),columns=['U','size','degree','s','a'])
    a['j']=np.repeat(np.arange(30),600)
    a['block']=a.j//5
    a['band']=np.searchsorted([1,5,20,100,200,400,600],a['size'])
    a['by_size']=a['size']*a.s
    a['by_deg']=a.degree*a.s
    a['by_u']=a.U*a.s
    a['n']=1
    b=a.groupby(group)[['s','a','n','by_size','by_deg','by_u']].sum()
    return b
def B(s,a): return 100*(1-a/s)
def balance(d0,d1,group):
    arms=[cells(d,group) for d in [d0,d1]]
    total=[d.s.sum() for d in arms]
    raw=[B(d.s.sum(),d.a.sum()) for d in arms]
    df=arms[0].join(arms[1],lsuffix='0',rsuffix='1',how='inner')
    df=df[(df.n0>=5)&(df.n1>=5)&(df.s0>0)&(df.s1>0)]
    w=np.minimum(df.s0,df.s1)
    record=dict(cells=len(df),raw=raw[1]-raw[0],raw0=raw[0],raw1=raw[1])
    for i in '01':
        s=df['s'+i]
        a=df['a'+i]
        den=total[int(i)]
        record['retained'+i]=s.sum()/den
        record['mass'+i]=w.sum()/den
        record['eligible'+i]=den
        record['kept'+i]=s.sum()
        record['peptide_frames'+i]=df['n'+i].sum()
        if len(df):
            record['selected'+i]=B(s.sum(),a.sum())
            record['std'+i]=np.average(B(s,a),weights=w)
            for x in ['size','deg','u']:
                record[x+i]=np.average(df['by_'+x+i]/s,weights=w)
    for m in ['std','selected','size','deg','u']:
        record[m]=record[m+'1']-record[m+'0'] if len(df) else np.nan
    record['mass_count']=w.sum()
    if 'U' in group and len(df):assert abs(record['u'])<1e-10
    for col,field in [('size','size'),('degree','deg')]:
        if col in group and len(df): assert abs(record[field])<1e-10
    return record

def compute():
    paired=[]
    z=np.load(D/'peptide_frames.npz',allow_pickle=False)
    ref=pd.read_csv(D.parents[1]/'paper2_manuscript_v0.29.1'/'numerical_supplement/source/rev291/crossed.tsv',sep='\t')
    for row in ref.itertuples():
        def matrix(c): return z[f's{row.packing}_k{c[1:]}_{c[0]}']
        a,b=matrix(row.first),matrix(row.second)
        for label,grp in modes.items():
            rec=balance(a,b,grp)
            assert abs(rec['raw']-row.blocked_given_clear_pp)<1e-9
            paired.append(dict(contrast=row.contrast,packing=row.packing,mode=label,**rec))
    out=pd.DataFrame(paired)
    assert len(out)==168 and not out.duplicated(['mode','contrast','packing']).any()
    out.to_csv(D/'packings.tsv',sep='\t',index=False,na_rep='NA')
    summary=[]
    for (c,m),q in out.groupby(['contrast','mode'],sort=False):
        assert sorted(q.packing)==[1,2,3,4,5,6]
        r={'contrast':c,'mode':m,'n':q['std'].count(),'raw':q.raw.mean()}
        for k in ('retained','mass'):
            fr=q[[k+'0',k+'1']].to_numpy()
            r[k+'_min']=fr.min()
            r[k+'_avg']=fr.mean()
        r['support']='low' if r['mass_min']<.50 else 'ok'
        if r['n']==6:
            v=q['std']
            mid=v.mean()
            d=t.ppf(.975,5)*v.std(ddof=1)/np.sqrt(6)
            loo=(v.sum()-v)/5
            r.update(estimate=mid,lo=mid-d,hi=mid+d,positive=int((v>0).sum()),loo_min=loo.min(),loo_max=loo.max(),
                     selected=q.selected.mean(),size_diff=q['size'].mean(),degree_diff=q.deg.mean(),u_diff=q.u.mean(),
                     min_size_diff=q['size'].min(),max_size_diff=q['size'].max())
        summary.append(r)
    d=pd.DataFrame(summary)
    d.to_csv(D/'summary.tsv',sep='\t',index=False,na_rep='NA')
    print(d[['contrast','mode','mass_min','mass_avg','raw','estimate','lo','hi','positive','size_diff','degree_diff']].round(3).to_string(index=False))

if __name__=='__main__': compute()
