from pathlib import Path
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parent/'P0a'
def aggregate():
    f=pd.concat(pd.read_table(x) for x in sorted((p/'fine').glob('*_H.tsv')))
    e=pd.concat(pd.read_table(x) for x in sorted((p/'fine').glob('*.edges.tsv')))
    check=pd.read_table(p/'opportunities.tsv',dtype={'co_bits':str}).query('nm==0.60 and lo==500 and join1==1').set_index(['run','t'])
    out=[]
    for (run,t),items in f.groupby(['run','t']):
        y=items.sort_values('ps')
        cond=check.loc[(run,t)]
        assert list(y.dt_ps)==list(range(1000,5001,20))
        assert ((y.t*1000+y.dt_ps)==y.ps).all()
        b=y.co.values
        assert np.array_equal(b[::50],list(map(int,cond.co_bits[:5])))
        links=e[(e.run==run)&(e.t==t)]
        assert len(links)==cond.direct1 and np.all(links.ps==1000*(t+1))
        loss=np.flatnonzero(b==0)
        out.append(dict(run=run,t=t,n1=cond.n1,n2=cond.n2,direct1=len(links),mult1=cond.multi1,
                        aromatic_direct=links.any_arom.sum(),one_ns_all=int(min(b[::50])),
                        native_all=int(min(b)),first_loss_after_1ns_ps=int(20*loss[0]) if len(loss) else None,
                        co_steps=sum(b),n=len(b),reentries=sum(np.diff(b)==1)))
    q=pd.DataFrame(out)
    assert len(q)==len(check)==28 and len(e)==q.direct1.sum()
    q.to_csv(p/'native_grid.tsv',sep='\t',index=False,na_rep='NA')
    print(q.groupby('run')[['direct1','mult1','aromatic_direct','one_ns_all','native_all']].sum())
    print(q.groupby('run').first_loss_after_1ns_ps.agg(['min','median','max']))
    print('distinct frames',len(f.drop_duplicates(['run','ps'])),'of',len(f))
    print('distinct direct pairs',len(e.drop_duplicates(['run','i','j'])))
if __name__=='__main__':aggregate()
