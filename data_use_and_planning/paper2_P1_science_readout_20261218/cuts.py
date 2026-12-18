"""Post hoc diagnostic, conditional on a connected graph of 600.
Use an independent implementation of bridges and explicitly remove each in a copy.
"""
from pathlib import Path
import networkx as nx
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent; R=D/'results'
f=pd.read_csv(R/'frames.tsv',sep='\t').query('i>=500 and i<700')
assert len(f)==2400
out=[];events=[]
for run,w in f.groupby('run'):
    assert len(w)==200
    m=w[w.largest==600]
    sizes=[]
    with np.load(D/'cache'/(run+'.npz')) as z:
        e,ptr=z['e'],z['ptr']
        for row in m.itertuples():
            j=row.i-350
            assert z['time_ps'][j]==row.t_ns*1000
            g=nx.Graph()
            g.add_edges_from(divmod(int(a),600) for a in e[ptr[j]:ptr[j+1]])
            assert len(g)==600 and nx.is_connected(g)
            small=[]
            for u,v in list(nx.bridges(g)):
                g.remove_edge(u,v)
                x=len(nx.node_connected_component(g,u))
                small.append(min(x,600-x))
                g.add_edge(u,v)
            assert len(small)==row.bridges and sum(x>=8 for x in small)==row.bulk_bridges
            sizes.append(max(small,default=0))
            events.append((run,row.t_ns,len(small),row.bulk_bridges,sizes[-1]))
    out.append([run,200,len(m),len([x for x in sizes if x>=8]),max(sizes,default=None),w.second.mean(),w.isolates.mean()])
pd.DataFrame(events,columns=['run','t_ns','bridges','bulk','max_smaller_side']).to_csv(R/'connected_frames.tsv',index=False,sep='\t')
a=pd.DataFrame(out,columns=['run','n','connected','with_bulk','max_smaller_side','mean_second','mean_isolated'])
print(a.to_string(index=False));a.to_csv(R/'cuts.tsv',index=False,sep='\t',na_rep='NA')
b=pd.DataFrame(events,columns=['run','t_ns','bridges','bulk','max_smaller_side'])
print(b[b.bulk>0].groupby('run').max_smaller_side.agg(['size','min','median','max']))

