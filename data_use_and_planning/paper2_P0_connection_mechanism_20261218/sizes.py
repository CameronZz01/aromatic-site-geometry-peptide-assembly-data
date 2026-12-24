"""Dependence of the large-cut result on the minimum part size, with the same rules in all windows."""
from track import *
from P0b.roles import classify,BIG
tr=pd.read_table(OUT/'trace.tsv').query('nm==.6 and lo>0')
w=pd.read_table(OUT/'bridge_windows.tsv')
out=[]
for run in runs:
    for sub,offset in [('early',0),('cache',350)]:
        with np.load(D/sub/(run+'.npz')) as f:
            ptr,c,g,u,v=[f[k]for k in ['ptr','code','g','u','v']]
        for row in tr[(tr.run==run)&(tr.big>=1)&(tr.t>=offset)&(tr.t<offset+350)].itertuples():
            h=int(row.t)-offset;sl=slice(ptr[h],ptr[h+1])
            loc=np.flatnonzero((g[sl]&2)!=0)+ptr[h];e=c[loc]
            cuts=np.flatnonzero(np.array(classify(N,e))&BIG)
            check(len(cuts)==row.big,run)
            for k in cuts:
                i,j=divmod(int(e[k]),600);kept=np.delete(e,k)
                nc,lab=csgraph.connected_components(csr_matrix((np.ones(len(kept)),(kept//N,kept%N)),shape=(N,N)),directed=False)
                small=min(sum(lab==lab[i]),sum(lab==lab[j]))
                check(nc==row.nc+1 and lab[i]!=lab[j] and small>=8,'size')
                out.append(dict(run=run,seq=run[:3],arm=run[-1],lo=row.lo,ps=int(row.t*1000),i=i+1,j=j+1,
                                small=small,ring_ring=int(u[loc[k]]>0),shared=int(max(u[loc[k]],v[loc[k]])==3)))
a=pd.DataFrame(out)
bv=pd.read_table(D/'verify_a/bridge_sides.tsv')
j=a[a.lo==500].merge(bv,on=['run','ps','i','j','ring_ring'],validate='one_to_one')
check(len(j)==len(bv)==66 and np.array_equal(j.small,j[['side_i','side_j']].min(axis=1)),'verify')
results=[]
for row in w.itertuples():
    f=a[(a.run==row.run)&(a.lo==row.lo)]
    check(len(f)==row.cuts and f.ring_ring.sum()==row.arom_cuts,'crosscheck')
    for m in [8,60,120]:
        z=f[f.small>=m]
        results.append(dict(run=row.run,seq=row.seq,arm=row.arm,lo=row.lo,minimum=m,
                       edges=len(z),ring_ring=z.ring_ring.sum(),shared=z.shared.sum(),
                       pairs=len(z.drop_duplicates(['i','j'])),frames=z.ps.nunique()))
a.to_csv(OUT/'cut_sizes.tsv',sep='\t',index=False)
d=pd.DataFrame(results);d.to_csv(OUT/'cut_totals.tsv',sep='\t',index=False)
print(d.groupby(['lo','minimum','seq','arm'])[['edges','ring_ring','shared','pairs']].sum().to_string())
