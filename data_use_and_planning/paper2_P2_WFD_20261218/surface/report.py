from surface import D, sha, json, np, T, R
import pandas as pd

groups = dict(aromatic=[1,2,3,4,5,7,8,9],Asp=[11],BB=[0,6,10],Trp=[1,2,3,4,5],Phe=[7,8,9],
              aromatic_no_virtual=[1,2,4,5,7,8,9],total=list(range(12)))
audit=json.loads((D/'audit.json').read_text())
assert sha(D/'PLAN.md')==audit['plan_sha256'] and sha(D/'surface.py')==audit['code_sha256']
rows=[]
for run,meta in audit["runs"].items():
    path=D/(run+'.npz')
    assert meta["npz_sha256"]==sha(path)
    with np.load(path) as f:
        c,alone,phi=[f[z] for z in ('water_count','isolated','phi_deg')]
        assert c.shape==(30,3,600,12) and np.array_equal(f['t_ps'],T) and np.array_equal(f['nm'],R)
    near=np.abs((phi+167.7+180)%360-180)<=30
    for scope,mask in [('all',np.ones_like(alone)),('isolated',alone)]:
        n=mask.sum(1)
        for name,ix in groups.items():
            counts=c[:,:,:,ix]
            eligible=mask[:,None,:,None]
            hits=((counts>0)&eligible).sum((2,3))
            neighbors=(counts*eligible).sum((2,3))
            for i,t in enumerate(T):
                for j,cut in enumerate(R):
                    denom=n[i]*len(ix)
                    rows.append(dict(run=run,start=run[4:6],k=int(run.split('_k')[1]),t_ns=t/1000,
                        scope=scope,group=name,nm=cut,chains=n[i],beads=denom,hit_beads=hits[i,j],
                        water_pairs=neighbors[i,j],pct_water=100*hits[i,j]/denom if denom else np.nan,
                        per_bead=neighbors[i,j]/denom if denom else np.nan,
                        pct_angle=100*near[i,mask[i]].mean() if denom else np.nan))
frames=pd.DataFrame(rows)
assert len(frames)==6*30*2*7*3
def save(frame,name):
    frame.to_csv(D/(name+'.tsv'),index=False,sep='\t',float_format='%.10g',na_rep='NA')
save(frames,'frames')
metrics=['pct_water','per_bead','pct_angle']
keys=['scope','group','nm']
g=frames.groupby(['start','k']+keys)
arms=g[metrics].mean().join(g.agg(frames=('pct_water','count'),chain_frames=('chains','sum'),
                                  min_chains=('chains','min'),max_chains=('chains','max')))
save(arms.reset_index(),'arms')
pairs=arms.xs(5,level='k')[metrics]-arms.xs(25,level='k')[metrics]
save(pairs.reset_index(),'paired_k5_minus_k25')
summary=pd.concat([arms.xs(k,level='k')[metrics].groupby(keys).mean().add_prefix(f'k{k}_') for k in (25,5)]
                  +[pairs.groupby(keys).mean().add_prefix('delta_')],axis=1)
assert len(summary)==42 and len(pairs)==126
save(summary.reset_index(),'summary')
print(summary.xs(.6,level='nm').round(5).to_string())
print(pairs.xs(.6,level='nm').round(5).to_string())
print(arms.xs((.60,'aromatic'),level=('nm','group')).round(5).to_string())
