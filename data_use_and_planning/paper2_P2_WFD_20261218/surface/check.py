"""Read back canonical frame counts and contrast tables without importing the reducer."""
from surface import D, np, T, R, json, sha
import csv

def rows(name):
    with (D/name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def key(x):
    return x['scope'],x['group'],float(x['nm'])

frame=rows('frames.tsv')
arms=rows('arms.tsv')
pairs=rows('paired_k5_minus_k25.tsv')
meta=json.loads((D/'audit.json').read_text())
fkeys={(x["run"],float(x["t_ns"]),key(x)):x for x in frame}
assert len(fkeys)==len(frame)==7560
m={}
for run,record in meta["runs"].items():
    with np.load(D/(run+'.npz')) as d:
        c=d['water_count']
        masks={'all':np.ones((30,600),dtype=bool),'isolated':d['isolated']}
    for cut,water in zip(R,c.transpose(1,0,2,3)):
        for scope,mask in masks.items():
            for group,ix in {'aromatic':[1,2,3,4,5,7,8,9],'Asp':[11],'BB':[0,6,10],'total':list(range(12))}.items():
                g=scope,group,cut
                values=[]
                for t,a,active in zip(T,water,mask):
                    u=a[active][:,ix].ravel()
                    x=fkeys[run,t/1000,g]
                    assert int(x['hit_beads'])==np.count_nonzero(u)
                    assert int(x['water_pairs'])==u.sum() and int(x['beads'])==len(u)
                    if u.size:
                        values.append((100*(u>0).mean(),u.mean()))
                    else:
                        assert x['pct_water']==x['per_bead']=='NA'
                m[run,g]=np.mean(values,axis=0)
for x in pairs:
    g=key(x)
    if g[1] not in ['aromatic','Asp','BB','total']:
        continue
    start='WFD_'+x['start']
    delta=m[start+'_k5',g]-m[start+'_k25',g]
    assert np.allclose(delta,[float(x['pct_water']),float(x['per_bead'])],atol=1e-7,rtol=0)
    if g[0]=='all':
        assert np.all(delta * (1 if g[1] in ['BB','Asp'] else -1)>0)
assert len(m)==144 and len(pairs)==126 and len(arms)==252
print('PASS: all primary bead counts, empty cells and paired deltas; all three cutoffs.')
