"""Check the water contacts and the size-matched contrasts from the saved bead counts and component labels."""
import numpy as np, csv, hashlib, json
from pathlib import Path
d=Path(__file__).resolve().parent
def rows(f):
    with (d/(f+'.tsv')).open() as fp:
        return list(csv.DictReader(fp,delimiter='\t'))
def same(a,b):
    if not b:return a=='NA'
    return abs(float(a)-sum(b)/len(b))<1.e-10
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
arms=rows('arm')
assert len(arms)==len(set(row['arm'] for row in arms))==24
strata=json.loads((d/'strata_inputs.json').read_text())
data={}
for row in arms:
    a=row['arm']
    raw=d/(a+'.npz')
    core=d.parent/'core'/(a+'.npz')
    assert sha(core)==strata['core'][a] and sha(raw)==json.loads((d/(a+'.json')).read_text())['sha256']
    with np.load(raw) as arr, np.load(core) as graph:
        x=arr['water_count']
        assert np.array_equal(arr["i"][::2],np.arange(0,300,10))
        y=np.concatenate([x[:,1,:,1:6],x[:,1,:,7:10]],axis=2)
        assert np.array_equal((y>0).sum(2)/8.,arr['w']) and np.array_equal(y.sum(2)/8.,arr['n'])
        assert same(row['W'],[np.count_nonzero(y[::2])/(30*4800)])
        store={}
        for j,(beads,cc) in enumerate(zip(y[::2],graph['comp'][::10])):
            ids,count=np.unique(cc,return_counts=True)
            for c,n in zip(ids,count):
                band='1' if n==1 else '2-5' if n<=5 else '6-20' if n<=20 else '21-100' if n<=100 else '101-600'
                store.setdefault((band,j),[]).append([n,np.count_nonzero(beads[cc==c])])
        for (band,j),vals in store.items():
            n,h=np.asarray(vals).T
            data[a,band,j]=(h.sum()/n.sum()/8.,np.mean(h/n)/8.)
def pair(q):
    val,left_right=q['contrast'].split(':')
    return ['s'+q['start']+'_'+(val+'_'+i if val.startswith('k') else i+'_'+val) for i in left_right.split('-')]
pairs=rows('size_pairs')
assert len(pairs)==840
for q in pairs:
    left,right=pair(q)
    sets=[]
    for j in range(30):
        if int(q['block']) not in (0,1+j//5):continue
        l,r=[data.get((a,q['band'],j)) for a in (left,right)]
        if l is not None and r is not None: sets.append((j,l,r))
    assert len(sets)==int(q['common_frames'])
    assert (';'.join(str(50500+10000*j) for j,_,_ in sets) or 'NA')==q['t_ps']
    for k,key in enumerate(['chain_W','group_W']):
        assert same(q['left_'+key],[L[k] for _,L,R in sets]) and same(q['right_'+key],[R[k] for _,L,R in sets])
        assert same(q[key+'_pp'],[100*(L[k]-R[k]) for _,L,R in sets])
means=rows('size_means')
assert len(means)==140
for q in means:
    sets=[p for p in pairs if all(p[k]==q[k] for k in ('contrast','band','block')) and p['chain_W_pp']!='NA']
    assert len(sets)==int(q['paired_starts'])
    for key in ('chain_W_pp','group_W_pp'):
        assert same(q[key],[float(p[key]) for p in sets] if len(sets)==6 else [])
with (d/'audit.json').open('x') as f:
    json.dump(dict(status='PASS',arms=24,water_frames=24*30,lookback_frames=24*29,
                   size_contrasts=840,size_means=140,sha256={p.name:sha(p) for p in sorted(d.glob('*')) if p.is_file() and p.name!='audit.json'}),f,indent=2)
print('PASS W and per-chain n, 840 paired size/time cells and 140 six-start summaries')
