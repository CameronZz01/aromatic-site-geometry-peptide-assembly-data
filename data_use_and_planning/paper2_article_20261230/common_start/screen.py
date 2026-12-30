"""Count strongly repulsive pairs after an exchange of the ring bead types, at fixed coordinates.

Usage: python3 -B screen.py
"""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import csv
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
assert sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest() == '11f470c9a23f73fb12853a58c3bbd7f9af6a930cc4b89bc78b4c23cbcc3d506e'
RUNS = ROOT / 'configurations'
FORCE_FIELD = ROOT / 'force_field'
RT = 0.00831446261815324 * 303.
SITES = [7, 8, 9, 13, 14, 15]
CATS = ('all','same_peptide','other_peptide','water','ion')
def path(t, r, a):
    return RUNS / (f'KWW_Q4_TC5_r{r}_{a}' if t == 'TC5' else f'KWW_slo{r}_{a}')

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def records(p):
    section = ''
    for line in p.read_text().splitlines():
        s = line.split(';')[0].strip()
        if s.startswith('['):
            section = s.strip('[] ')
        elif s and not s.startswith('#'):
            yield section, s.split()

def out(f, rows):
    with (ROOT/f).open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

base = FORCE_FIELD
ff = 'martini_v3.0.0.itp'
refhash = {ff: '0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894',
           'martini_v3.0.0_ions_v1.itp': '699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f',
           'martini_v3.0.0_solvents_v1.itp': 'e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e'}
assert all(digest(base/f) == h for f, h in refhash.items())
nb, mass = {}, {}
for sec,row in records(base/ff):
    if sec=='nonbond_params' and set(row[:2]).intersection({'SC4','TC5'}):
        assert row[2]=='1'
        nb[tuple(sorted(row[:2]))] = (float(row[3]),float(row[4]))
    if sec=='atomtypes':
        mass[row[0]]=float(row[1])
assert nb['SC4','SC4']==(.41,2.35) and nb['TC5','TC5']==(.34,1.51)
assert {r[1] for s,r in records(base/'martini_v3.0.0_ions_v1.itp') if s=='atoms' and r[3] in ('NA','CL')}=={'TQ5'}
assert {r[1] for s,r in records(base/'martini_v3.0.0_solvents_v1.itp') if s=='atoms' and r[3]=='W'}=={'W'}
def topology(folder,t,arm):
    cols=list(records(folder/'PEP_0.itp'))
    beads=[v for s,v in cols if s=='atoms']
    assert [int(v[0]) for v in beads]==list(range(1,16))
    assert [i+1 for i,v in enumerate(beads) if v[1]==t]==SITES
    assert [v[1] for v in beads]==['Q4','SC3','SQ4p','P2','TC4','TN6d',t,t,t,'Q4','TC4','TN6d',t,t,t]
    m=[float(v[7]) if len(v)>7 else mass[v[1]] for v in beads]
    assert sum(m)==612 and [m[i-1] for i in SITES]==[0,36,36,0,36,36]
    assert [int(v[0]) for s,v in cols if s=='virtual_sitesn']==[7,13]
    assert [float(v[6]) for s,v in cols if s=='dihedrals' and v[4]=='1']==[75,75 if arm=='A' else 0]
    assert ('moleculetype',['PEP_0','1']) in cols
    ex=np.eye(15,dtype=bool)
    for s,v in cols:
        if s in ('bonds','constraints','exclusions'):
            i=int(v[0])-1
            for z in (v[1:] if s=='exclusions' else v[1:2]):
                j=int(z)-1
                ex[i,j]=ex[j,i]=True
    assert ex[3:9,3:9].all() and ex[9:,9:].all()
    mol=[(v[0],int(v[1])) for s,v in records(folder/'topol.top') if s=='molecules']
    assert [x[0] for x in mol]==['PEP_0','W','NA','CL']
    assert [n for _,n in mol][::2]==[600,723] and mol[-1][1]==1323
    return beads,ex,mol[1][1]

def check(t,r,a):
    folder=path(t,r,a)
    other='TC5' if t=='SC4' else 'SC4'
    beads,ex,nw=topology(folder,t,a)
    ls=(folder/'md.gro').read_text().splitlines()
    n=int(ls[1]); assert n==9000+nw+2046==len(ls)-3
    names=[v[4] for v in beads]*600 + ['W']*nw+['NA']*723+['CL']*1323
    assert names==[l[10:15].strip() for l in ls[2:-1]]
    xyz=np.array([[float(l[k:k+8]) for k in (20,28,36)] for l in ls[2:-1]])
    box=np.array(ls[-1].split(),float)
    assert box.shape==(3,) and min(box)>10 and np.isfinite(xyz).all()
    xyz=xyz%box
    # Ring beads queried against all particles. Count each unordered pair once.
    change=np.zeros(n,bool)
    change[:9000]=np.isin(np.arange(9000)%15+1,SITES)
    focus=np.flatnonzero(change)
    assert focus.size==3600
    pairs=cKDTree(xyz[focus],boxsize=box).sparse_distance_matrix(
        cKDTree(xyz,boxsize=box),1.10,output_type='ndarray')
    i=focus[pairs['i']]; j=pairs['j']
    ok=(~change[j] | (i<j)) & ~((i//15==j//15)&ex[i%15,j%15])
    i,j,dist=i[ok],j[ok],pairs['v'][ok]
    assert np.all(dist>0) and len(np.unique(i*n+j))==len(i)
    cat=np.select([i//15==j//15,j<9000,j<9000+nw],[1,2,3],default=4)
    def lj(kind):
        types=[kind if k+1 in SITES else v[1] for k,v in enumerate(beads)]+['W','TQ5']
        ix=np.select([j<9000,j<9000+nw],[j%15,15],default=16)
        sigma,epsilon=np.array([nb[tuple(sorted([kind,z]))] for z in types])[ix].T
        assert np.all(sigma<1.10) and np.all(epsilon>0)
        z=(sigma/dist)**6
        return 4*epsilon*z*(z-1)/RT
    before,after=lj(t),lj(other)
    def affected(mask):
        return np.unique(np.r_[i[mask]//15,j[mask & (j<9000)]//15]).size
    details=[]
    for level in (10,20,40):
        for k,label in enumerate(CATS):
            scope=cat==k if k else cat>0
            pre=scope&(before>level);post=scope&(after>level); new=post&~pre
            details.append(dict(r=r,source_ring=t,source_arm=a,to_ring=other,threshold_RT=level,
                pair_class=label,pairs_in_cut=int(scope.sum()),native_n=int(pre.sum()),switched_n=int(post.sum()),
                new_n=int(new.sum()),new_peptides=affected(new),native_peptides=affected(pre),
                switched_peptides=affected(post),max_native_RT=round(float(before[scope].max(initial=0)),5),
                max_switched_RT=round(float(after[scope].max(initial=0)),5),gro_sha=digest(folder/'md.gro')))
    return details

def coverage():
    d=defaultdict(list); keys=set()
    with (ROOT.parent/'kww_beads/frames.tsv').open() as f:
        for v in csv.DictReader(f,delimiter='\t'):
            if float(v['cut_nm'])!=.6: continue
            key=(v['cell'],v['arm'],v['packing'],int(v['ps']))
            assert key not in keys and key[3] in range(50500,350500,1000)
            keys.add(key)
            d[key[:2]].append((int(v['G_count']),int(v['edges'])/300))
    assert len(d)==8 and len(keys)==7200
    rows=[]
    for (cell,arm),items in sorted(d.items()):
        g,k=zip(*items)
        assert len(items)==900
        rows.append(dict(cell=cell,arm=arm,n=len(items),min_members=min(g),max_members=max(g),
                         min_degree=min(k),max_degree=max(k)))
    out('coverage.tsv',rows)

if __name__=='__main__':
    coverage()
    result=[]
    for t in ('TC5','SC4'):
        for a in 'AH':
            for r in (1,2,3):
                result.extend(check(t,r,a))
    out('pairs.tsv',result)
    gate=[x for x in result if x['threshold_RT']==20 and x['pair_class']=='all']
    assert len(gate)==12
    out('gate.tsv',gate)
    print('direct switch vetoes',sum(x['new_peptides']>=6 for x in gate),'of 12')

