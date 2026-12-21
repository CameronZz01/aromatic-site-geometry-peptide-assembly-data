"""P0d-1. Read-only archive, no other project code imported. Local single process."""
import os
for var in "OMP_NUM_THREADS VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS BLIS_NUM_THREADS".split():
    os.environ[var] = "1"

import csv
import hashlib
import json
import struct
import sys
from pathlib import Path
from collections import Counter
import numpy as np
import scipy
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csgraph
import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
P0 = ROOT / 'paper2_P0_connection_mechanism_20261218'
P1 = ROOT / 'paper2_P1_science_readout_20261218'
M = ROOT / 'paper2_P1a_continuation_and_P1b_strength_20261217'
N = 600
KS = {75: 'A', 25: 'k25', 5: 'k5', 0: 'H'}
TIMES = np.arange(50500, 350000, 1000)
FLAGS = 'ring_ring ring_any Asp_SC BB lost_no_Asp_SC lost_no_ring_SC lost_no_BB'.split()
inputs, receipts = {}, {}


def check(test, info):
    if not test:
        raise ValueError(info)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def signed(p):
    key = str(p.relative_to(ROOT))
    if key not in inputs:
        inputs[key] = sha(p)
    return p


def rows(p):
    with signed(p).open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def save(name, values):
    with (D / name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(values[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(values)


def cuts(e):
    # For each DFS subtree, sum +1 toward earlier vertices and -1 toward
    # later ones. Internal edges cancel. No DFS cross-edges in undirected
    # graphs; a single crossing means the parent edge is a bridge.
    check(np.all((e >= 0) & (e < N*N) & (e//N < e%N)) and np.all(e[1:] > e[:-1]), 'edge IDs')
    adj = [[] for _ in range(N)]
    for key in e.tolist():
        i, j = divmod(key, N)
        adj[i].append(j)
        adj[j].append(i)
    seen = [0]*N
    tick = 0
    found = {}
    nb = 0

    def visit(i):
        nonlocal tick
        tick += 1
        seen[i] = tick
        balance = 0
        for j in adj[i]:
            if not seen[j]:
                crossed = visit(j)
                check(crossed >= 1, 'empty boundary')
                if crossed == 1:
                    sub.append((i, j, tick-seen[j]+1))
                balance += crossed
            balance += 1 if seen[j] < seen[i] else -1
        return balance

    for root in range(N):
        if seen[root]:
            continue
        sub = []
        check(visit(root) == 0, 'DFS component')
        nc = tick-seen[root]+1
        nb += len(sub)
        for parent, child, part in sub:
            i, j = sorted([parent, child])
            sizes = (part, nc-part) if i == child else (nc-part, part)
            if min(sizes) >= 8:
                found[i*N+j] = sizes
    # Independent rescan for both sides of every large bridge.
    def label(keys):
        g = csr_matrix((np.ones(len(keys)), (keys//N, keys%N)), shape=(N, N))
        return csgraph.connected_components(g, directed=False)
    if found:
        count, old = label(e)
        for key, sizes in found.items():
            a, b = divmod(key, N)
            num, now = label(e[e != key])
            sides = tuple(int(np.sum(now == now[x])) for x in [a, b])
            check(num == count+1 and now[a] != now[b] and sides == sizes
                  and sum(sides) == np.sum(old == old[a]), (key, sizes))
    return nb, found


def select(run, ref):
    path = (P0/'early' if ref else P1/'cache') / (run+'.npz')
    with np.load(signed(path), allow_pickle=False) as z:
        ptr = z['ptr']
        if ref:
            time, e, mask, u, v = z['t']*1000, z['code'], (z['g']&2)>0, z['u'], z['v']
            check(len(e) == len(mask) == len(u) == len(v) and np.array_equal(u>0, v>0), run)
        else:
            time, e, U, I = z['time_ps'], z['e'], z['arom_U'], z['arom_I']
            check(U.shape == I.shape == (350, N), run)
    check(np.array_equal(time, np.arange(500, 350000, 1000)) and len(ptr)==351
          and ptr[0]==0 and ptr[-1]==len(e) and np.all(np.diff(ptr)>0), run)
    old = ([r for r in rows(P0/'P0a/trace.tsv') if r['run']==run and r['lo']=='50' and float(r['nm'])==.6]
           if ref else [r for r in rows(P1/'cache'/(run+'.f.tsv')) if int(r['i'])>=50])
    check(len(old)==300 and all(r['run']==run for r in old), run)
    selected = {}
    total = aromatic = 0
    for h, r in enumerate(old, 50):
        sl = slice(ptr[h], ptr[h+1])
        keys = e[sl][mask[sl]] if ref else e[sl]
        nb, big = cuts(keys)
        ps = int(time[h])
        fields = ('t', 'n', 'bridges', 'big') if ref else ('t_ns', 'edges', 'bridges', 'bulk_bridges')
        check([float(r[x]) for x in fields] == [ps/1000, len(keys), nb, len(big)], (run, ps))
        total += len(keys)
        if ref:
            flags = (u[sl][mask[sl]] > 0).astype(int)
            aromatic += int(flags.sum())
        if big:
            extra = (flags, np.maximum(u[sl][mask[sl]], v[sl][mask[sl]])==3) if ref else (U[h], I[h])
            selected[ps] = (keys, big, *extra)
    return total, aromatic if ref else 'NA', selected


def section(p, name):
    group = ''
    for ln in signed(p).read_text().splitlines():
        ln = ln.split(';')[0].strip()
        if ln.startswith('['):
            group = ln.strip('[] ')
        elif ln and not ln.startswith('#') and group == name:
            yield ln.split()


def topology(run, k):
    root = M/'inputs'/run
    top = list(section(root/'topol.top', 'molecules'))
    check(top[0]==['PEP_0', '600'] and [r[0] for r in top[1:]]==['W','NA','CL'], run)
    n_atoms = N*12+sum(int(r[1]) for r in top[1:])
    itp = root/'PEP_0.itp'
    labels = []
    for i, _, loc, res, bead, *_ in section(itp, 'atoms'):
        check(int(i)==len(labels)+1, run)
        labels.append(res+loc+'.'+bead)
    want = [res+'.'+b for res, n in [('TRP1',5), ('PHE2',3), ('ASP3',1)]
            for b in ['BB']+['SC'+str(m) for m in range(1, n+1)]]
    check(labels==want, run)
    dihed, = [r for r in section(itp, 'dihedrals') if r[:4]==['2','1','7','8']]
    check(list(map(float, dihed[4:]))==[1,12.3,k,1], (run,dihed))
    return n_atoms, labels


def coords(run, targets, n_atoms):
    name = 'mid_'+run
    path, = (M/'archive').glob('*/'+name+'/md.xtc')
    node = path.parent.parent.name
    meta = json.loads(signed(M/'receipts'/node/'checked_v2'/(name+'.json')).read_text())['xtc']
    archived = json.loads(signed(path.parent.parent/'archive.json').read_text())['files'][name]
    check(meta['sha256']==archived['sha256']['md.xtc'] and meta['bytes']==path.stat().st_size
          and meta['gmx_check']=='PASS' and meta['natoms']==n_atoms and meta['frames']==17501, run)
    receipts[run] = dict(archive=str(path.relative_to(ROOT)), receipt_sha256=meta['sha256'],
                         size=meta['bytes'], natoms=n_atoms, decoded=len(targets))
    # Index via fixed-size XTC headers only; decode only targeted frames.
    selected = {}
    with path.open('rb') as f:
        for h in range(meta['frames']):
            pos = f.tell()
            raw = f.read(92)
            magic, na, step, ps = struct.unpack_from('>iiif', raw)
            size, = struct.unpack_from('>i', raw, 88)
            check((magic,na,step,ps)==(1995,n_atoms,h*1000,h*20) and size>0, (run,h))
            if ps in targets:
                selected[int(ps)] = pos
            f.seek((size+3)//4*4, 1)
        check(f.tell()==meta['bytes'] and pos==meta['last_offset'] and selected.keys()==targets.keys(), run)
    with XTCFile(str(path), 'r') as tr:
        for ps, pos in selected.items():
            tr._bytes_seek(pos)
            u = tr.read()
            box = u.box.astype(float)
            check(u.step==ps*50 and u.time==ps and len(u.x)==n_atoms and np.isfinite(u.x).all()
                  and np.all(box==np.diag(np.diag(box))) and np.diag(box).min()>10, (run,ps))
            yield ps, u.x[:N*12].astype(float), np.diag(box)


def qualifies(m):
    # Ordered disjoint bead pairs per molecule pair, by inclusion-exclusion.
    def perm(n):
        return n*(n-1)
    disjoint = perm(m.sum((1,2)))-perm(m.sum(1)).sum(1)-perm(m.sum(2)).sum(1)
    check(np.all(disjoint>=0), 'matching counts')
    return disjoint > 0


def rebuild(x, box, labels, keys, big, U, I):
    sites = np.array([s[:3] if '.SC' in s else 'BB' for s in labels])
    rings = (sites=='TRP') | (sites=='PHE')
    wrapped = x % box
    p, q = cKDTree(wrapped, boxsize=box).query_pairs(.6000001, output_type='ndarray').T//12
    check(np.all(p<=q), 'pair order')
    codes = np.unique(p[p<q]*N+q[p<q])
    a,b = divmod(codes,N)
    chains = x.reshape(N,12,3)
    d = chains[a,:,None,:]-chains[b,None,:,:]
    d -= box*np.floor(d/box+.5)
    m = np.einsum('ijkl,ijkl->ijk', d,d) <= .36
    ok = qualifies(m)
    check(np.array_equal(codes[ok], keys), 'full edge set')
    # Test aromatic partners before graph admission, in both directions.
    masks = []
    for side in ['TRP','PHE']:
        test = (sites==side)[:,None] & rings[None,:]
        masks.append(np.r_[m[:,test].any(1), m[:,test.T].any(1)])
    for good, target in [(masks[0] | masks[1], U), (masks[0] & masks[1], I)]:
        check(np.array_equal(np.bincount(np.r_[a,b][good], minlength=N), target), 'site count')
    shared = (masks[0] & masks[1]).reshape(2,-1).any(0)[ok]
    m = m[ok]
    def either(test):
        return test[:,None] | test[None,:]
    both = rings[:,None] & rings[None,:]
    ring, asp, bb = [either(test) for test in (rings, sites=='ASP', sites=='BB')]
    tests = [m[:,cat].any(1) for cat in [both,ring,asp,bb]]
    tests += [~qualifies(m & ~cat) for cat in [asp,ring,bb]]
    flags = dict(zip(FLAGS, tests))
    evidence = {}
    for key in big:
        h = np.searchsorted(keys, key)
        hits = np.argwhere(m[h])
        for cat, name in zip((np.zeros_like(bb), asp, ring, bb), [None]+FLAGS[4:]):
            chosen = [(i,j) for i,j in hits if not cat[i,j]]
            exists = any(i!=p and j!=q for i,j in chosen for p,q in chosen)
            check(exists==(not name or not flags[name][h]), 'exhaustive pair check')
        evidence[key] = ';'.join(labels[i]+'-'+labels[j] for i,j in hits)
    return flags, shared, evidence


def percent(num, den):
    return 100*num/den if den and num!='NA' else 'NA'


def analyse(run, start, k, selected, whole, whole_arom):
    ref = k in (75, 0)
    if ref:
        stream = ((ps, None, None) for ps in selected)
    else:
        n_atoms, labels = topology(run,k)
        stream = coords(run, selected, n_atoms)
    per_frame, detail, profiles = {}, [], []
    for ps, x, box in stream:
        keys, big, X, Y = selected[ps]
        if ref:
            flags, shared, contacts = {'ring_ring':X}, Y, {}
        else:
            flags, shared, contacts = rebuild(x, box, labels, keys, big, X, Y)
        per_frame[ps] = Counter(edges=len(keys), **{name:int(val.sum()) for name,val in flags.items()})
        for key, (side_i,side_j) in sorted(big.items()):
            h = np.searchsorted(keys,key)
            detail.append(dict(run=run, start=start, k=k, ps=ps, i=key//N+1, j=key%N+1,
                               side_i=side_i, side_j=side_j, small=min(side_i,side_j),
                               **{name:int(flags[name][h]) if name in flags else 'NA' for name in FLAGS},
                               shared=int(shared[h]), contacts=contacts.get(key,'NA')))
    check(per_frame.keys()==selected.keys(), run)
    for minimum in (8,60):
        items = [r for r in detail if r['small']>=minimum]
        times = set(r['ps'] for r in items)
        pairs = set((r['i'],r['j']) for r in items)
        bg = sum((per_frame[t] for t in times), Counter())
        counts = {name:sum(r[name] for r in items) if not ref or name=='ring_ring' else 'NA' for name in FLAGS}
        same = {name:bg[name] if not ref or name=='ring_ring' else 'NA' for name in FLAGS}
        profiles.append(dict(run=run,start=start,k=k,minimum=minimum,edges=len(items),pairs=len(pairs),
                             frames=len(times),**counts,shared=sum(r['shared'] for r in items),
                             **{name+'_pct':percent(val,len(items)) for name,val in counts.items()},
                             same_edges=bg['edges'],**{'same_'+name:val for name,val in same.items()},
                             whole_edges=whole,whole_ring_ring=whole_arom))
    return profiles, detail


def verify_ref(profiles, detail):
    def source(file):
        return [r for r in rows(P0/'P0a'/file) if r['seq']=='WFD' and r['lo']=='50']
    def signature(r):
        return (r['run'], *(int(r[name]) for name in ['ps','i','j','small','ring_ring','shared']))
    check(Counter(map(signature, source('cut_sizes.tsv')))==
          Counter(signature(r) for r in detail if r['k'] in (75,0)), 'A/H identities')
    expected = {(r['run'],int(r['minimum'])):r for r in source('cut_totals.tsv') if r['minimum'] in ('8','60')}
    windows = {r['run']:r for r in source('bridge_windows.tsv')}
    for r in profiles:
        if r['k'] in (75,0):
            old = expected.pop((r['run'],r['minimum']))
            check(all(r[x]==int(old[x]) for x in ['edges','ring_ring','shared','pairs','frames']), old)
            if r['minimum']==8:
                win = windows.pop(r['run'])
                check([r[x] for x in ['edges','ring_ring','whole_edges','whole_ring_ring']]==
                      [int(win[x]) for x in ['cuts','arom_cuts','E','arom_E']],win)
    check(not expected and not windows,'A/H coverage')


def differences(profiles):
    out = []
    for start in [1,2,3]:
        for minimum in (8,60):
            records = {r['k']:r for r in profiles if r['start']==start and r['minimum']==minimum}
            for a,b in [(75,25),(25,5),(5,0)]:
                left,right = records[a],records[b]
                row = dict(start=start, minimum=minimum, k_from=a, k_to=b,
                           edges_from=left['edges'], edges_to=right['edges'],
                           edges_diff=right['edges']-left['edges'])
                for flag in FLAGS:
                    x,y = left[flag+'_pct'], right[flag+'_pct']
                    row[flag+'_pp'] = y-x if 'NA' not in (x,y) else 'NA'
                out.append(row)
    return out


def main():
    signed(D/'SCOPE.md')
    signed(Path(__file__).resolve())
    runs = [(f'WFD_r{start}_{arm}',start,k) for start in [1,2,3] for k,arm in KS.items()]
    selected = {}
    for run,start,k in runs:
        total, aromatic, hit = select(run, k in [75,0])
        selected[run] = total, aromatic, hit
        print(run, 'graphs verified',len(hit),'selected frames',flush=True)
    mids = [selected[run][2] for run,start,k in runs if k in [25,5]]
    check(sum(map(len,mids))==115 and sum(len(v[1]) for h in mids for v in h.values())==127,'targets')
    profiles, detail = [], []
    for run,start,k in runs:
        total, aromatic, hit = selected[run]
        p,d = analyse(run,start,k,hit,total,aromatic)
        profiles.extend(p)
        detail.extend(d)
        print(run, 'bridge count', len(d), flush=True)
    verify_ref(profiles,detail)
    check(len(profiles)==24 and len(receipts)==6 and sum(r['decoded'] for r in receipts.values())==115,'coverage')
    check(all(sha(ROOT/p)==h for p,h in inputs.items()),'input changed')
    save('profiles.tsv',profiles)
    save('bridges.tsv',detail)
    save('adjacent.tsv',differences(profiles))
    mid = [r for r in profiles if r['minimum']==8 and r['k'] in [25,5]]
    report = dict(status='PASS', window_ps=[int(TIMES[0]),int(TIMES[-1])],stride_ps=1000, nm=.60,
                  cached_graphs=300*len(runs),delete_checks=len(detail),
                  xtc_frames=sum(r['frames'] for r in mid), rebuilt_edges=sum(r['same_edges'] for r in mid),
                  exhaustive_bridges=sum(r['edges'] for r in mid), per_peptide_checks=2*N*115,
                  method='DFS crossing balance and per-bridge deletion; periodic full contact matrices, '
                         'disjoint pair counts, partner and shared counts, exhaustive bridge check',
                  scope='Only 25 and 5 selected frames decoded. XTC header grid, receipt hashes and bytes '
                        'checked against archive; XTC not freshly hashed. A/H early masks and graph only.',
                  versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                                MDAnalysis=MDAnalysis.__version__), inputs=inputs, xtc=receipts,
                  results={name:sha(D/name) for name in ['profiles.tsv','bridges.tsv','adjacent.tsv']})
    (D/'audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    print(report['status'], report['rebuilt_edges'], 'reconstructed edge records')


if __name__=='__main__':
    main()
