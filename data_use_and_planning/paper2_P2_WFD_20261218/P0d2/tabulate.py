"""Tabulate the contacts followed by trace.py, with components from a disjoint-set forest."""
import os
for v in 'OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS'.split():
    os.environ[v] = '1'
import csv, json, hashlib, itertools
from pathlib import Path
from collections import Counter
import numpy as np

D = Path(__file__).resolve().parent
P1 = D.parents[1]/'paper2_P1_science_readout_20261218/cache'
N = 600


def check(ok, name):
    if not ok:
        raise RuntimeError(name)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(filename):
    with (D/filename).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(filename,data):
    with (D/filename).open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def forest(e):
    parent = list(range(N))
    def root(x):
        while x!=parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for key in e:
        x,y = divmod(key,N)
        p,q = root(x),root(y)
        if p!=q:
            parent[max(p,q)] = min(p,q)
    ids = [root(x) for x in range(N)]
    return ids, Counter(ids)


def dscheck(run, g, opp):
    with np.load(P1/(run+'.npz'),allow_pickle=False) as z:
        ptr, e, ps = z['ptr'],z['e'],z['time_ps']
    totals = Counter()
    expected = {(int(r['s_ps']),int(r['min_A'])-1,int(r['min_B'])-1):r for r in g}
    check(len(expected)==len(g),'duplicate group')
    for h in range(50,349):
        old, sizes = forest(e[ptr[h]:ptr[h+1]].tolist())
        for m in (8,60):
            n = sum(x>=m for x in sizes.values())
            totals[m,'pairs'] += n*(n-1)//2
            totals[m,'eligible_frames'] += int(n>=2)
        actual = {}
        for key in e[ptr[h+1]:ptr[h+2]].tolist():
            a,b = divmod(key,N)
            u,v = old[a],old[b]
            if u==v or min(sizes[u],sizes[v])<8:
                continue
            actual.setdefault((min(u,v),max(u,v)),set()).add((a+1,b+1))
        for (u,v),hits in actual.items():
            row = expected.pop((int(ps[h+1]),u,v))
            check((sizes[u],sizes[v])==(int(row['size_A']),int(row['size_B'])),'member sizes')
            check(hits==decode(row['cross_0']),'onset IDs')
    check(not expected,'missing onset')
    for r in opp:
        for field in ('pairs','eligible_frames'):
            check(int(r[field])==totals[int(r['minimum']),field],r)


def decode(value):
    return set() if value=='-' else {tuple(map(int,s.split('-'))) for s in value.split(';')}


def check_path(groups,edges):
    def index(r):
        return tuple(r[k] for k in ['run','s_ps','min_A','min_B'])
    lookup = {(index(r),(int(r['i']),int(r['j']))):r for r in edges}
    check(len(edges)==len(lookup),'duplicate edge')
    for g in groups:
        initial = decode(g['cross_0'])
        check(len(initial)==int(g['n0']),'n0')
        arom = 0
        for key in initial:
            item = lookup.pop((index(g),key))
            direct = int(any(all('.SC' in x and x[:3] in ('TRP','PHE') for x in s.split('-'))
                             for s in item['contacts'].split(';')))
            check(direct==int(item['ring_ring']),'contact identity')
            arom += direct
            for h in range(6):
                suffix = '_'+str(h)
                if g['cross'+suffix]=='NA':
                    check(item['state'+suffix]=='NA','missing window')
                    continue
                cur = decode(g['cross'+suffix])
                other = any(set(pair).isdisjoint(key) for pair in cur)
                double = any(len(set(a+b))==4 for a,b in itertools.combinations(cur,2))
                state = 'K' if key in cur else ('D' if not cur else 'R')
                check(item['state'+suffix]==state and int(item['other_ends'+suffix])==other and
                      int(item['with_second'+suffix])==(state=='K' and other) and
                      int(item['any_double'+suffix])==int(g['double'+suffix])==double,'state')
        check(arom==int(g['rr0']),'aromatic count')
    check(not lookup,'unaccounted edge')


def summarise(pool):
    def count(key, data):
        return sum(int(r[key]) for r in data)
    out = dict(n=len(pool), distinct_pairs=len({(r['i'],r['j']) for r in pool}),
               with_second_0=count('with_second_0',pool),any_double_0=count('any_double_0',pool))
    for h in (1,4,5):
        col = str(h)
        good = [r for r in pool if r['state_'+col]!='NA']
        out['eligible_'+col] = len(good)
        for state in 'KRD':
            out[state+'_'+col] = sum(r['state_'+col]==state for r in good)
        check(sum(out[state+'_'+col] for state in 'KRD')==len(good),'partition')
        for label in ['with_second_', 'any_double_', 'other_ends_']:
            out[label+col] = count(label+col, good)
    first = [r for r in good if r['with_second_0']=='0']
    single = [r for r in good if r['any_double_0']=='0']
    out['all_K_1to5'] = sum(all(r['state_'+str(h)]=='K' for h in range(1,6)) for r in good)
    out['any_link_all_1to5'] = sum(all(r['state_'+str(h)]!='D' for h in range(1,6)) for r in good)
    for data,prefix in [(first,'with_second'),(single,'any_double')]:
        out['no_'+prefix+'_0'] = len(data)
        out['new_'+prefix+'_1'] = count(prefix+'_1',data)
        out['new_'+prefix+'_5'] = count(prefix+'_5',data)
        out['new_'+prefix+'_by5'] = sum(any(r[prefix+'_'+str(h)]=='1' for h in range(1,6)) for r in data)
    return out


def main():
    audit = json.loads((D/'trace_audit.json').read_text())
    check(audit['status']=='PASS' and all(sha(D/f)==v for f,v in audit['tables'].items()),'source integrity')
    groups, edges, opp = map(read,['groups.tsv','edges.tsv','opportunities.tsv'])
    check_path(groups,edges)
    for run in sorted({r['run'] for r in opp}):
        dscheck(run,[r for r in groups if r['run']==run],[r for r in opp if r['run']==run])
    support, response, grouped = [], [], []
    for item in opp:
        def wanted(r):
            return r['run']==item['run'] and min(int(r['size_A']),int(r['size_B']))>=int(item['minimum'])
        g = list(filter(wanted,groups))
        e = list(filter(wanted,edges))
        meta = {x:item[x] for x in ['run','start','k','minimum']}
        support.append(dict(**item, onset_frames=len({r['s_ps'] for r in g}),onset_groups=len(g),
                            all_RR=sum(r['composition']=='all_RR' for r in g),
                            mixed=sum(r['composition']=='mixed' for r in g),
                            no_RR=sum(r['composition']=='no_RR' for r in g),
                            onset_edges=len(e), distinct_pairs=len({(r['i'],r['j']) for r in e}),
                            RR=sum(int(r['ring_ring']) for r in e)))
        for value in ['1','0']:
            rows = [r for r in e if r['ring_ring']==value]
            response.append(dict(**meta,ring_ring=value,**summarise(rows)))
        for kind in ('all_RR','mixed','no_RR'):
            data = [r for r in g if r['composition']==kind]
            first = [r for r in data if r['double_0']=='0' and r['double_5']!='NA']
            grouped.append(dict(**meta,composition=kind,groups=len(data),without_double_0_complete=len(first),
                                new_double_by5=sum(any(r['double_'+str(h)]=='1' for h in range(1,6)) for r in first)))
    outputs = {'support.tsv':support,'responses.tsv':response,'group_counts.tsv':grouped}
    for file,table in outputs.items():
        write(file,table)
    checks = dict(status='PASS', transitions_checked=299*6,groups_checked=len(groups), edges_checked=len(edges),
                  trace_audit_sha256=sha(D/'trace_audit.json'),script_sha256=sha(D/'tabulate.py'),
                  tables={f:sha(D/f) for f in outputs},scope='DSU all original pairs and onset identities, '
                  'contact label readback, retained/replaced/no direct links and disjoint pairs from lists.')
    (D/'audit.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(checks['status'], len(support),len(response),len(grouped))


if __name__=='__main__':
    main()
