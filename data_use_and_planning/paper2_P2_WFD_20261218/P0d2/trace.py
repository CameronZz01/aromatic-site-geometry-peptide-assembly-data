"""P0d-2: local replay only, no import side effects or writes outside this folder."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
from collections import Counter, defaultdict
import csv
import itertools
import json

D = Path(__file__).resolve().parent
D1 = D.parent/'P0d1'
sys.path.insert(0,str(D1))
import replay as io
from replay import np, csgraph, csr_matrix, signed, check, sha, N, P1, ROOT

MINIMA = (8,60)
RUNS = [(f'WFD_r{s}_k{k}', s, k) for s in [1,2,3] for k in [25,5]]


def save(file, data):
    with (D/file).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def graph(e, r, t):
    i,j = divmod(e,N)
    check(np.all(i<j) and np.all(i>=0) and np.all(e[1:]>e[:-1]),'edge format')
    g = csr_matrix((np.ones(len(e)),(i,j)),shape=(N,N))
    n,lab = csgraph.connected_components(g, directed=False)
    sizes = np.bincount(lab)
    a,b = sorted(sizes,reverse=True)[:2] if n>1 else [N,0]
    metrics = ['edges','components','largest','second','isolates']
    check([int(r[x]) for x in metrics]==[len(e),n,a,b,(sizes==1).sum()] and float(r['t_ns'])==t, r)
    # All edge endpoints reside in one assigned component; component
    # count independently checks against the archived graph traversal.
    check(np.all(lab[i]==lab[j]),'component')
    return (e,i,j,lab,sizes)


def select(run):
    with np.load(signed(P1/'cache'/(run+'.npz')), allow_pickle=False) as z:
        ptr,keys,t,U,I = (z[x] for x in ['ptr','e','time_ps','arom_U','arom_I'])
    check(np.array_equal(t[50:],io.TIMES) and len(ptr)==351 and ptr[0]==0
          and ptr[-1]==len(keys) and np.all(np.diff(ptr)>0), run)
    old = list(io.rows(P1/'cache'/(run+'.f.tsv')))
    frames = [graph(keys[ptr[h]:ptr[h+1]],old[h],t[h]/1000) for h in range(50,350)]
    support, hits = Counter(), defaultdict(list)
    for h in range(1,len(frames)):
        *_,lab,sizes = frames[h-1]
        e,i,j,_,_ = frames[h]
        for m in MINIMA:
            q = int((sizes>=m).sum())
            support[m,'opportunities'] += q*(q-1)//2
            support[m,'eligible_frames'] += int(q>=2)
        a,b = lab[i],lab[j]
        mask = (a!=b)&(sizes[a]>=8)&(sizes[b]>=8)
        if not np.any(mask):
            continue
        pairs = np.unique(np.column_stack([np.minimum(a,b)[mask],np.maximum(a,b)[mask]]),axis=0)
        nkeys = 0
        for p,q in pairs:
            A = frozenset(np.flatnonzero(lab==p).tolist())
            B = frozenset(np.flatnonzero(lab==q).tolist())
            new = set(e[((a==p)&(b==q))|((a==q)&(b==p))].tolist())
            check(new and new.isdisjoint(frames[h-1][0]),'not new')
            hits[int(t[h+50])].append((h,A,B,new))
            nkeys += len(new)
        check(nkeys==int(mask.sum()),'partition')
    return frames, U[50:], I[50:], support, dict(hits)


def cross(frame, A, B):
    e,i,j,_,_ = frame
    left,right = np.zeros((2,N),dtype=bool)
    left[list(A)] = True
    right[list(B)] = True
    hits = set(e[(left[i]&right[j])|(left[j]&right[i])].tolist())
    observed = set()
    for key in e.tolist():
        a,b = divmod(key,N)
        if a in A and b in B or b in A and a in B:
            observed.add(key)
    check(hits==observed,'future edge set')
    return hits


def disjoint(x,y):
    a,b = divmod(x,N)
    c,d = divmod(y,N)
    return a not in (c,d) and b not in (c,d)


def independent_edges(hits,A):
    result = any(disjoint(a,b) for a,b in itertools.combinations(hits,2))
    nodes = {x for key in hits for x in divmod(key,N)}
    check(result==(min(len(nodes&A),len(nodes-A))>=2),'matching')
    return int(result)


def stringify(hits):
    return ';'.join(f'{x//N+1}-{x%N+1}' for x in sorted(hits)) or '-'


def trace(run,start,k):
    frames,U,I,support,hits = select(run)
    n_atoms,labels = io.topology(run,k)
    seen = set()
    groups,edges = [],[]
    counts = Counter()
    for ps,x,box in io.coords(run,hits,n_atoms):
        h = ps//1000-50
        keys = frames[h][0]
        chosen = set().union(*(z[-1] for z in hits[ps]))
        flags,shared,evidence = io.rebuild(x,box,labels,keys,chosen,U[h],I[h])
        counts['reconstructed'] += len(keys)
        counts['decoded'] += 1
        seen.add(ps)
        for index,A,B,first in hits[ps]:
            check(index==h and not A&B and not cross(frames[h-1],A,B),'original sets')
            path = [cross(frame,A,B) for frame in frames[h:h+6]]
            check(path[0]==first,'onset')
            counts['future_checks'] += len(path)-1
            onset = dict(run=run,start=start,k=k,t_ps=ps-1000,s_ps=ps,
                         min_A=min(A)+1,min_B=min(B)+1,size_A=len(A),size_B=len(B))
            positions = {key:int(np.searchsorted(keys,key)) for key in first}
            arom = sum(int(flags['ring_ring'][idx]) for idx in positions.values())
            group = 'mixed' if 0<arom<len(first) else 'all_RR' if arom else 'no_RR'
            double = [independent_edges(z,A) for z in path]
            groups.append(dict(**onset,n0=len(first),rr0=arom,composition=group,
                               **{'cross_'+str(i):stringify(path[i]) if i<len(path) else 'NA' for i in range(6)},
                               **{'double_'+str(i):double[i] if i<len(path) else 'NA' for i in range(6)}))
            for key in sorted(first):
                idx = positions[key]
                row = dict(**onset,i=key//N+1,j=key%N+1,composition=group,n0=len(first),
                           **{name:int(flags[name][idx]) for name in ['ring_ring','ring_any','Asp_SC','BB']},
                           contacts=evidence[key])
                for i in range(6):
                    col = 'state_'+str(i), 'with_second_'+str(i), 'any_double_'+str(i), 'other_ends_'+str(i)
                    if i>=len(path):
                        values = ['NA']*4
                    else:
                        now = path[i]
                        state = 'K' if key in now else 'R' if now else 'D'
                        other = any(disjoint(key,otherkey) for otherkey in now)
                        second = key in now and other
                        check(not second or double[i],'focal mismatch')
                        values = [state,int(second),double[i],int(other)]
                    row.update(dict(zip(col,values)))
                edges.append(row)
    check(seen==set(hits),'decoded target coverage')
    opportunities = [dict(run=run,start=start,k=k,minimum=m,transitions=299,
                          eligible_frames=support[m,'eligible_frames'], pairs=support[m,'opportunities'])
                     for m in MINIMA]
    return groups,edges,opportunities,counts


def main():
    for name in [D/'SCOPE.md', D/'trace.py', D1/'replay.py']:
        signed(name)
    allgroups,alledges,allopp = [],[],[]
    audit = Counter()
    for run,start,k in RUNS:
        groups,edges,opp,count = trace(run,start,k)
        allgroups.extend(groups)
        alledges.extend(edges)
        allopp.extend(opp)
        audit.update(count)
        print(run, count,len(groups),len(edges),flush=True)
    check(sum(r['n0'] for r in allgroups)==len(alledges) and
          sum(r['rr0'] for r in allgroups)==sum(r['ring_ring'] for r in alledges),'conservation')
    check(all(sha(ROOT/p)==v for p,v in io.inputs.items()),'input changed')
    tables = {'groups.tsv':allgroups,'edges.tsv':alledges,'opportunities.tsv':allopp}
    for file,table in tables.items():
        save(file,table)
    report = dict(status='PASS', cached_frames=6*300, transitions=6*299,
                  groups=len(allgroups), onset_edges=len(alledges), **audit, xtc=io.receipts,
                  inputs=io.inputs, tables={f:sha(D/f) for f in tables},
                  limits='Only onset frames decoded; existing archive receipts, length and grid checked, '
                         'no fresh XTC digest. No interpolation or physical-time survival.')
    (D/'trace_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(report['status'],audit,flush=True)


if __name__=='__main__':
    main()
