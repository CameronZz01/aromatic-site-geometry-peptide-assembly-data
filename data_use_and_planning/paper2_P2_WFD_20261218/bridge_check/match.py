"""Run: /opt/anaconda3/bin/python3 -B match.py. See SCOPE.md."""
from pathlib import Path
import sys, json, csv
from statistics import mean
D=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(D.parent/'P0d1'))
import replay as R
np, check, N = R.np, R.check, R.N


def all_bridges(keys):
    adj=[[] for _ in range(N)]
    for e in keys.tolist():
        i,j=divmod(e,N)
        adj[i].append(j)
        adj[j].append(i)
    stamp={}
    low={}
    bridges=set()
    def dfs(i,prev):
        stamp[i]=low[i]=len(stamp)
        for j in adj[i]:
            if j==prev:
                continue
            if j not in stamp:
                dfs(j,i)
                low[i]=min(low[i],low[j])
                if low[j]>stamp[i]:
                    bridges.add(min(i,j)*N+max(i,j))
            else:
                low[i]=min(low[i],stamp[j])
    for i in range(N):
        if i not in stamp:
            dfs(i,-1)
    return bridges


def tab(name,data):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def main():
    R.signed(D/'SCOPE.md')
    R.signed(D/'match.py')
    R.signed(Path(R.__file__))
    expected={(r['run'],int(r['ps']),int(r['i']),int(r['j'])):
              (int(r['ring_ring']),len(r['contacts'].split(';'))) for r in R.rows(R.D/'bridges.tsv')
              if r['k'] in ('25','5')}
    check(len(expected)==127,'P0d1 identities')
    detail=[]
    summary=[]
    total=0
    frames=0
    rings=np.array([False]+[True]*5+[False]+[True]*3+[False]*2)
    for k in (25,5):
        for s in (1,2,3):
            run=f'WFD_r{s}_k{k}'
            _,_,sel=R.select(run,False)
            nat,labels=R.topology(run,k)
            print(run,len(sel),'frames',flush=True)
            for ps,x,box in R.coords(run,sel,nat):
                keys,big,U,I=sel[ps]
                flags,_,_=R.rebuild(x,box,labels,keys,big,U,I)
                bridges=all_bridges(keys)
                nb,verify=R.cuts(keys)
                check(len(bridges)==nb and big==verify and set(big)<=bridges,'all bridges')
                frames+=1
                total+=len(keys)
                a,b=divmod(keys,N)
                y=x.reshape(N,12,3)
                d=y[a,:,None]-y[b,None,:]
                d-=box*np.floor(d/box+.5)
                m=np.einsum('ijkl,ijkl->ijk',d,d)<=.36
                hits=m.sum((1,2))
                aa=m[:,rings[:,None]&rings[None,:]].any(1)
                check(np.array_equal(aa,flags['ring_ring']) and R.qualifies(m).all(),'aromatic')
                free=~np.isin(keys,list(bridges))
                for e in sorted(big):
                    h=np.searchsorted(keys,e)
                    i,j=divmod(e,N)
                    check(expected.pop((run,ps,i+1,j+1))==(int(aa[h]),hits[h]),'bridge identity')
                    matched=free & (hits==hits[h])
                    near=matched & ((a==i)|(b==i)|(a==j)|(b==j))
                    for what,obj in [('exact',matched),('endpoint',near)]:
                        n=int(obj.sum())
                        good=int(aa[obj].sum())
                        detail.append(dict(run=run,k=k,start=s,ps=ps,i=i+1,j=j+1,contacts=int(hits[h]),
                                           method=what,aa=int(aa[h]),controls=n,controls_aa=good,
                                           diff_pp=100*(int(aa[h])-good/n) if n else 'NA'))
            for what in ['exact','endpoint']:
                data=[r for r in detail if r['run']==run and r['method']==what]
                ok=[r for r in data if r['controls']]
                summary.append(dict(run=run,k=k,start=s,method=what,frames=len(sel),bridges=len(data),
                    matched=len(ok),unsupported=len(data)-len(ok),bridge_aa=sum(r['aa'] for r in ok),
                    bridge_pct=100*mean(r['aa'] for r in ok) if ok else 'NA',
                    control_pct=100*mean(r['controls_aa']/r['controls'] for r in ok) if ok else 'NA',
                    diff_pp=mean(r['diff_pp'] for r in ok) if ok else 'NA'))
    check(not expected and (frames,total,len(detail))==(115,231098,254),'coverage')
    check(all(R.sha(R.ROOT/p)==h for p,h in R.inputs.items()),'input changed')
    tab('matched.tsv',detail)
    tab('starts.tsv',summary)
    means={}
    for k in (25,5):
        for what in ('exact','endpoint'):
            t=[r for r in summary if r['k']==k and r['method']==what]
            means[f'{k}_{what}']=dict(bridges=sum(r['bridges'] for r in t),
                unsupported=sum(r['unsupported'] for r in t),
                **{key:mean(r[key] for r in t) if all(r['matched'] for r in t) else 'NA'
                   for key in ['bridge_pct','control_pct','diff_pp']})
    out=dict(frames=frames,edges=total,means=means,inputs=R.inputs,trajectories=R.receipts,
             check='XTC grid and archive receipts; no fresh full XTC hash',
             results={p:R.sha(D/p) for p in ('matched.tsv','starts.tsv')})
    (D/'audit.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print(means)


if __name__=='__main__':
    main()
