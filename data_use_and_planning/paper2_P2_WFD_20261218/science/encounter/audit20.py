"""Independent all-system cell-list recomputation at every requested instantaneous test."""
from trace import *
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(D.parent/'audit'))
import recount as auditlib
def one(a):
    root=R/a['node']/'trr'/a['arm']/'md.xtc'
    obs=[r for r in readtsv(D/'fine.tsv') if r['arm']==a['arm']]
    check(len(obs)==sum(int(r['n_edges'])==1 for r in readtsv(D/(a['arm']+'.tsv'))),'coverage')
    if not obs:return 0
    check(sha(root)==a['traj_sha'],'source')
    with np.load(D.parent/'audit'/(a['arm']+'.npz')) as z:
        comp=z['rows'][:,0,:]
    with XTCFile(str(root),'r') as tr:
        for r in obs:
            t=int(r['frame']);ca,cb=int(r['ca']),int(r['cb'])
            i,j=sorted([int(r['i']),int(r['j'])])
            lab=comp[t]
            check(ca<cb and set([lab[i],lab[j]])=={ca,cb},'group convention')
            ps=int(r['s_ps'])
            check(ps==51500+t*1000,'origin')
            tr.seek(ps//20)
            for h in range(251):
                f=tr.read()
                check(f.time==ps+h*20,'time')
                _,e=auditlib.graph(f.x,np.diag(f.box))
                u,v=divmod(e//2,600)
                first=((lab[u]==ca)&(lab[v]==cb))|((lab[u]==cb)&(lab[v]==ca))
                specific=(u==i)&(v==j)
                check(int(first.any())==int(r['any_bits'][h]) and int(specific.any())==int(r['original_bits'][h]),(a['arm'],ps,h))
    return len(obs)*251
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:total=sum(pool.map(one,audit()))
    check(total==json.loads((D/'fine.json').read_text())['sample_points'],'total')
    with (D/'audit20.json').open('x') as f:
        json.dump(dict(as_of=stamp(),tests=total,disagreements=0,sha256={str(p.relative_to(P)):sha(p)
             for p in [Path(__file__),D/'fine.tsv',D.parent/'audit/cell.cpp',D.parent/'audit/cell.dylib',D.parent/'audit/recount.py']}),f,indent=2)
    print(total,'20 ps time-point pairs agree')
