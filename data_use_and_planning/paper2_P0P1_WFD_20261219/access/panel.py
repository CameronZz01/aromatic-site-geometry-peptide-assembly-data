"""Post-read robustness check: different conformers, directions and poses."""
import probe as p
from probe import *
from check import check
from setup_io import read
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        p.data=dict(zip(arms_order,pool.map(readarm,arms_order)))
        x,L=p.data['s1_k5_N'][0]
        u,r=patterns(p.data)[0]
        # Explicitly cover successful peptide sweeps at the most restrictive threshold.
        y=probe(x,L,T,u,r)
        z=np.argwhere(y[...,3]==3)
        need(len(z)>=24,'positive tests')
        cases=[]
        for i,j in z[:24]:
            check(x,L,T[i:i+1],u[j:j+1],r[j:j+1])
            cases.append((int(T[i]),int(j)))
        record(Q/'positive.json',dict(cases=cases,sample='s1_k5_N, first 24 successful WFD placements at 0.45 in j=0, zero-based target & trial',agreement='exact',kernel=sha(Q/'sweep.dylib'),source=sha(Q/'panel.py')))
        # Swap in peptide 3 & 4 from 340.5 ns; rotate the direction
        # panel, and independently rotate each complete probe pose.
        other={a:[(rows[-1][0][24:48],rows[-1][1])] for a,rows in p.data.items()}
        rng=np.random.default_rng(261220)
        p.pat=[(Rotation.random(random_state=rng).apply(u),r@Rotation.random(48,random_state=rng).as_matrix()) for u,r in patterns(other)]
        rows=sum(pool.map(measure,arms_order),[])
    write(Q/'panel_frames.tsv',rows)
    out=[]
    for h in [.35,.40,.45]:
        for kind in ['bead','WFD']:
            for band in 'NF':
                def level(i,k):
                    v=[[z['self_open'],z['all_open'],z['extra_blocked']] for z in rows if z['arm']==f's{i}_k{k}_{band}' and z['cut_nm']==h and z['probe']==kind]
                    need(len(v)==30,'panel count')
                    return np.mean(v,axis=0)/2304
                diff=np.array([level(i,5)-level(i,25) for i in range(1,7)])
                for m,a in zip('SAE',diff.T):
                    out.append(dict(probe=kind,cut_nm=h,band=band,metric=m,mean=a.mean(),neg=int((a<0).sum()),**{f's{i+1}':v for i,v in enumerate(a)}))
    write(Q/'panel.tsv',out)
