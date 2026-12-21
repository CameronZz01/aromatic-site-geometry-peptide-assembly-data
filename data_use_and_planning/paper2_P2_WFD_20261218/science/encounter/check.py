"""Boundary tests and independent edge-history checks, no additional trajectory reads."""
from trace import *
def brute(x,b,a,c):
    # direct enumeration with independent combinatorial ordering
    pairs=[]
    for u in a:
        for v in c:
            dv=x[12*u:12*u+12,None,:]-x[12*v:12*v+12][None,:,:]
            dv-=b*np.rint(dv/b)
            d=np.sum(dv**2,axis=2)
            for i,j in zip(*np.where(d==np.min(d))):
                pairs.append((d[i,j],u,v,i,j))
    y,p,q,i,j=min(pairs)
    return y,p*12+i,q*12+j
def tests():
    rng=np.random.default_rng(203)
    b=np.array([12,15,18]).astype(float)
    lab=np.arange(600)
    for f in range(4):
        chains=np.arange(4)*8+f*8
        # interleave labels and peptide IDs, leave an ineligible group of 7.
        groups=[np.arange(0,32,4)+i for i in range(4)]
        for A in groups:lab[A]=A.min()
        lab[32:39]=32
        x=np.round(rng.random((7200,3))*b*4,3)
        for extent in [1.,.25]:
            x*=extent
            actual=candidate_minima(x,b,lab)
            for A,B in itertools.combinations(groups,2):
                exp=brute(x,b,A,B)
                obs=nearest(x,b,A,B)
                check(exp[1:]==obs[1:] and np.isclose(exp[0],obs[0],atol=1e-12,rtol=0),'brute nearest')
                check(actual.get((A.min(),B.min()))==(obs if obs[0]<=1 else None),'component set')
            check(all(a<4 and b<4 for a,b in actual),'size gate')
    lab=np.arange(600);lab[:8]=0;lab[8:16]=8
    x=np.zeros((7200,3));x[8*12:,0]=.8
    coords={0:(np.ones(600),np.ones(600))}
    a,c=np.arange(8),np.arange(8,16)
    for d,label in [(.8,'already'),(1.,'entry08'),(1.01,'entry1')]:
        x[8*12:,0]=d
        check(uinfo(1,(x,b),[lab],a,c,0,8,coords)['early']==label,'earlier')
    lab[0:7]=0;lab[7]=7
    check(uinfo(1,(x,b),[lab],a,c,0,8,coords)['early']=='members_changed','identity')
    check(cross(np.array([[3,9,1],[2,8,0],[0,7,0]]),lab,8,0)=={(9,3):1,(8,2):0},'direction')
    print('brute force, eligibility, identity, threshold and orientation tests passed')
def verify():
    # Recount all reported contacts directly from stored graph edges, using
    # the sets of IDs in comp[t] rather than the trace routine's labels.
    total=count=0
    inputs={}
    for z in audit():
        arm=z['arm']
        with np.load(D.parent/'core'/(arm+'.npz')) as npz:
            comp=npz['comp']
            e=npz['edge'].astype(int)
        with np.load(D.parent/'water'/(arm+'.npz')) as d:
            wt={idx:np.mean(d['water_count'][p,1][:,[1,2,3,4,5,7,8,9]]>0,axis=1)
                for p,idx in enumerate(d['i'])}
        table=D/(arm+'.tsv')
        inputs[table.name]=sha(table)
        by_frame={k:arr for k,arr in enumerate(np.split(e[:,1:],np.bincount(e[:,0],minlength=300).cumsum()[:-1]))}
        for r in readtsv(table):
            t,a,c=[int(r[k]) for k in ['frame','ca','cb']]
            A=set(np.where(comp[t]==a)[0].tolist());B=set(np.where(comp[t]==c)[0].tolist())
            check(len(A)==int(r['na']) and len(B)==int(r['nb']),'sizes')
            ia,ib=int(r['chain_a']),int(r['chain_b'])
            check((wt[t][ia]+wt[t][ib])/2==float(r['local_W']),'local water from raw counts')
            bg=(np.mean(wt[t][list(A)])+np.mean(wt[t][list(B)]))/2
            check(abs(bg-float(r['background_W']))<1e-12,'background water')
            for h in range(6):
                edges={}
                for i,j,flag in by_frame[t+1+h].tolist():
                    if i in A and j in B:edges[(i,j)]=flag
                    if i in B and j in A:edges[(j,i)]=flag
                listed=r['cross_'+str(h)]
                expected={tuple(map(int,s.split(':'))) for s in listed.split(';')} if listed!='-' else set()
                check(set(edges)==expected,'resampled edges')
                if h==0:check(len(edges)==int(r['n_edges']) and sum(edges.values())==int(r['n_RR']),'aromatic')
                count+=1
            total+=1
    with (D/'recount.json').open('x') as f:
        json.dump(dict(time=stamp(),input=inputs,script=sha(Path(__file__)),group_rows=total,edge_lists=count),f,indent=2)
    print(total,'opportunities recounted;',count,'histories')
if __name__=='__main__':
    if sys.argv[1]=='--test':tests()
    elif sys.argv[1]=='--verify':verify()
