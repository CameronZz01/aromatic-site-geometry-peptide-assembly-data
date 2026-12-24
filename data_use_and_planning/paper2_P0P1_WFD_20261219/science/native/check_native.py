"""Tests of the native-bead readout on constructed inputs."""
from measure_native import *
import networkx as nx
from itertools import combinations
from collections import defaultdict

def test():
    funcs=legacy()
    rng=np.random.default_rng(61219)
    b=np.array([15.,16.,17.])
    centers=rng.random((300,1,3))*b
    c=(np.repeat(centers,2,axis=0)+rng.uniform(-.26,.26,(600,12,3)))%b
    water=rng.random((10000,3))*b
    ions=rng.random((2046,3))*b
    x=np.vstack((c.reshape(-1,3),water,ions))
    result=measure_frame(x,b,50,funcs)
    d=c-c[:,:1]
    whole=d-b*np.rint(d/b)
    dist=np.linalg.norm(whole[:,1:6].mean(1)-whole[:,7:10].mean(1),axis=1)
    need(np.allclose(result['d_nm'],dist,rtol=0,atol=1.e-7),'equal-weight MIC')
    # Query all cross-molecule bead pairs directly, then enumerate disjoint hits.
    z=cKDTree(x[:7200],boxsize=b).query_pairs(.65,output_type='ndarray')
    delta=x[z[:,0]]-x[z[:,1]]
    length=np.linalg.norm(delta-b*np.rint(delta/b),axis=1)
    for h,(edges,I,U,row) in enumerate(contacts(x[:7200],b)):
        pairs=defaultdict(list)
        sets=[[set(),set()] for i in range(N)]
        for a,q in z[length<=R[h]]:
            i,j=divmod(a,12)
            k,l=divmod(q,12)
            if i==k:
                continue
            pairs[i,k].append((j,l))
            if j in AR and l in AR:
                sets[i][int(j>5)].add(k)
                sets[k][int(l>5)].add(i)
        need(all(len(a|q)==U[i] and len(a&q)==I[i] for i,(a,q) in enumerate(sets)),'sets')
        g=nx.Graph()
        g.add_nodes_from(range(N))
        for key,p in pairs.items():
            if any(i!=k and j!=l for (i,j),(k,l) in combinations(p,2)):
                g.add_edge(*key)
        need(set(edges)=={i*600+j for i,j in g.edges},'edges')
        sizes=sorted(map(len,nx.connected_components(g)),reverse=True)
        need(row[1]==sizes[0]/N and row[2]==sizes[1]/N and row[4]==nx.transitivity(g),'graph')
        wc=result['water_count'][h].reshape(-1)
        for idx in [2,31,1001,5155,6733]:
            d=water-x[idx]
            need(wc[idx]==(np.linalg.norm(d-b*np.rint(d/b),axis=1)<=R[h]).sum(),'water')
    print('Synthetic periodic sets, edges, G, second, closure, d and water: pass at three cutoffs; legacy replay pass.')

if __name__=='__main__':
    test()
