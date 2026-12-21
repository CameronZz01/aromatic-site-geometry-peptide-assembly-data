"""Independent 0.60 nm bridge check. Local coordinates only. Run python3 -B bridge_check.py."""
from verify import here,root,need,digest,frame,N,np,ctypes,subprocess,os,tempfile,sys,csv,json
import networkx as nx
from scipy.spatial import cKDTree
sys.path.insert(0,str(root))
from fine import subframes   # coordinate IO only; no bridge or classification routines imported
from pathlib import Path
A=root/'P0a'
keys='ring_ring ring_any DK_SC BB lost_no_DK_SC lost_no_ring_SC lost_no_BB'.split()
hashes={}
receipt={}
result=[]
sides=[]
def signed(p):
    hashes[str(p.relative_to(root.parent))]=digest(p)
    return p
def table(file,key):
    rows={}
    with signed(A/file).open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if float(row['nm'])!=.6:continue
            k=key(row)
            need(k not in rows,('duplicate',k))
            rows[k]=row
    return rows
def atom_classes(run):
    base=root.parent/'paper2_P1_continuation_and_packing_originals_20261217'
    path,=base.glob('*/*/runs/'+run+'/PEP_0.itp')
    names=[];classes=[]
    section=''
    for ln in signed(path).read_text().splitlines():
        ln=ln.partition(';')[0].strip()
        if ln.startswith('['):section=ln.strip('[] ')
        elif section=='atoms' and ln and not ln.startswith('#'):
            num,_,loc,res,bead,*_=ln.split()
            need(int(num)==len(names)+1,run)
            names.append(res+loc+'.'+bead)
            if bead=='BB':classes.append(0)
            elif bead.startswith('SC') and res in ('TRP','PHE'):classes.append(1)
            elif bead.startswith('SC') and res in ('LYS','ASP'):classes.append(2)
            else:raise ValueError((res,bead))
    need(len(names)==(12 if run[:3]=='WFD' else 15),run)
    return np.array(classes),names
def select(lib,run):
    picked={}; total=0
    with np.load(signed(root/'cache'/(run+'.npz')),allow_pickle=False) as z:
        t,ptr,code,g=(z[k] for k in ['t','ptr','code','g'])
        receipt[run]=json.loads(str(z['source']))['xtc_receipts']
    need(np.array_equal(t,np.arange(350,700)+.5),run)
    for h in range(150,350):
        sl=slice(ptr[h],ptr[h+1])
        metrics,lab,p,q,e,*_=frame(lib,code[sl],g[sl],None,.60)
        total+=len(e)
        if not metrics['big']:continue
        G=nx.Graph()
        G.add_nodes_from(range(N))
        G.add_edges_from(divmod(int(x),N) for x in e)
        bridges=list(nx.bridges(G))
        need(len(bridges)==metrics['bridges'],(run,t[h],'bridge count'))
        chosen={}
        for a,b in bridges:
            i,j=sorted((a,b))
            old=nx.node_connected_component(G,i)
            G.remove_edge(i,j)
            L=nx.node_connected_component(G,i);R=nx.node_connected_component(G,j)
            G.add_edge(i,j)
            need(L.isdisjoint(R) and L|R==old and len(old)==np.count_nonzero(lab==lab[i]),'invalid split')
            if min(len(L),len(R))>=8:chosen[i*N+j]=(len(L),len(R))
        need(len(chosen)==metrics['big'],(run,t[h],'big count'))
        picked[int(t[h]*1000)]=(e,chosen)
    return total,picked

def disjoint(mat):
    # Number of ordered pairs of nonincident bipartite edges by inclusion-exclusion.
    q=mat.sum((1,2));a=mat.sum(1);b=mat.sum(2)
    pairs=q*(q-1)-(a*(a-1)).sum(1)-(b*(b-1)).sum(1)
    need((pairs>=0).all(),'matching')
    return pairs>0

def classification(x,box,classes,e):
    # Periodic candidate search, then independently compute the full bead-by-bead
    # boolean contact matrix for every candidate molecule pair.
    nb=len(classes)
    c=x.reshape(N,nb,3)
    i,j=cKDTree(x%box,boxsize=box).query_pairs(.6000001,output_type='ndarray').T//nb
    candidates=np.unique(i[i!=j]*N+j[i!=j])
    a,b=divmod(candidates,N)
    d=c[a,:,None,:]-c[b,None,:,:]
    d-=box*np.floor(.5+d/box)
    contact=np.einsum('ijkl,ijkl->ijk',d,d)<=.36
    accepted=disjoint(contact)
    need(np.array_equal(candidates[accepted],e),'coordinates do not reconstruct cached graph')
    m=contact[accepted]
    x,y=classes[:,None],classes[None,:]
    bb=(x==0)|(y==0);dk=(x==2)|(y==2);ring=(x==1)|(y==1)
    descriptors=[m[:,mask].any(1) for mask in [(x==1)&(y==1),ring,dk,bb]]
    lost=[~disjoint(m & ~cat) for cat in (dk,ring,bb)]
    return np.stack(descriptors+lost,axis=1).astype(int),m

def verify_profile(lib,run,profiles,identities):
    whole,picked=select(lib,run)
    counts={'all':np.zeros(len(keys),int),'bridge':np.zeros(len(keys),int)}
    tested={'all':0,'bridge':0}
    unique=set()
    classes,names=atom_classes(run)
    for ps,x,box in (subframes(run,set(picked)) if picked else []):
        e,chosen=picked[ps]
        flags,mat=classification(x,box,classes,e)
        counts['all']+=flags.sum(0)
        tested['all']+=len(e)
        for code,(nl,nr) in chosen.items():
            index=np.searchsorted(e,code)
            i,j=divmod(code,N)
            k=(run,ps,i+1,j+1)
            target=identities.pop(k)
            verified={name:int(v) for name,v in zip(keys,flags[index])}
            for name,v in verified.items():
                need(int(target[name])==v,(k,name,target[name],v))
            counts['bridge']+=flags[index]
            tested['bridge']+=1
            unique.add(code)
            pairs=np.argwhere(mat[index])
            # Explicit exhaustive two-contact search for every selected bridge.
            for typ,name in [(None,None),(0,'lost_no_BB'),(1,'lost_no_ring_SC'),(2,'lost_no_DK_SC')]:
                selected=[(a,b) for a,b in pairs if typ is None or (classes[a]!=typ and classes[b]!=typ)]
                ok=any(a!=c and b!=d for a,b in selected for c,d in selected)
                need(ok==(name is None or not verified[name]),(k,name))
            text=';'.join(names[a]+'-'+names[b] for a,b in pairs)
            sides.append(dict(run=run,ps=ps,i=i+1,j=j+1,side_i=nl,side_j=nr,before=nl+nr,
                              **verified,contacts=text))
    for scope in counts:
        row=dict(frames=len(picked),whole_edges=whole,tested=tested[scope],
                 unique_bridge_pairs=len(unique),**dict(zip(keys,map(int,counts[scope]))))
        target=profiles.pop((run,scope))
        for name,v in row.items():
            need(int(target[name])==v,(run,scope,name,target[name],v))
        result.append(dict(run=run,scope=scope,**row))
    print(run,whole,len(picked),tested,flush=True)

def main(lib):
    signed(A/'BRIDGE_SCOPE.md')
    profiles=table('bridge_profile.tsv',lambda r:(r['run'],r['scope']))
    identities=table('bridge_identity.tsv',lambda r:(r['run'],int(r['ps']),int(r['i']),int(r['j'])))
    for seq in ('WFD_r','KWW_slo'):
        for rep in '123':
            for arm in 'AH':
                verify_profile(lib,seq+rep+'_'+arm,profiles,identities)
    need(not identities and not profiles,'unmatched output rows')
    for p,h in hashes.items():need(digest(root.parent/p)==h,('changed during check',p))
    with (here/'bridge_sides.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(sides[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(sides)
    summary={}
    for peptide in ('WFD','KWW','both'):
        for scope in ('all','bridge'):
            s=[r for r in result if r['scope']==scope and (peptide=='both' or r['run'].startswith(peptide))]
            summary[peptide+'_'+scope]={k:sum(r[k] for r in s) for k in s[0] if k not in ('run','scope')}
    print(json.dumps(summary,indent=2))
    report=dict(status='PASS',nm=.6,window_ns='500.5–699.5, sampled at 1 ns',
                frames_checked=2400,profile_rows=len(result),identity_rows=len(sides),
                method='BFS forest + fundamental cycles from cached graphs; NetworkX bridge deletion and side enumeration on every selected frame. Rebuild whole graph from local XTC, derive classes from per-run ITP, use disjoint matching counts on full bead contact matrices and brute-force nonincident contact pairs on each bridge.',
                limits='Only 0.60 nm. XTC decoded only at all selected bridge frames. Original XTC receipts retained, not rehashed. Multiple contacts and frames are not independent evidence.',
                summary=summary,rows=result,inputs=hashes,xtc_receipt_sha256=receipt,
                scripts={p.name:digest(p) for p in [here/'bridge_check.py',here/'verify.py',here/'forest.cpp',root/'fine.py']},
                side_table_sha256=digest(here/'bridge_sides.tsv'))
    (here/'bridge_audit.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        so=Path(tmp)/'forest.dylib'
        subprocess.run(['clang++','-std=c++17','-O3','-dynamiclib',str(here/'forest.cpp'),'-o',str(so)],env=dict(os.environ,TMPDIR=tmp),check=True)
        lib=ctypes.CDLL(str(so))
        lib.forest.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3
        lib.forest.restype=None
        main(lib)

