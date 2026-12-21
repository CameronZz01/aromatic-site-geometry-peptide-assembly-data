"""Post hoc native-cadence test, reuse measured P1 graph definition."""
from track import *
import struct
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
def subframes(run,wanted):
    visited=set()
    for p,d in sorted(orig.data_for(run).values(),key=lambda x:x[1]['xtc']['first_step']):
        idx=[]
        with p.open('rb') as f:
            for _ in range(d['xtc']['frames']):
                pos=f.tell();row=f.read(92)
                magic,na,step,ps=struct.unpack_from('>iiif',row)
                size=struct.unpack_from('>i',row,88)[0]
                check(magic==1995 and na==d['xtc']['natoms'] and size>0 and ps==step*.02,run)
                if ps in wanted:idx.append((pos,int(ps)))
                f.seek(4*((size+3)//4),1)
            check(f.tell()==d['xtc']['bytes'],p)
        with XTCFile(str(p),'r') as f:
            for pos,ps in idx:
                f._bytes_seek(pos);fr=f.read()
                check(fr.time==ps and ps not in visited,'unexpected timestamp')
                visited.add(ps);b=fr.box.astype(float)
                check(np.all(b==np.diag(np.diag(b))) and np.diag(b).min()>10,'box')
                yield ps,fr.x[:N*orig.mapping(run[:3])[0]].astype(float),np.diag(b)
    check(wanted==visited,'missing frames')
def labels(run,nb):
    base=D.parent/'paper2_P1_continuation_and_packing_originals_20261217'
    gro,=base.glob('*/*/runs/'+run+'/md.gro')
    with gro.open() as f:
        next(f);next(f)
        seq=[s[5:10].strip()+str(int(s[:5])%3 or 3)+'.'+s[10:15].strip() for s in itertools.islice(f,nb*N)]
    check(seq==seq[:nb]*N,'gro mapping')
    return seq[:nb]
def run_one(run,group):
    block=get_frames(run,'cache',2)
    nb,arom,_,_=orig.mapping(run[:3]);site=np.full(nb,-1); names=labels(run,nb)
    for ix,ids in enumerate(arom):site[ids]=ix
    check(set(np.where(site>=0)[0])=={k for k,name in enumerate(names) if name[:3] in ['TRP','PHE'] and '.SC' in name},'aromatic mapping')
    want={};events=[];contacts=[]
    for row in group.itertuples():
        z=block[int(row.t)-350];a=np.flatnonzero(z['lab']==z['p']);b=np.flatnonzero(z['lab']==z['q'])
        check(z['t']==row.t and len(a)==row.n1 and len(b)==row.n2,run)
        t=int(row.t*1000)
        for ps in range(t+1000,t+5001,20):want.setdefault(ps,[]).append((t,row,a,b))
    for ps,x,box in subframes(run,set(want)):
        e,_,_,_=orig.edges(x,box,nb,site)
        g=csr_matrix((np.ones(len(e)),(e//N,e%N)),shape=(N,N))
        nc,lab=csgraph.connected_components(g,directed=False)
        for t,row,a,b in want[ps]:
            y=co(lab,a,b);dt=ps-t
            if dt%1000==0:
                check(y==int(str(row.co_bits)[dt//1000-1]) and np.array_equal(e//N,block[ps//1000-350]['xi']) and np.array_equal(e%N,block[ps//1000-350]['xj']),'ns repeat')
            events.append([run,t/1000,dt,ps,y])
            if dt!=1000:continue
            mask=np.zeros(N,dtype='i1');mask[a]=1;mask[b]=-1
            direct=e[mask[e//N]*mask[e%N]==-1];check(len(direct)==row.direct1,'cross')
            coords=x.reshape(N,nb,3)
            for pair in direct:
                i,j=divmod(int(pair),N)
                dr=coords[i,:,None]-coords[j,None,:];dr-=box*np.rint(dr/box)
                u,v=np.where((dr**2).sum(axis=-1)<=.36)
                contacts.append([run,t/1000,ps,i+1,j+1,len(u),int(np.any((site[u]>=0)&(site[v]>=0))),
                                 ';'.join(names[l]+'-'+names[r] for l,r in zip(u,v))])
    out=OUT/'fine';out.mkdir(exist_ok=True)
    check(len(events)==len(group)*201,run)
    pd.DataFrame(events,columns='run t dt_ps ps co'.split()).to_csv(out/(run+'.tsv'),sep='\t',index=False)
    pd.DataFrame(contacts,columns='run t ps i j bead_pairs any_arom types'.split()).to_csv(out/(run+'.edges.tsv'),sep='\t',index=False)
    print(run,len(events),len(want),flush=True)
if __name__=='__main__':
    src=OUT/'opportunities.tsv'
    check(digest(src)=='6b0085af8bc8c7b8b4298fc46aa9740472b74010e1e958872e16944a0949c859','source')
    pool=pd.read_table(src,dtype={'co_bits':str}).query('nm==.6 and lo==500 and join1==1')
    check(len(pool)==28 and set(pool.arm)=={'H'},'fixed selection')
    for run,g in pool.groupby('run'):
        if run.startswith(sys.argv[1]):run_one(run,g)
