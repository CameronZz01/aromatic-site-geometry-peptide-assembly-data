"""Check every singleton event on the union of the three prespecified contact gates."""
from trace import *
from concurrent.futures import ProcessPoolExecutor
def links(x,b,A,B):
    X,Y=x[A]%b,x[B]%b
    part=cKDTree(X,boxsize=b).sparse_distance_matrix(cKDTree(Y,boxsize=b),.600000001,output_type='ndarray')
    if len(part)<2:return set()
    a,c=part['i'],part['j']
    keep=dist2(X[a],Y[c],b)<=.36
    i,j=A[a[keep]],B[c[keep]]
    pid=(i//12)*600+j//12
    order=np.argsort(pid)
    if len(order)<2:return set()
    h=np.r_[0,1+np.flatnonzero(np.diff(pid[order]))]
    def multi(p):
        return np.minimum.reduceat(p[order],h)!=np.maximum.reduceat(p[order],h)
    z=pid[order][h[multi(i)&multi(j)]]
    return set(zip((z//600).tolist(),(z%600).tolist()))
def runfine(z):
    arm=z['arm']
    table=D/(arm+'.tsv')
    tablehash=json.loads((D/(arm+'.json')).read_text())
    check(sha(table)==tablehash['results'][table.name],'encounter provenance')
    root=R/z['node']/'trr'/arm/'md.xtc'
    core=D.parent/'core'/(arm+'.npz')
    check(sha(core)==tablehash['inputs'][str(core.relative_to(P))] and sha(root)==z['traj_sha'],'provenance')
    with np.load(core) as z0:comp=z0['comp']
    rows=[]
    with XTCFile(str(root),'r') as tr:
        for r in readtsv(table):
            if r['layout']!='single':continue
            t,a,c=[int(r[k]) for k in ['frame','ca','cb']]
            p,q=int(r['i']),int(r['j'])
            A=np.flatnonzero((comp[t]==a).repeat(12));B=np.flatnonzero((comp[t]==c).repeat(12))
            ps=50500+(t+1)*1000
            tr.seek(ps//20)
            hit=[];orig=[]
            for f in range(251):
                u=tr.read()
                b=np.diag(u.box).astype(float)
                check(u.time==ps+20*f and u.step==(ps+20*f)*50 and np.array_equal(np.diag(b),u.box)
                      and np.isfinite(u.x).all() and b.min()>10 and u.x.shape==(7200,3),'grid')
                edges=links(u.x.astype(float),b,A,B)
                if f%50==0:
                    point=r['cross_'+str(f//50)]
                    expected=set() if point=='-' else {tuple(map(int,v.split(':'))) for v in point.split(';')}
                    check(expected==edges,(arm,t,f,'edge audit'))
                hit.append(int(bool(edges)))
                orig.append(int((p,q) in edges))
            check(hit[0]==orig[0]==1 and hit[-1]==int(r['any_5']) and orig[-1]==(r['single_end5']=='original'),'endpoint')
            rows.append({**{k:r[k] for k in ['arm','frame','ca','cb','d_nm','na','nb','i','j','status','single_end5']},
                         'n':251,'s_ps':ps,'end_ps':ps+5000,'every_20ps_any':min(hit),'every_20ps_original':min(orig),
                         'any_count':sum(hit),'original_count':sum(orig),'any_bits':''.join(map(str,hit)),
                         'original_bits':''.join(map(str,orig))})
    print(arm,'20ps complete',flush=True)
    return rows
def collect():
    runs=audit()
    with ProcessPoolExecutor(max_workers=3) as pool:
        records=sum(list(pool.map(runfine,runs)),[])
    columns=['arm','frame','ca','cb','d_nm','na','nb','i','j','status','single_end5','n','s_ps','end_ps','every_20ps_any',
             'every_20ps_original','any_count','original_count','any_bits','original_bits']
    write(D/'fine.tsv',records,columns)
    sums=[]
    for scope,(size,dist) in SCOPES.items():
        for tag in [z['arm'] for z in runs]+['pooled_'+k for k in ['k5_F','k5_N','k25_F','k25_N']]+['pooled_all']:
            chosen=[z['arm'] for z in runs if tag=='pooled_all' or z['arm']==tag or tag.startswith('pooled_') and z['arm'].endswith(tag[7:])]
            subset=[r for r in records if r['arm'] in chosen and min(int(r['na']),int(r['nb']))>=size and float(r['d_nm'])<=dist]
            for label in OUTCOMES[:2]+['both']:
                group=[r for r in subset if r['status']==label or label=='both']
                sums.append(dict(scope=scope,arm=tag,status=label,n=len(group),
                                 end5_any=sum(r['single_end5']!='absent' for r in group),
                                 end5_original=sum(r['single_end5']=='original' for r in group),
                                 every_1ns_any=sum('0' not in r['any_bits'][::50] for r in group),
                                 every_1ns_original=sum('0' not in r['original_bits'][::50] for r in group),
                                 every_20ps_any=sum(r['every_20ps_any'] for r in group),
                                 every_20ps_original=sum(r['every_20ps_original'] for r in group)))
    write(D/'fine_counts.tsv',sums)
    with (D/'fine.json').open('x') as f:
        json.dump(dict(time=stamp(),n_single=len(records),sample_points=len(records)*251,common_grid_checks=len(records)*6,
                       script=sha(Path(__file__)),index=sha(D/'index.json'),table=sha(D/'fine.tsv'),
                       summary=sha(D/'fine_counts.tsv')),f,indent=2)
def test():
    b=np.array([12.,13.,14.]);x=np.zeros((7200,3));x[12:]=5
    A=np.arange(12);B=A+12
    x[12]=[11.5,0,0]
    check(links(x,b,A,B)==set(),'shared bead only')
    x[13]=[11.42,0,0]
    check(links(x,b,A,B)=={(0,1)},'PBC direct edge')
    x[1:12]=4
    check(links(x,b,A,B)==set(),'sharing reversed')
    x[10]=[0,0,0]
    check(links(x,b,B,A)=={(1,0)},'edge direction')
    print('20ps fixtures passed')
if __name__=='__main__':
    if sys.argv[1]=='--run':collect()
    elif sys.argv[1]=='--test':test()
