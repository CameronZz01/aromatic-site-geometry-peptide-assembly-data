"""Local P2a secondary read §4.2. All contact, member and frame IDs start at zero."""
import os
for var in 'OPENBLAS_NUM_THREADS MKL_NUM_THREADS OMP_NUM_THREADS NUMEXPR_NUM_THREADS VECLIB_MAXIMUM_THREADS'.split():
    os.environ[var]='1'
from pathlib import Path
import csv, sys, hashlib, datetime, json, itertools
import numpy as np
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
D=Path(__file__).resolve().parent
P=D.parents[1]
R=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-001'
AUX=P/'P2A_AUX_PREREAD.md'
RECEIPT=P/'validation/receipt.json'
VA=P/'validation/arms.tsv'
N=600
BEADS='W_BB W_SC1 W_SC2 W_SC3 W_SC4 W_SC5 F_BB F_SC1 F_SC2 F_SC3 D_BB D_SC'.split()
SCOPES={'main':(8,.8),'dist1':(8,1.),'size60':(60,.8)}
OUTCOMES=['has_RR','no_RR','none']
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def check(flag,msg):
    if not flag: raise ValueError(str(msg))
def sha(p):
    with p.open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
        return h.hexdigest()
def readtsv(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,records,columns=None):
    with p.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns if columns is not None else records[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(records)
def audit():
    check(sha(RECEIPT)=='01e665130f3616d5bec39d0fa3266b8c2fd479d68e7b2f7808368a3a535cedff','receipt')
    r=json.loads(RECEIPT.read_text())
    check(r['technical']==r['geometry']=='PASS','gates')
    for p in [AUX,VA]:
        check(sha(p)==r['sha256'][str(p.relative_to(P))],p)
    runs=readtsv(VA)
    check(len(runs)==len(set(z['arm'] for z in runs))==24,'runs')
    return runs

def dist2(x,y,b):
    dv=x-y
    dv-=b*np.rint(dv/b)
    return np.einsum('ij,ij->i',dv,dv)
def candidate_minima(x,b,lab):
    # Identify all eligible component pairs; exact squared distance re-evaluated
    # on original 12-bead XTC positions, not cKDTree's rounded distances.
    idx=np.flatnonzero((np.bincount(lab,minlength=N)[lab]>=8).repeat(12))
    if len(np.unique(lab[idx//12]))<2:return {}
    u,v=idx[cKDTree(x[idx]%b,boxsize=b).query_pairs(1.000000001,output_type='ndarray')].T
    a,bid=lab[u//12],lab[v//12]
    sel=a!=bid
    if not sel.any():return {}
    p,q=np.where(a<bid,u,v)[sel],np.where(a<bid,v,u)[sel]
    ds=dist2(x[p],x[q],b)
    order=np.lexsort((q%12,p%12,q//12,p//12,ds))
    best={}
    for h in order:
        if ds[h]>1:break
        key=int(lab[p[h]//12]),int(lab[q[h]//12])
        best.setdefault(key,(float(ds[h]),int(p[h]),int(q[h])))
    return best
def nearest(x,b,A,B):
    # Minimize over all beads in both original sets. Expand KD search radius
    # by 1e-9 nm only for candidate generation, then sort by exact distance.
    ia=np.ravel(A[:,None]*12+np.arange(12)[None,:])
    ib=np.ravel(B[:,None]*12+np.arange(12)[None,:])
    tree=cKDTree(x[ib]%b,boxsize=b)
    da,_=tree.query(x[ia]%b,workers=1)
    bound=da.min()+1e-9
    rows=[]
    for h in ia[da<=bound]:
        nbr=ib[tree.query_ball_point(x[h]%b,bound)]
        for n,d in zip(nbr,dist2(x[h],x[nbr],b)):
            rows.append((d,h//12,n//12,h%12,n%12,h,n))
    d,_,_,_,_,p,q=min(rows)
    return float(d),int(p),int(q)
def pos(tr,t):
    ps=50500+t*1000
    tr.seek(ps//20)
    u=tr.read()
    b=np.diag(u.box).astype(float)
    check(u.time==ps and u.step==ps*50 and u.x.shape==(7200,3) and
          np.isfinite(u.x).all() and b.min()>10 and np.all(np.diag(b)==u.box),'coordinates')
    return u.x.astype(float),b
def water(coords,A,B,frame,m):
    p,q=m[1],m[2];a,b=p//12,q//12
    check(a in A and b in B,'index chains')
    w,n=coords[frame]
    return dict(d_nm=np.sqrt(m[0]),chain_a=a,chain_b=b,bead_a=p%12,bead_b=q%12,
                type_a=BEADS[p%12],type_b=BEADS[q%12],
                local_W=(w[a]+w[b])/2,background_W=(w[A].mean()+w[B].mean())/2,
                local_N=(n[a]+n[b])/2,background_N=(n[A].mean()+n[B].mean())/2)
def cross(edges,lab,a,b):
    i,j,rr=edges.T
    x,y=lab[i],lab[j]
    m=(x==a)&(y==b)
    h=(x==b)&(y==a)
    return {(int(i[p]),int(j[p])):int(rr[p]) for p in np.flatnonzero(m)} | \
        {(int(j[p]),int(i[p])):int(rr[p]) for p in np.flatnonzero(h)}
def disjoint(E):
    return min(len({p[k] for p in E}) for k in [0,1])>=2
def follow(path):
    check(len(path)==6,'s + 5')
    first=path[0];n=len(first)
    nrr=sum(first.values())
    status='has_RR' if nrr else 'no_RR' if n else 'none'
    i,j=next(iter(first)) if n==1 else (-1,-1)
    on='single' if n==1 else 'disjoint' if disjoint(first) else 'shared' if n else 'none'
    double=[disjoint(e) for e in path]
    for e,k in zip(path,double):
        check(k==any(p!=r and q!=s for (p,q),(r,s) in itertools.combinations(e,2)),'independent edges')
    res=dict(n_edges=n,n_RR=nrr,i=i,j=j,status=status,layout=on,
             any_5=int(bool(path[-1])) if n else 'NA',
             all_1to5=int(all(path[1:])) if n else 'NA',
             disjoint_1to5=int(any(double[1:])) if n else 'NA',
             single_end5=('original' if (i,j) in path[-1] else 'other' if path[-1] else 'absent') if n==1 else 'NA')
    for h,g in enumerate(path):
        res['cross_'+str(h)]=';'.join(f'{p}:{q}' for p,q in sorted(g)) or '-'
        res['double_'+str(h)]=int(double[h])
    return res
def uinfo(t,early,comp,A,B,a,b,coords):
    cols='d_nm chain_a chain_b bead_a bead_b type_a type_b local_W background_W local_N background_N'.split()
    why='no_earlier' if t==0 else 'members_changed'
    values=dict.fromkeys(cols,'NA')
    if t and np.array_equal(np.flatnonzero(comp[t-1]==a),A) and np.array_equal(np.flatnonzero(comp[t-1]==b),B):
        # Labels are minimum chain IDs. Identical sets require identical labels.
        x,bx=early
        m=nearest(x,bx,A,B)
        why='entry1' if m[0]>1 else 'entry08' if m[0]>.8**2 else 'already'
        values['d_nm']=np.sqrt(m[0])
        if why.startswith('entry'):values=water(coords,A,B,t-1,m)
    return dict(early=why,**{'u_'+k:v for k,v in values.items()})
def fixed(path):
    with np.load(path,allow_pickle=False) as z:
        lab=z['comp'].astype('int64')
        e=z['edge'].astype('int64')
        check(np.array_equal(z['time_ps'],50500+np.arange(300)*1000),'frame time')
    check(lab.shape==(300,600) and e.ndim==2 and e.shape[1]==4 and e.min()>=0
          and e[:,0].max()<300 and np.all(e[:,1]<e[:,2]) and e[:,2].max()<600 and e[:,3].max()<=1,'core')
    check(np.all(np.diff(e[:,0])>=0),'frame sort')
    edges=np.split(e[:,1:],np.bincount(e[:,0],minlength=300).cumsum()[:-1])
    for j,m in enumerate(lab):
        labels,ids=np.unique(m,return_index=True)
        check(np.array_equal(labels,ids) and np.all(m[edges[j][:,0]]==m[edges[j][:,1]]),'label convention')
    return lab,edges
def waters(path):
    with np.load(path,allow_pickle=False) as z:
        i,w,n=[z[k] for k in ['i','w','n']]
        check(np.array_equal(z['t_ps'],50500+i*1000),'water time')
    check(len(i)==59 and set(i)==set(range(0,300,10))|set(range(9,290,10)), 'water grid')
    check(w.shape==n.shape==(59,600) and np.isfinite(n).all() and (w>=0).all()
          and (w<=1).all() and (n>=w).all(),'water values')
    return {int(k):(a.astype(float),b.astype(float)) for k,a,b in zip(i,w,n)}
def run(arm):
    info,=[z for z in audit() if z['arm']==arm]
    xtc=R/info['node']/'trr'/arm/'md.xtc'
    core=D.parent/'core'/(arm+'.npz')
    wat=D.parent/'water'/(arm+'.npz')
    wcheck=wat.with_suffix('.json')
    begin=stamp()
    check(sha(xtc)==info['traj_sha'],'trajectory')
    wc=json.loads(wcheck.read_text())
    check(wc['arm']==arm and wc['sha256']==sha(wat) and wc['trr']==info['trr_sha'],'verified water')
    inputs={str(p.relative_to(P)):sha(p) for p in [AUX,RECEIPT,core,wat,wcheck,Path(__file__)]}
    comp,edges=fixed(core)
    coords=waters(wat)
    group=[];counts=[];pair_checks=0
    with XTCFile(str(xtc),'r') as tr:
        for t in range(0,300,10):
            lab=comp[t]
            x,b=pos(tr,t)
            early=pos(tr,t-1) if t else None
            best=candidate_minima(x,b,lab)
            sizes=np.bincount(lab,minlength=N)
            for cutoff in (8,60):
                n=int((sizes>=cutoff).sum())
                counts.append(dict(arm=arm,frame=t,t_ns=50.5+t,minimum=cutoff,total=n*(n-1)//2))
            # Independent nearest cross check for every pair at start, middle,
            # end and for each eligible encounter on all other frames.
            if t in [0,140,290]:
                for a,c in itertools.combinations(np.flatnonzero(sizes>=8),2):
                    m=nearest(x,b,np.flatnonzero(lab==a),np.flatnonzero(lab==c))
                    check(best.get((a,c))==(m if m[0]<=1 else None),'pair screening')
                    pair_checks+=1
            for (a,c),v in sorted(best.items()):
                A,B=np.flatnonzero(lab==a),np.flatnonzero(lab==c)
                check(nearest(x,b,A,B)==v,'nearest')
                check(not cross(edges[t],lab,a,c),'already connected')
                detail=water(coords,A,B,t,v)
                path=[cross(edges[j],lab,a,c) for j in range(t+1,t+7)]
                source=uinfo(t,early,comp,A,B,a,c,coords)
                group.append(dict(arm=arm,frame=t,t_ns=50.5+t,ca=a,cb=c,na=len(A),nb=len(B),
                             **detail,**follow(path),**source))
    check(all(sha(P/key)==val for key,val in inputs.items()),'changed inputs')
    fields=['arm','frame','t_ns','ca','cb','na','nb','d_nm','chain_a','chain_b','bead_a','bead_b',
            'type_a','type_b','local_W','background_W','local_N','background_N',
            *follow([{}]*6),'early',*['u_'+k for k in ['d_nm','chain_a','chain_b','bead_a','bead_b',
            'type_a','type_b','local_W','background_W','local_N','background_N']]]
    write(D/(arm+'.counts.tsv'),counts)
    write(D/(arm+'.tsv'),group,fields)
    rec=dict(arm=arm,beg=begin,end=stamp(),inputs=inputs,trajectory=info['traj_sha'],pairs_checked=pair_checks,
             results={arm+suffix:sha(D/(arm+suffix)) for suffix in ['.counts.tsv','.tsv']})
    with (D/(arm+'.json')).open('x') as f:json.dump(rec,f,ensure_ascii=False,indent=2)
    print(arm,'complete',flush=True)
def selftest():
    x=np.zeros((7200,3));x[:96]=[.5,.5,.5];x[96:192]=[9.8,.5,.5];x[192:]=[5,5,5]
    b=np.ones(3)*10
    lab=np.arange(600);lab[:8]=0;lab[8:16]=8
    m=candidate_minima(x,b,lab)
    check(set(m)=={(0,8)} and m[0,8][1:]==(0,96),'PBC or tie')
    check(nearest(x,b,np.arange(8),np.arange(8,16))==m[0,8],'ties')
    f=follow([{(2,3):1}]+[{(2,4):0,(1,4):0}]*3+[{}, {(2,4):1,(1,3):0}])
    check(f['single_end5']=='other' and f['disjoint_1to5'] and not f['all_1to5'] and f['any_5'],'edge history')
    f=follow([{}]+[{(2,4):1}]*5)
    check(f['any_5']=='NA' and f['status']=='none','no edge')
    check(uinfo(0,None,None,None,None,None,None,None)['early']=='no_earlier','history')
    print('selftest passed')
if __name__=='__main__':
    if sys.argv[1]=='test':selftest()
    else:run(sys.argv[1])
