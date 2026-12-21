"""Audit four P0a tables directly against early/cache. No XTC or production imports."""
from pathlib import Path
import csv, os, math, hashlib, json, ctypes, subprocess, tempfile, sys
from collections import Counter
for k in ['OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import numpy as np

here=Path(__file__).resolve().parent
root=here.parent
N=600
seen=Counter()
audited=Counter()
db={}
files={}
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def ident(tab,row):
    k=(row['run'],float(row['nm']),int(row['lo']))
    if tab in ('trace','opportunities'): k+=(float(row['t']),)
    if tab=='counts': k+=(int(row['threshold']),row['group'])
    return k
def check(tab,row):
    key=ident(tab,row)
    actual=db[tab].pop(key)
    need(set(actual)==set(row),(tab,key,actual.keys(),row.keys()))
    for k,v in row.items():
        val=actual[k]
        if v is None:ok=val=='NA'
        elif isinstance(v,str):ok=v==val
        else:ok=math.isclose(v,float(val),rel_tol=5.01e-10,abs_tol=1e-14)
        need(ok,(tab,key,k,'expected',v,'file',val))
    audited[tab]+=1

def frame(lib,code,mask,near,cut):
    need(((np.diff(code)>0).all() and (code//N<code%N).all() and (code>=0).all()),'canonical pairs')
    e=code[(mask & {0.6:2,0.55:1,0.65:4}[cut])!=0].astype(np.int32)
    lab=np.empty(N,np.int32)
    stats=np.empty(5,np.int32)
    lib.forest(len(e),e.ctypes.data,lab.ctypes.data,stats.ctypes.data)
    nc,w,tri,bridges,big=map(int,stats)
    sizes=Counter(lab.tolist())
    leaders=sorted(sizes,key=lambda k:(-sizes[k],k))
    need(len(leaders)==nc,'labels')
    p=leaders[0]
    q=leaders[1] if nc>1 else -1
    metrics=dict(l1=sizes[p],l2=sizes[q],nc=nc,n=len(e),degree=len(e)/300,closure=3*tri/w,bridges=bridges,big=big)
    return metrics,lab,p,q,e,code,near

def opportunity(z,future,t):
    metrics,lab,p,q,e,code,near=z
    a,b=metrics['l1'],metrics['l2']
    if a==b:seen['tied_largest']+=1
    seen['eq_60']+=int(b==60)
    seen['eq_120']+=int(b==120)
    side=np.zeros(N,np.int8)
    side[lab==p]=1
    side[lab==q]=2
    def crossing(pairs):
        return (side[pairs//N]+side[pairs%N])==3
    n08=n10=None
    if near is not None:
        nearpairs=near[crossing(code)]
        n08=int(1 in nearpairs)
        n10=int(len(nearpairs)>0)
        seen['near_10_not_08']+=int(n08!=n10)
    direct=future[0][4]
    direct=direct[crossing(direct)]
    ends=np.unique(np.concatenate(divmod(direct,N)))
    l,r=map(int,np.bincount(side[ends],minlength=3)[1:3])
    seq=[]
    for f in future:
        new=f[1]
        # A 3 x N contingency table of initial side vs. every new component.
        table=np.bincount(side.astype(int)*N+new,minlength=3*N).reshape(3,N)
        keep=(table[1]>=math.ceil(4*a/5))&(table[2]>=math.ceil(4*b/5))
        if np.any(keep & ((5*table[1]==4*a)|(5*table[2]==4*b))):seen['exact_80_co']+=1
        seq.append(int(keep.any()))
    return dict(t=t,n1=a,n2=b,close08=n08,close10=n10,join1=seq[0],
                first_join=(seq.index(1)+1) if any(seq) else None,by10=int(any(seq)),
                through5=int(sum(seq[:5])==5),through10=int(sum(seq)==10),
                at10=seq[-1],direct1=len(direct),ends1a=l,ends1b=r,
                multi1=int(l>1 and r>1),co_bits=''.join(map(str,seq)))

def block(lib,run,cut,lo,hi,records):
    base=dict(run=run,seq=run[:3],arm=run[-1],start=int(run[-3]),nm=cut,lo=lo,hi=hi)
    zs=[frame(lib,*rec,cut) for rec in records]
    need(len(zs)==hi-lo,'window')
    rows=[]
    metrics=[z[0] for z in zs]
    for j,x in enumerate(metrics):
        t=lo+j+0.5
        check('trace',dict(base,t=t,**x))
        if x['l2']>=60 and j+10<len(zs):
            vals=opportunity(zs[j],zs[j+1:j+11],t)
            check('opportunities',dict(base,**vals))
            rows.append(vals)
    full=''.join('1' if m['nc']==1 else '0' for m in metrics)
    means={k:math.fsum(v[k] for v in metrics)/len(metrics) for k in ['l1','l2','nc','closure','degree']}
    check('summary',dict(base,**means,frames=len(metrics),full=full.count('1'),
        cut_full=sum(v['nc']==1 and v['big']>=1 for v in metrics),
        into_full=full.count('01'),out_full=full.count('10'),longest_full=max(map(len,full.split('0'))),
        two60=sum(v['l2']>59 for v in metrics),two120=sum(v['l2']>119 for v in metrics)))
    for threshold in (60,120):
        groups=['any']
        if lo>=350:groups+=['close08_0','close08_1','close10_0','close10_1']
        for g in groups:
            group=[r for r in rows if r['n2']>=threshold and (g=='any' or r[g[:-2]]==int(g[-1]))]
            m=len(group)
            joined=[r for r in group if r['join1']==1]
            j=len(joined)
            if m==0:seen['zero_origins']+=1
            if j==0:seen['zero_joined']+=1
            check('counts',dict(base,threshold=threshold,group=g,origin=m,
                by10=sum(r['first_join'] is not None for r in group),
                join1=j,through5=sum(r['through5'] for r in joined),
                through10=sum(r['through10'] for r in joined),
                at10=sum(r['at10'] for r in group),pjoin1=j/m if m else None,
                p5_if1=sum(r['through5'] for r in joined)/j if j else None,
                direct_given1=sum(r['direct1']!=0 for r in joined),
                multi_given1=sum(r['multi1'] for r in joined),
                direct_nojoin=sum(r['direct1']!=0 and r['join1']==0 for r in group)))

def run_phase(lib,phase,run,start,mid,end):
    path=root/phase/(run+'.npz')
    files[str(path.relative_to(root))]=digest(path)
    with np.load(path,allow_pickle=False) as z:
        t,ptr,code,g,near=(z[k] for k in ['t','ptr','code','g','near08'])
    need(np.array_equal(t,np.arange(start,end)+0.5) and len(ptr)==351 and ptr[0]==0 and ptr[-1]==len(code)==len(g)==len(near),'phase grid')
    if phase=='early':
        need(np.isin(g,[0,2]).all() and (near==255).all(),'early flags')
        cuts=[0.6]
    else:
        need(np.isin(g,[0,4,6,7]).all() and (near<=1).all() and (near[g>0]==1).all(),'nested and near flags')
        cuts=[0.6,0.55,0.65]
    frames=[(code[a:b],g[a:b],near[a:b] if phase=='cache' else None) for a,b in zip(ptr,ptr[1:])]
    for nm in cuts:
        for lo,hi in [(start,mid),(mid,end)]:
            block(lib,run,nm,lo,hi,frames[lo-start:hi-start])

def main(lib):
    files['PLAN.md']=digest(root/'PLAN.md')
    for tab in ('trace','summary','opportunities','counts'):
        path=root/'P0a'/(tab+'.tsv')
        files[str(path.relative_to(root))]=digest(path)
        db[tab]={}
        with path.open() as fh:
            for row in csv.DictReader(fh,delimiter='\t'):
                key=ident(tab,row)
                need(key not in db[tab],('duplicate',tab,key))
                db[tab][key]=row
    for seq in ('KWW_slo','WFD_r'):
        for start in '123':
            for arm in 'AH':
                run=seq+start+'_'+arm
                run_phase(lib,'early',run,0,50,350)
                run_phase(lib,'cache',run,350,500,700)
                print(run,'ok',flush=True)
    for tab in db:need(not db[tab],(tab,len(db[tab])))
    for p in files:need(digest(root/p)==files[p],('changed during audit',p))
    print(json.dumps(dict(checked=audited,boundary_cases=seen),indent=2))
    report=dict(status='PASS',checked_rows=audited,boundary_cases=seen,inputs=files,
        verifier={p.name:digest(p) for p in (here/'verify.py',here/'forest.cpp')},
        scope='Every table row and field, graph from cached flags; no XTC or physical distance reconstruction.')
    (here/'audit.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        so=Path(tmp)/'forest.dylib'
        subprocess.run(['clang++','-std=c++17','-O3','-dynamiclib',str(here/'forest.cpp'),'-o',str(so)],env=dict(os.environ,TMPDIR=tmp),check=True)
        lib=ctypes.CDLL(str(so))
        lib.forest.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3
        lib.forest.restype=None
        main(lib)

