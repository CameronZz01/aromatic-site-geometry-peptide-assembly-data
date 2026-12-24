"""Bridges of the contact graphs and the states of the same edges in adjacent frames."""
import os,sys,hashlib,datetime,json,csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from statistics import mean
D=Path(__file__).resolve().parent
P=D.parents[1]
CORE=D.parent/'core'
sys.path.insert(0,str(P/'bridge_check'))
from match import all_bridges, R
cuts,need,np,N=R.cuts,R.check,R.np,R.N
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads(p.read_bytes())
def tab(name,rows):
    with (D/name).open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
T=np.arange(50500,350000,1000)
def ratio(x,n):return 100*x/n if n else 'NA'
def frame(keys,flags,hits,comp):
    nb,big=cuts(keys)
    allcut=all_bridges(keys)
    need(nb==len(allcut) and set(big)<=allcut,'bridge count')
    notcut=~np.isin(keys,list(allcut))
    a,b=divmod(keys,N)
    need(np.all(comp[a]==comp[b]) and np.all(hits>=2) and np.all((flags==0)|(flags==1)),'graph identity')
    detail=[]
    for e in sorted(big):
        i,j=divmod(e,N)
        L,H=big[e]
        h=np.searchsorted(keys,e)
        need(keys[h]==e and L+H==np.count_nonzero(comp==comp[i]) and min(L,H)>=8,'cut size')
        sub=notcut&(hits==hits[h])
        near=sub&((a==i)|(a==j)|(b==i)|(b==j))
        r=dict(i=i+1,j=j+1,side_i=L,side_j=H,small=min(L,H),aa=int(flags[h]),hits=int(hits[h]))
        for q,mask in [('exact',sub),('endpoint',near)]:
            r[q]=int(mask.sum());r[q+'_aa']=int(flags[mask].sum())
        detail.append((e,r))
    return dict(keys=keys,allcut=allcut,big=big,rows=detail,aa=int(flags.sum()),
                nonbridge=notcut.sum(),nonbridge_aa=int(flags[notcut].sum()))
def classify(frames,t,e,m):
    if t<0 or t>=len(frames):return 'outside'
    f=frames[t]
    if min(f['big'].get(e,(0,0)))>=m:return 'qualified'
    if e in f['allcut']:return 'smaller_bridge'
    h=np.searchsorted(f['keys'],e)
    if h<len(f['keys']) and f['keys'][h]==e:return 'nonbridge'
    return 'absent'
def summarize(arm,m,frames):
    detail=[];by_time=[]
    for t,f in enumerate(frames):
        local=[]
        for e,row in f['rows']:
            if row['small']<m:continue
            local.append(dict(arm=arm,minimum=m,t_ps=T[t],**row,prev=classify(frames,t-1,e,m),next=classify(frames,t+1,e,m)))
        by_time.append(dict(arm=arm,minimum=m,t_ps=T[t],edges=len(f['keys']),aa=f['aa'],
                       nonbridge=f['nonbridge'],nonbridge_aa=f['nonbridge_aa'],
                       all_bridges=len(f['allcut']),qualified=len(local),qualified_aa=sum(x['aa'] for x in local)))
        detail+=local
    include=[r for r in by_time if r['qualified']]
    d=dict(arm=arm,minimum=m,bridges=len(detail),aa=sum(x['aa'] for x in detail),
           frames=len(include),pairs=len({(x['i'],x['j']) for x in detail}))
    d['aa_pct']=ratio(d['aa'],d['bridges']) if d['frames']>1 else 'NA'
    for q in ('edges','aa','nonbridge','nonbridge_aa'):
        d['same_'+q]=sum(x[q] for x in include)
    d['same_pct']=ratio(d['same_aa'],d['same_edges'])
    d['same_nonbridge_pct']=ratio(d['same_nonbridge_aa'],d['same_nonbridge'])
    for q in ('exact','endpoint'):
        ok=[x for x in detail if x[q]]
        d[q+'_supported']=len(ok)
        d[q+'_aa']=sum(x['aa'] for x in ok)
        d[q+'_frames']=len({x['t_ps'] for x in ok})
        d[q+'_control_sum']=sum(x[q] for x in ok)
        if d[q+'_frames']>1:
            d[q+'_bridge_pct']=ratio(d[q+'_aa'],len(ok))
            d[q+'_control_pct']=100*mean(x[q+'_aa']/x[q] for x in ok)
            d[q+'_diff_pp']=d[q+'_bridge_pct']-d[q+'_control_pct']
        else:
            for key in ('bridge_pct','control_pct','diff_pp'):d[q+'_'+key]='NA'
    flow=[]
    for kind in ('all',1,0):
        sub=[x for x in detail if kind=='all' or x['aa']==kind]
        r=dict(arm=arm,minimum=m,aa_current=kind,records=len(sub))
        for q in ('prev','next'):
            for status in ('qualified','smaller_bridge','nonbridge','absent','outside'):
                r[q+'_'+status]=sum(x[q]==status for x in sub)
            need(sum(v for k,v in r.items() if k.startswith(q+'_'))==len(sub),'flow')
            r[q+'_observed']=len(sub)-r[q+'_outside']
        r['new_to_threshold']=r['prev_observed']-r['prev_qualified']
        flow.append(r)
    need(flow[0]['prev_qualified']==flow[0]['next_qualified'],'transition conservation')
    return d,detail,by_time,flow
def run(rec):
    arm=rec['arm'];p=CORE/(arm+'.npz')
    need(sha(p)==rec['digest'],'core identity')
    with np.load(p) as z:
        need(np.array_equal(z['time_ps'],T),'time')
        idx,a,b,flags=z['edge'].astype('i4').T;hits=z['hits'];comp=z['comp']
    need(len(hits)==len(idx) and np.all(np.diff(idx)>=0) and np.array_equal(np.unique(idx),np.arange(300)),'times')
    keys=a*N+b
    f=[]
    ptr=np.searchsorted(idx,np.arange(301))
    for t,(s,u) in enumerate(zip(ptr,ptr[1:])):
        f.append(frame(keys[s:u],flags[s:u],hits[s:u],comp[t]))
    return [summarize(arm,m,f) for m in (8,60)]
def test():
    e=np.array([(a,a+1) for a in range(15)]+[(20,21),(20,22),(21,22)])
    comp=np.arange(N);comp[:16]=0;comp[20:23]=20
    flags=np.ones(18,int);h=2*flags.copy();h[7]=4
    f=frame(e[:,0]*N+e[:,1],flags,h,comp)
    need(len(f['allcut'])==15 and f['big']=={7*N+8:(8,8)},'test chain')
    d,l,tt,fl=summarize('test',8,[f,f])
    need(d['bridges']==2 and d['exact_supported']==0 and fl[0]['next_qualified']==1,'repeat')
    d,l,tt,fl=summarize('test',60,[f,f])
    need(not l and d['aa_pct']=='NA' and d['same_pct']=='NA','NA')
if __name__=='__main__':
    test()
    start=now()
    files=[P/'PROTOCOL.md',P/'bridge_check/match.py',P/'P0d1/replay.py',CORE/'checks.json',D.parent/'measure.py',Path(__file__)]
    pins={str(p.relative_to(P)):sha(p) for p in files}
    rec=js(CORE/'checks.json')
    need(sha(D.parent/'measure.py')==rec['measurer'],'measurer')
    need(len(rec['sources'])==len(set(q['arm'] for q in rec['sources']))==24,'24 arms')
    out=[[] for _ in range(4)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for results in pool.map(run,rec['sources']):
            for d,l,t,flow in results:
                out[0].append(d);out[1]+=l;out[2]+=t;out[3]+=flow
    need(len(out[2])==24*300*2 and len(out[3])==24*2*3,'coverage')
    names=['arms.tsv','edges.tsv','frames.tsv','transitions.tsv']
    for fname,rows in zip(names,out):tab(fname,rows)
    summary=dict(started=start,end=now(),status='PASS',inputs=pins,frames=7200,
                 checked_by_deletion=sum(r['bridges'] for r in out[0] if r['minimum']==8),
                 outputs={name:sha(D/name) for name in names})
    with (D/'audit.json').open('x') as f:json.dump(summary,f,indent=2)
    print(summary)
