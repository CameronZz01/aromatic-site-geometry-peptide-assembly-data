"""Postprocess local per-opportunity histories. No independence assumption for events."""
from trace import *
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import scipy, MDAnalysis
def mean(v):
    return float(np.mean(v)) if len(v) else 'NA'
def frac(n,d):
    return n/d if d else 'NA'
def value(rows,key):
    return [float(r[key]) for r in rows]
def count(rows,key,val):
    return sum(str(r[key])==str(val) for r in rows)
def raw(r):
    return {**r,'n_small':min(int(r['na']),int(r['nb'])),'n_large':max(int(r['na']),int(r['nb']))}
def overlaps(rows,labels):
    """Axis-aligned support diagnostic; not a joint density or matching."""
    xs,ys=[[r for r in rows if r['status']==z] for z in labels]
    out=dict(x=labels[0],y=labels[1],nx=len(xs),ny=len(ys))
    valid=bool(xs and ys)
    inside=lambda group:np.ones(len(group),bool)
    flags={k:inside(g) for k,g in [('x',xs),('y',ys)]}
    for key in ['d_nm','n_small','n_large']:
        l,r='NA','NA'
        if valid:
            xx,yy=value(xs,key),value(ys,key)
            l=max(min(xx),min(yy));r=min(max(xx),max(yy))
            for axis,data in [('x',np.array(xx)),('y',np.array(yy))]:
                flags[axis]&=(data>=l)&(data<=r)
            if l>r:l=r='empty'
        out[key+'_lower']=l
        out[key+'_upper']=r
    for axis,m in flags.items():
        out[f'n{axis}_joint_box']=int(m.sum()) if valid else 'NA'
    return out
def event_summary(rows,dist):
    rr=count(rows,'status','has_RR');na=count(rows,'status','no_RR');off=count(rows,'status','none')
    on=rr+na
    check(on+off==len(rows),'three outcomes')
    onset=[r for r in rows if r['status']!='none']
    one=count(rows,'layout','single')
    common=count(rows,'layout','shared')
    separate=count(rows,'layout','disjoint')
    check(one+common+separate==on,'onset')
    end=count(onset,'any_5',1)
    five=count(onset,'all_1to5',1)
    has_two=count(onset,'disjoint_1to5',1)
    out=dict(near=len(rows),near_frames=len(set(r['frame'] for r in rows)),none=off,
             no_RR=na,has_RR=rr,on=on,on_fraction=frac(on,len(rows)),RR_on_fraction=frac(rr,on),
             single=one,multiple_shared=common,multiple_disjoint=separate,
             any_5=end,any_5_fraction=frac(end,on),all_1to5=five,all_1to5_fraction=frac(five,on),
             disjoint_1to5=has_two,disjoint_1to5_fraction=frac(has_two,on))
    for status in OUTCOMES[:2]:
        sel=[r for r in rows if r['status']==status and r['layout']=='single']
        out[status+'_single']=len(sel)
        vals=[count(sel,'single_end5',k) for k in ['original','other','absent']]
        check(sum(vals)==len(sel),'single outcome')
        for k,n in zip(['original','other','absent'],vals):
            out[status+'_single_'+k]=n
    return out
def entry(r,dist):
    return r['early']=='entry1' or (dist==.8 and r['early']=='entry08')
def waters_summary(rows,dist):
    early=[r for r in rows if entry(r,dist)]
    lost_t=count(rows,'early','no_earlier')
    changed=count(rows,'early','members_changed')
    already=count(rows,'early','already')+(count(rows,'early','entry08') if dist==1 else 0)
    check(lost_t+changed+already+len(early)==len(rows),'entry screening')
    out=dict(n=len(rows),frames=len(set(r['frame'] for r in rows)),
             no_history=lost_t,members_changed=changed,already_inside=already,n_entry=len(early))
    for key in ['n_small','n_large','d_nm']:
        v=value(rows,key)
        out[key+'_lo']=min(v,default='NA');out[key+'_hi']=max(v,default='NA')
        out[key+'_mean']=mean(v)
    for key in ['local_W','background_W','local_N','background_N']:
        out[key]=mean(value(rows,key))
        out['u_'+key]=mean(value(early,'u_'+key))
        out['t_entry_'+key]=mean(value(early,key))
    return out
def compare(rows,dist):
    out={}
    for group in OUTCOMES:
        z=[r for r in rows if r['status']==group]
        out[group+'_n']=len(z)
        out[group+'_n_entry']=sum(entry(r,dist) for r in z)
    for key in ['local_W','background_W','u_local_W','u_background_W']:
        a,b=([r for r in rows if r['status']==k and (not key.startswith('u_') or entry(r,dist))]
              for k in OUTCOMES[:2])
        out[key+'_RR_minus_noRR']=mean(value(a,key))-mean(value(b,key)) if a and b else 'NA'
    return out
def index(arms):
    inp={};allrows={};allcounts={};times=[]
    checks=json.loads((D.parent/'core/checks.json').read_text())
    registered={z['arm']:z for z in checks['sources']}
    check(len(registered)==len(arms)==24,'registered graphs')
    for arm in arms:
        rec=D/(arm+'.json')
        d=json.loads(rec.read_text())
        times.append(d['beg'])
        check(d['arm']==arm and all(sha(P/p)==v for p,v in d['inputs'].items()),'input identity')
        check(d['trajectory']==registered[arm]['source'] and
              registered[arm]['digest']==sha(D.parent/'core'/(arm+'.npz')),'source graph')
        check(all(sha(D/p)==v for p,v in d['results'].items()),'outputs')
        inp[rec.name]=sha(rec)
        allrows[arm]=[raw(r) for r in readtsv(D/(arm+'.tsv'))]
        allcounts[arm]=readtsv(D/(arm+'.counts.tsv'))
        rows=allrows[arm]
        check(len(rows)==len({(r['frame'],r['ca'],r['cb']) for r in rows}),'one record per opportunity')
        check(len(allcounts[arm])==60,'all scheduled opportunities')
        for r in rows:
            check(r['arm']==arm and r['n_small']>=8 and float(r['d_nm'])<=1 and
                  int(r['frame']) in range(0,300,10) and int(r['ca'])<int(r['cb']),'range')
            check((r['status']=='none')==(int(r['n_edges'])==0) and
                  (r['status']=='has_RR')==(int(r['n_RR'])>0),'composition')
            check(r['layout']!='single' or r['cross_0']==r['i']+':'+r['j'],'edge')
            check((r['any_5']=='NA' if int(r['n_edges'])==0 else
                   int(r['any_5'])==int(r['cross_5']!='-')),'history')
    return allrows,allcounts,inp,min(times)
def collect():
    arms=[r['arm'] for r in audit()]
    data,counts,inputs,first=index(arms)
    deltas=[];stats=[];support=[];pool=[];water=[]
    for scope,(minimum,dist) in SCOPES.items():
        subset={a:[r for r in data[a] if r['n_small']>=minimum and float(r['d_nm'])<=dist] for a in arms}
        for tag in arms+['pooled_'+k for k in ['k5_F','k5_N','k25_F','k25_N']]+['pooled_all']:
            chosen=[tag] if tag in arms else [a for a in arms if tag=='pooled_all' or a.endswith(tag[7:])]
            check(len(chosen) in (1,6,24),'level')
            rows=[r for a in chosen for r in subset[a]]
            total=sum(int(z['total']) for a in chosen for z in counts[a] if int(z['minimum'])==minimum)
            check(len(rows)<=total,'all opportunities')
            ident=dict(scope=scope,arm=tag)
            stat=event_summary(rows,dist)
            stat['near_frames']=len(set((r['arm'],r['frame']) for r in rows))
            s=dict(**ident,total_component_pairs=total,**stat)
            (stats if tag in arms else pool).append(s)
            for g in OUTCOMES+['all']:
                group=[r for r in rows if g=='all' or r['status']==g]
                val=waters_summary(group,dist)
                val['frames']=len(set((r['arm'],r['frame']) for r in group))
                water.append(dict(**ident,outcome=g,**val))
            for pair in itertools.combinations(OUTCOMES,2):
                support.append(dict(**ident,**overlaps(rows,pair)))
            if tag in arms:deltas.append(dict(**ident,**compare(rows,dist)))
    by_setting=[]
    for scope in SCOPES:
        for setting in ['k5_F','k5_N','k25_F','k25_N']:
            r=[v for v in deltas if v['scope']==scope and v['arm'].endswith(setting)]
            check(len(r)==6,'six starts')
            for key in [k for k in r[0] if k.endswith('_RR_minus_noRR')]:
                arr=[row[key] for row in r if row[key]!='NA']
                by_setting.append(dict(scope=scope,setting=setting,metric=key,
                                  starts=len(arr),positive=sum(x>0 for x in arr),
                                  mean_only_all6=mean(arr) if len(arr)==6 else 'NA'))
    tabs={'arm.tsv':stats,'pool_counts.tsv':pool,'W_at_encounter.tsv':water,'marginal_support.tsv':support,
          'within_arm.tsv':deltas,'complete_support.tsv':by_setting}
    for filename,rows in tabs.items():write(D/filename,rows)
    with (D/'index.json').open('x') as f:json.dump(dict(first=first,finish=stamp(),inputs=inputs,
        code_sha256=sha(Path(__file__)),outputs={k:sha(D/k) for k in tabs},packages={
        'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'mdanalysis':MDAnalysis.__version__},
        units='descriptive opportunities only; W is a fraction; n per setting = six paired packings.'),f,indent=2)
if __name__=='__main__':
    if sys.argv[1]=='--run':
        with ProcessPoolExecutor(max_workers=3) as pool:list(pool.map(run,[z['arm'] for z in audit()]))
        collect()
    elif sys.argv[1]=='--collect':collect()
    elif sys.argv[1]=='--test':
        selftest()
        z=[dict(frame=0,n_small=15,n_large=30,status='has_RR',d_nm=.65,layout='single',early='already',
                     local_W=0,background_W=1,local_N=0,background_N=1,any_5=1,all_1to5=0,disjoint_1to5=0,
                     single_end5='original')]
        check(event_summary(z,.8)['has_RR_single_original']==1,'onsets')
        check(waters_summary(z,.8)['u_local_W']=='NA','unavailable')
        check(event_summary([],.8)['RR_on_fraction']=='NA' and compare([],.8)['local_W_RR_minus_noRR']=='NA','no rows')
        check(overlaps(z,OUTCOMES[:2])['nx_joint_box']=='NA','overlap NA')
        z.append(dict(**(z[0]|dict(status='no_RR',d_nm=.72))))
        check(overlaps(z,OUTCOMES[:2])['nx_joint_box']==0,'empty')
        print('summaries passed')
