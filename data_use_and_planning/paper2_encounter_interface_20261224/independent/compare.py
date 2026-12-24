"""Run only after both sets of independent outputs have been saved."""
from bind import *
from reduce_ind import read
from collections import defaultdict
TOP=BASE.parent
def run():
    records=bound()
    meta=js(TOP/'meta.json')
    need(meta==dict(scope=sha(TOP/'SCOPE.md'),checks=sha(D/'core/checks.json'),code=sha(TOP/'interface.py'),raw=sha(TOP/'raw.json')),'main hashes')
    sys.path.insert(0,str(TOP))
    from interface import classify
    main=js(TOP/'raw.json')
    initial=read(BASE/'initial.tsv')
    arms=read(BASE/'arms.tsv')
    frames=defaultdict(dict);water=defaultdict(dict)
    for r in table(BASE/'frames.tsv'):
        frames[r['name']][int(r['ps'])]=(int(r['n_edges']),int(r['index']),int(r['neighborhood']))
    for r in table(BASE/'water.tsv'):
        water[r['name']][int(r['ps'])]=[(float(r[s+'_a'])+float(r[s+'_b']))/2 for s in ('index','neighborhood','group')]
    names={a['arm'] for m in main for a in m['arms']}
    need(len(main)==len({m['mother'] for m in main})==24 and all(len(m['arms'])==4 for m in main),'main dimensions')
    need(names==set(records)==set(initial)==set(arms)==set(frames)==set(water),'name grid')
    audit=[]
    for m in main:
        for a in m['arms']:
            name=a['arm']
            rec=records[name]; z=initial[name]; arm=arms[name]
            need(a['mother']==m['mother']==rec['mother'] and rec['na']==m['A'] and rec['nb']==m['B'],name)
            for k,v in (('packing','start'),('source','source'),('target','target'),('band','band'),('velocity','v')):
                need(a[k]==rec[v],(name,k))
            d,_=args(rec)
            with TRRFile(str(d/'md.trr'),'r') as tp:
                f=tp.read(); b=check(f,rec['n'],0)
                need(hashlib.sha256(f.x.tobytes()+b.tobytes()).hexdigest()==m['reference'],name)
            errors=[]
            for fmt,key in (('trr','full'),('xtc','xtc')):
                q=m[key]
                errors.append(abs(float(z[fmt+'_d'])-q['distance']))
                need(errors[-1]<1e-12 and [int(z[fmt+'_'+j]) for j in 'pq']==q['beads'],(name,fmt))
                need([[int(z[fmt+'_'+j])] for j in 'ij']==q['nearest'],(name,fmt))
                need([list(map(int,z[fmt+'_'+j].split(','))) for j in 'AB']==q['patch'],(name,fmt))
            need(len(water[name])==len(a['water'])==51,name)
            w=np.array([water[name][t] for t in range(0,25001,500)])
            werr=np.abs(w-np.array(a['water'])).max(axis=0)
            need(werr.max()<1e-12,(name,'water',werr))
            prev=D/'core'/(name+'.npz')
            need(sha(prev)==rec['checked']['digest'],name)
            with np.load(prev,allow_pickle=False) as old:
                edge=old['edge'];off=old['offset']
            all_f=np.array([frames[name][t] for t in range(20,25001,20)])
            need(len(frames[name])==1250 and np.array_equal(np.diff(off)[1:],all_f[:,0]),name)
            first=np.flatnonzero(all_f[:,0])
            ft=int(arm['first_ps']) if arm['first_ps'] else None
            need(ft==a['first_ps']==(int(20*(1+first[0])) if len(first) else None) and len(first)==a['direct'],name)
            for j,(s,t) in enumerate((('index','nearest'),('neighborhood','patch')),1):
                code=classify(edge,off,*m['full'][t])
                need(np.array_equal(code,3-all_f[:,j]),(name,s,'frames'))
                need(('unlinked','neither','one','both')[int(arm[s])]==a[t]['first'],(name,s,'first'))
                for u,v in (('none','unlinked'),('bypass','neither'),('one','one'),('both','both')):
                    need(int(arm[s+'_'+u])==a[t][v],(name,s,u))
            audit.append(dict(name=name,initial='match',trr_d_err_nm=errors[0],xtc_d_err_nm=errors[1],edge_total=len(edge),
                first='match',first_ps=arm['first_ps'],first_mult=len(arm['first_edges'].split(',')) if ft else 0,counts='match',
                compared_frames=len(all_f),labels_compared=2*len(all_f),water_samples=len(w),
                index_w_err=werr[0],neighborhood_w_err=werr[1],group_w_err=werr[2]))
    tsv(BASE/'comparison.tsv',audit)
    files='direct.cpp bind.py audit.py reduce_ind.py compare.py initial.tsv arms.tsv frames.tsv water.tsv arm_metrics.tsv totals.tsv summary.tsv comparison.tsv'.split()
    report=dict(status='pass',utc=stamp(),original_readout_sha=sha(D/'readout.json'),main=meta,
        files={p:sha(BASE/p) for p in files},mothers=len(main),arms=len(audit),xtc_samples_including_t0=len(audit)*1251,
        xtc_edges=sum(a['edge_total'] for a in audit),positive_frame_labels=sum(a['labels_compared'] for a in audit),
        water_samples=sum(a['water_samples'] for a in audit),water_values=3*sum(a['water_samples'] for a in audit),
        first_hits=sum(a['first_mult']>0 for a in audit),multi_first=sum(a['first_mult']>1 for a in audit),
        max_abs_errors={k:max(a[k] for a in audit) for k in ('trr_d_err_nm','xtc_d_err_nm','index_w_err','neighborhood_w_err','group_w_err')})
    write(BASE/'comparison.json',report)
    print(report['max_abs_errors'])
if __name__=='__main__':run()
