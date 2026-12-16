"""Local retrospective audit; see METHOD.md. Run: python3 -B recount.py (numpy, scipy)."""
from pathlib import Path
from collections import defaultdict
import hashlib, json, re
import numpy as np
from scipy.stats import t

OUT=Path(__file__).resolve().parent; PKG=OUT.parent; ROOT=PKG.parent
C=ROOT/'PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY'
R=PKG/'readout/READ_20261124'
NAMES=('E1','FOCAL2','PARTNER2','SAME','CROSS','E3','E4')
STRATA=('near','middle','far','beyond')
WINS={'main':(10000,299000),'main_shift300':(310000,599000)}
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def read(p): return json.loads(p.read_text())
def need(v,reason):
    if not v: raise ValueError(reason)
def category(m):
    rows=[(i,j) for i in range(2) for j in range(2) if m & (1 << (2*i+j))]
    if len(rows)==1: return 0
    if len(rows)>=3: return len(rows)+2
    if len(set(j for i,j in rows))==1: return 1
    if len(set(i for i,j in rows))==1: return 2
    return 3 if all(i==j for i,j in rows) else 4
LUT=np.array([-1]+[category(x) for x in range(1,16)])
def prop(counts):
    c=np.asarray(counts); need(c.sum()>0,'empty stratum')
    return c/c.sum()
def M(c): return float(sum(prop(c)[3:]))
def recount_array(path, rid, kind, registered, digest):
    need(sha(path)==digest,'array hash '+rid)
    with np.load(path,allow_pickle=False) as z:
        sp=z['species'].astype(str); tm=z['time_ps']; keys=z['residue_keys'].astype('int64'); offsets=z['residue_key_offsets'].astype('int64')
        if 'run_id' in z.files: need(str(z['run_id'])==rid,'run ID '+rid)
        geo=z['chemical_geometry'][:,:,0] if kind=='natural' else None
    need(list(sorted(sp))==['WDF']*8+['WFD']*24 and np.all(np.diff(tm)==100),'species/time '+rid)
    need(len(offsets)==len(tm)+1 and offsets[0]==0 and offsets[-1]==len(keys) and min(np.diff(offsets))>=0,'offsets '+rid)
    # Each key is an unordered pair of site IDs, 0..63. Aggregate only heterotypic
    # edges, always with WFD as row, WDF as column, by (frame,WFD-ID,WDF-ID).
    frame=np.repeat(np.arange(len(tm)),np.diff(offsets)); a,b=np.divmod(keys,64)
    need(np.all((a>=0)&(a<b)&(b<64)&((a//2)!=(b//2))),'keys '+rid)
    use=sp[a//2]!=sp[b//2]; a,b,frame=a[use],b[use],frame[use]; swap=sp[a//2]=='WDF'
    x,y=np.where(swap,b,a),np.where(swap,a,b)
    group=(frame*32+x//2)*32+y//2; edge=(1 << (2*(x%2)+y%2)).astype('uint8')
    order=group.argsort(kind='stable'); group,edge=group[order],edge[order]; pos=np.r_[0, np.flatnonzero(np.diff(group))+1]
    g=group[pos]; frame=(g//32)//32; ix=(g//32)%32
    cats=LUT[np.bitwise_or.reduceat(edge,pos)]; d=geo[frame,ix].astype('float64') if geo is not None else None
    if d is not None: need(np.isfinite(d).all() and min(d)>=0,'ring distance '+rid)
    state=np.searchsorted([.60,.70,.95],d,side='right') if d is not None else None
    ans={}
    for win,(lo,hi) in WINS.items():
        use=(tm[frame]>=lo)&(tm[frame]<=hi)
        need(int(((tm>=lo)&(tm<=hi)).sum())==(hi-lo)//100+1,'window')
        cnt=np.bincount(cats[use],minlength=7); w=registered[win]; q=prop(cnt)
        need(int(cnt.sum())==w['D']['X>Y'] and abs(q[2]-q[1]-w['delta_prime'])<1e-14,rid+' totals')
        for j,name in enumerate(NAMES): need(abs(q[j]-w['q']['X>Y'][name])<1e-14,rid+' '+name)
        sets={'full':cnt.tolist()}
        if state is not None:
            for k,lab in enumerate(STRATA): sets[lab]=np.bincount(cats[use&(state==k)],minlength=7).tolist()
            need(np.array_equal(cnt,np.sum([sets[s] for s in STRATA],axis=0)),'stratum closure')
        ans[win]=sets
    return ans
def mu(v): return float(np.mean(v))
def rmse(v): return np.sqrt(np.mean(np.asarray(v)**2)).item()
def t_interval(v):
    v=np.asarray(v); h=t.ppf(.975,len(v)-1)*np.std(v,ddof=1)/np.sqrt(len(v));return [mu(v)-h,mu(v)+h]
def welch(x,y):
    a=np.var(x,ddof=1)/len(x);b=np.var(y,ddof=1)/len(y)
    df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1));h=t.ppf(.975,df)*np.sqrt(a+b)
    m=mu(x)-mu(y);return dict(difference=m,df=df,ci95=[m-h,m+h])
def compare(runs, historical):
    summary={}; counts=defaultdict(int)
    for config in ('AA-C','AA-F'):
        group={arm:sorted([r for r in runs.values() if r['config']==config and r['arm']==arm],key=lambda v:v['start']) for arm in ('natural','near','far')}
        starts=[r['start'] for r in group['natural']]; need(starts==['A1','A2','A3','B1','B2','B3'],'six starts')
        for arm in ('near','far'):
            need([r['start'] for r in group[arm]]==starts and [r['parent'] for r in group[arm]]==[r['rid'] for r in group['natural']],'parent mapping')
        for win in WINS:
            results=summary.setdefault(win,{}); cell=results[config]={}; nats={}
            for state in STRATA:
                nc=[r['windows'][win][state] for r in group['natural']]
                qs=np.mean([prop(c) for c in nc],axis=0); m=mu([M(c) for c in nc]); nats[state]=m
                vals=list(qs)+[m]
                hist=historical[(win,config,state)]
                need(all(f'{v:.4f}'==f'{u:.4f}' for v,u in zip(vals,hist,strict=True)),'historical table '+str((win,config,state)))
                counts['11_23_rounded_cells']+=len(vals)
            d={}
            for arm in ('near','far'):
                vals=[M(r['windows'][win]['full']) for r in group[arm]]; d[arm]=np.array(vals)
                cell[arm]=dict(observed=mu(vals),natural_layer=nats[arm],observed_minus_natural=mu(vals)-nats[arm])
            paired=d['near']-d['far']; pred=nats['near']-nats['far']
            cell.update(natural_response=pred,observed_response=mu(paired),paired=paired.tolist(),ci95=t_interval(paired),rmse_natural=rmse(paired-pred),rmse_zero=rmse(paired))
            if win!='main': cell['rmse_fixed_main']=rmse(paired-summary['main'][config]['natural_response'])
    for win,row in summary.items():
        row['F_minus_C']=welch(row['AA-F']['paired'],row['AA-C']['paired'])
        row['F_minus_C']['natural']=row['AA-F']['natural_response']-row['AA-C']['natural_response']
    return summary,dict(counts)
def archive_table(p):
    h={}
    for block in re.split(r'\n(?=\[(?:main|main_shift300) \| AA-[CF]\])',p.read_text().split('PART 2.')[0])[1:]:
        match=re.match(r'\[(\S+) \| (AA-[CF])\]',block)
        for lab,orig in zip(STRATA,('near <0.60','0.60-0.70','far 0.70-0.95','beyond >=0.95')):
            ln=next(s.strip() for s in block.splitlines() if s.strip().startswith(orig) and 'six-parent' not in s)
            fields=ln.split('|'); vals=list(map(float,fields[0].split(']')[-1].split()))+[float(fields[1].split()[0])]
            need(len(vals)==8,'historical row'); h[*match.groups(),lab]=vals
    need(len(h)==16,'historical table'); return h
def main():
    nat=C/'READ_C_AA/readout_AA/RESULTS.json'; bias=R/'direction/PER_RUN.json'
    na=C/'READ_C_AA/ROOT_REVIEW/ROOT_ACCEPTANCE_C_AA_20261119.json'; ba=R/'ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json'; old=PKG/'existing_data/composition_and_carry_planning_20261123.txt'
    need(sha(nat)==read(na)['verified_sources']['readout']['sha256'] and sha(bias)==read(ba)['result_sha256']['direction/PER_RUN.json'],'accepted outputs')
    need(sha(old)=='646be4fdceba6efcee87e1cf391bc0612f8ef376fe61264bc6f94c284deccd27','original archive')
    specs=[]
    n=read(nat)
    for r in n['runs']:
        i=r['identity'];rid=r['run_id']
        if i['composition']!='X24Y08': continue
        specs.append((rid,i['configuration'].replace('_','-'),'natural',i['batch']+i['packing'][-1],None,C/'AA_POSTREAD_20261119/collected_AA'/rid/'SCIENCE/SITE_FRAMES_100PS.npz',n['inputs'][rid]['gate']['sites_sha256'],r['windows']))
    for rid,r in read(bias)['runs'].items():
        specs.append((rid,r['configuration'],r['arm'],r['batch']+str(r['packing']),r['parent_run_id'],PKG/'production/DEPLOY/POSTREAD_COLLECTED_20261124/collected'/rid/'SCIENCE/SITE_FRAMES_100PS.npz',r['sites_sha256'],r['windows']))
    need(len(specs)==36 and len(set(s[0] for s in specs))==36,'planned runs'); runs={}
    for rid,c,a,start,parent,path,dig,w in specs:
        v=recount_array(path,rid,a,w,dig)
        runs[rid]=dict(rid=rid,config=c,arm=a,start=start,parent=parent,file=str(path.relative_to(ROOT)),sha256=dig,windows=v)
    summary,checks=compare(runs,archive_table(old))
    checks.update(arrays=36,accepted_run_windows=72,seven_class_fractions=504)
    files=[nat,bias,na,ba,old,OUT/'METHOD.md',Path(__file__).resolve()]
    out=dict(class_order=NAMES,source_sha256={str(p.relative_to(ROOT)):sha(p) for p in files},checks=checks,summary=summary,runs=runs)
    payload=json.dumps(out,indent=2,allow_nan=False)+'\n'; dest=OUT/'RECOUNT.json'; tmp=OUT/'RECOUNT.tmp'; tmp.write_text(payload); tmp.replace(dest)
    print(json.dumps({'checks':checks,'summary':summary},indent=2))
if __name__=='__main__': main()
