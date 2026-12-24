"""Compare frozen arm, packing and all-stratum table arithmetic; primary tables in percentage units."""
from reduce_ind import *
TOP=BASE.parent
modes=dict(nearest='index',patch='neighborhood',groups='group')
cats=dict(both='both',one='one',neither='bypass',unlinked='none')
windows=dict(initial='t0',early='first',late='later',full='all')
def metric(t):
    if t=='direct':return 'direct'
    s,*c=t.split('_')
    if len(c)==1:return modes[s]+'_water_'+windows[c[0]]
    return '_'.join([modes[s],{'first':'first','frame':'occ'}[c[0]],cats[c[1]]])
def scope(s):
    return 'k'+s if s[0].isdigit() else s
def get(d,x):return 1-d['index_occ_none'] if x=='direct' else d[x]
maxerr={}
def checkval(name,r,expected):
    err=max(abs(float(r[f])-v*100) for f,v in expected.items())
    need(err<1e-10,(name,r,expected))
    maxerr[name]=max(maxerr.get(name,0),err)
def run():
    rec,arms,nums=collect()
    tabs={p:table(TOP/(p+'.tsv')) for p in ('keys','first','water','paired','per_packing','summary')}
    want=dict(keys=24,first=4,water=3,paired=1392,per_packing=1566,summary=261)
    need({p:len(t) for p,t in tabs.items()}==want,'table sizes')
    start=read(BASE/'initial.tsv')
    for r in tabs['keys']:
        n=r['mother']+'_v1_to25'
        a=start[n]
        near=[[int(a['trr_'+k])] for k in 'ij']
        patch=[list(map(int,a['trr_'+k].split(','))) for k in 'AB']
        need(json.loads(r['nearest'])==near and json.loads(r['patch'])==patch and float(r['d_nm'])==float(a['trr_d']),n)
        need([int(r[k]) for k in ('na','nb')]==list(map(len,patch)) and [int(r[k]) for k in 'AB']==[rec[n]['na'],rec[n]['nb']],n)
    for r in tabs['first']:
        s=modes[r['mode']]
        aa=[n for n,v in rec.items() if v['target']==int(r['target'])]
        for k,c in cats.items():
            need(sum(nums[n][s+'_first_'+c] for n in aa)==int(r[k]),(r,k))
        checkval('first',r,dict(direct=fmean(get(nums[n],'direct') for n in aa),**{k:fmean(nums[n][s+'_occ_'+c] for n in aa) for k,c in zip(('through','touch','bypass'),('both','one','bypass'))}))
    packed=defaultdict(list)
    for r in tabs['paired']:
        s=r['mother']+'_v'+r['velocity']+'_to'
        x=metric(r['metric'])
        a,b=[get(nums[s+k],x) for k in ('5','25')]
        checkval('paired',r,dict(k5=a,k25=b,delta=a-b))
        v=rec[s+'5']
        need((r['packing'],r['source'],r['band'])==(v['start'],str(v['source']),v['band']),r)
        for lab in ('all',r['source'],r['band'],r['source']+'_'+r['band']):
            packed[lab,x,r['packing'][1:]].append((a,b,a-b))
    need(len(packed)==1566,'packing keys')
    agg=defaultdict(list)
    for r in tabs['per_packing']:
        lab,x,j=r['scope'],metric(r['metric']),r['packing']
        obs=packed[lab,x,j]
        need(len(obs)==(8 if lab=='all' else 2 if '_' in lab else 4),r)
        expect=dict(zip(('k5','k25','delta'),map(fmean,zip(*obs))))
        checkval('per_packing',r,expect)
        agg[lab,x].append(expect)
    for r in tabs['summary']+tabs['water']:
        lab,x=(r['scope'],metric(r['metric'])) if 'scope' in r else ('all',metric(r['mode']+'_full'))
        obs=agg[lab,x]
        need(len(obs)==6,r)
        expect={k:fmean(d[k] for d in obs) for k in ('k5','k25','delta')}
        half=t.ppf(.975,5)*stdev(d['delta'] for d in obs)/sqrt(6)
        expect.update(low=expect['delta']-half,high=expect['delta']+half)
        checkval('summary' if 'scope' in r else 'water',r,expect)
        if 'negative' in r:need(int(r['negative'])==sum(d['delta'] < -1e-14 for d in obs),(r,obs))
    report=dict(status='pass',counts=want,max_abs_err_pp=maxerr,
        main={p:sha(TOP/p) for p in ['reduce.py',*(name+'.tsv' for name in tabs)]},
        bindings={p:sha(BASE/p) for p in ['compare_tables.py','comparison.json']})
    write(BASE/'tables.json',report)
    print(maxerr)
if __name__=='__main__':run()
