"""Static and local receipt bindings for the WFD same-mother readout."""
from pathlib import Path
from datetime import datetime, timezone
from itertools import product
import csv, hashlib, json, os, re
for key in "VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS".split():
    os.environ[key]="1"
import numpy as np

D=Path(__file__).resolve().parent
P=D.parents[1]
RAW=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-004'
TECH=P/'validation/short.json'
CELL=P.parent/'paper2_P2_WFD_20261218/science/audit/cell.cpp'
GMX=Path('/opt/homebrew/bin/gmx')
PINS={
    P/'PLAN.md':'50535382a5a0a668e7f8e561b14bb71e371a40ec0c2ab29527e4c49b6922e66f',
    P/'branches/manifest.json':'28e0cfaefe83e18309b34a4998ea32435bbbe59b41be51bb984b44174a31f3aa',
    P/'branches/selected.tsv':'5c188c82d69f9fc829e70d477762de4964d3001422f72a5bbff9432297557862',
    P/'branches/AMENDMENT.md':'779665bfeee68b49fc6bb96d05a9840b3e37441e6d21f4f450ff09e64189d657',
    P/'short/manifest.json':'c636de6d6dbadec5c4c2c7aafee5deb680bc02f1bd7d367de33efddb025303d1',
    P/'westc.json':'4d278d63c5fcfddce8901d1aa2e4f98f7da98265831c4179ef780959d99e5e83',
    P/'weste.json':'9347aee09c520f6cce21bdd460f13b018fdab4b505898713c64222eeec2973cc',
    P/'westc.preflight.json':'aed59037a7d9329f0e00b07c0b6af0916bddaa18f1ff595ad780da04a39520c2',
    P/'weste.preflight.json':'a9dfed0406f20a3508ad1e12ce820f780ce9446d2069c50baec7981da4cc6a6f',
    CELL:'abb1b01622893319402e119e9a5a832b1696db57b6d37fe2ac71d69342216bc0',
}
SOURCES=('SCOPE.md','branch.cpp','inputs.py','extract.py','reduce.py')
def need(ok,msg):
    if not ok:raise ValueError(str(msg))
def sha(p):
    with p.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def js(p):return json.loads(p.read_text())
def stamp():return datetime.now(timezone.utc).isoformat()
def write(p,x):
    with p.open('x') as fp:json.dump(x,fp,indent=2,allow_nan=False,ensure_ascii=False)
def table(p):
    with p.open() as fp:return list(csv.DictReader(fp,delimiter='\t'))
def tsv(p,rows):
    rows=iter(rows)
    first=next(rows)
    with p.open('x',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(first),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerow(first);w.writerows(rows)
def pins():
    return {str(f.relative_to(P.parent)):sha(f) for f in [*PINS,TECH,*(D/f for f in SOURCES)]}
def static():
    for file,h in PINS.items():need(sha(file)==h,file)
    mothers=js(P/'branches/manifest.json')
    rows={r['arm']:r for r in table(P/'branches/selected.tsv')}
    jobs=js(P/'short/manifest.json')
    wanted={f's{i}_k{k}_{z}' for i,k,z in product(range(1,7),(5,25),'NF')}
    need(set(mothers)==set(rows)==wanted,'mother names')
    need(set(jobs)=={f'{a}_v{v}_to{k}' for a,v,k in product(wanted,(1,2),(5,25))},'arm grid')
    for arm,m in mothers.items():
        a,b=m['a'],m['b']; row=rows[arm]
        need(not(set(a)&set(b)) and a==sorted(set(a)) and b==sorted(set(b))
             and min(a+b)>=0 and max(a+b)<600 and len(a)>=len(b)>=60,arm)
        h=hashlib.sha256(b';'.join(np.array(x,dtype='<i4').tobytes() for x in (a,b))).hexdigest()
        need(h==row['xtc_members_sha']==row['trr_members_sha'] and m['ps']==int(row['t_ps'])
             and m['ps'] in range(50500,324501,1000) and max(m['trr_min_nm'],m['xtc_min_nm'])<=.8,arm)
    hosts={}; compiled={}
    for host in ('westc','weste'):
        q=P/(host+'.json'); queue=js(q); pre=js(P/(host+'.preflight.json'))
        need(pre['source']==sha(q) and queue['host']==host and queue['plan']==PINS[P/'PLAN.md'],host)
        for task,j in queue['jobs'].items():
            if not task.startswith('short/'):continue
            name=task.split('/')[1]
            need(name not in hosts and jobs[name]==j,name)
            hosts[name]=host
            compiled[name]=pre['compiled'][task]
    need(set(hosts)==set(jobs),'hosts')
    records={}
    for name,j in jobs.items():
        a=j['arm'];m=mothers[a];k=j['k'];v=int(name.split('_v')[1][0])
        c=compiled[name]; n=j['n']
        need(name==f'{a}_v{v}_to{k}' and m['ps']==j['ps'] and m['sha256']==j['hashes']['system.gro']
             and n==m['n']==c['n'] and c['k']==k and c['steps']==j['steps']==1250000
             and j['dt']==.02 and j['r0']=={'N':.80,'F':.95}[a[-1]],name)
        folder=P/'short'/name
        for f in ('topol.top','index.ndx'):
            need(sha(folder/f)==j['hashes'][f],name+f)
        mols=(folder/'topol.top').read_text().split('[ molecules ]')[-1].split()
        need(mols==['PEP_0','600','W',str(n-9846),'NA','1323','CL','723'],name+' order')
        idx=(folder/'index.ndx').read_text().split('[ Physical ]')[1].split('[')[0]
        need(np.array_equal(np.fromstring(idx,dtype=int,sep=' '),np.arange(1,7801).reshape(600,13)[:,:12].ravel()),name+' physical')
        mate=f'{a}_v{v}_to{30-k}'
        need(all(compiled[mate][x]==c[x] for x in ('x','v')) and hosts[mate]==hosts[name]
             and all(j[x]==jobs[mate][x] for x in ('seed','ld','arm','ps','r0')),name+' pairing')
        records[name]=dict(name=name,host=hosts[name],start=a[:2],source=int(a.split('_')[1][1:]),band=a[-1],
            mother=a,ps=m['ps'],v=v,seed=j['seed'],target=k,n=n,na=len(m['a']),nb=len(m['b']),
            tpr=c['tpr'],a=m['a'],b=m['b'])
    need(len({r['seed'] for r in records.values()})==len({c['v'] for c in compiled.values()})==48 and
         len({c['x'] for c in compiled.values()})==24,'x/v identities')
    return records

def attach(records):
    receipt=js(TECH)
    need(receipt['status']=='passed','technical validation not passed')
    for name,r in records.items():
        rel=Path(r['host'])/'short'/name
        r['files']={f:receipt['files'][str(rel/f)] for f in ('md.xtc','md.trr','md.edr','md.tpr')}
        need(r['files']['md.tpr']==r['tpr'] and all(re.fullmatch('[0-9a-f]{64}',v) for v in r['files'].values()),name)
    return records
if __name__=='__main__':print('static input identities',len(static()))
