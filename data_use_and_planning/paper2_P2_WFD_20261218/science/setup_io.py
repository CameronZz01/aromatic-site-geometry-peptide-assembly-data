"""P2a: input release and fixed four-arm grid, no fitting or remote access."""
import os,sys,json,csv,hashlib,datetime as dt
from pathlib import Path
for v in 'OMP_NUM_THREADS VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS'.split():os.environ[v]='1'
D=Path(__file__).resolve().parent
P=D.parent
V=P/'validation'
R=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-001'
def now():return dt.datetime.now(dt.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def need(cond,what):
 if not cond:raise ValueError(what)
def js(f):return json.loads(f.read_text())
def read(f):
 with f.open() as fp:return list(csv.DictReader(fp,delimiter='\t'))
def write(f,rows):
 with f.open('x') as fp:
  w=csv.DictWriter(fp,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
def record(f,data):
 with f.open('x') as fp:json.dump(data,fp,indent=2,ensure_ascii=False,allow_nan=False)
pins={'validation/receipt.json':'01e665130f3616d5bec39d0fa3266b8c2fd479d68e7b2f7808368a3a535cedff',
 'P2A_AUX_PREREAD.md':'df5a7ca41ba3bb7255b0d82dc92131ed46fd0503ba49bbe6e56908cf506ceb79',
 'PROTOCOL.md':'1d07c7d08ebf99719b3ee3f1837af3c098ef5a9971887818318c86f010015977',
 'TRR_ADDENDUM.md':'d834561e58b95efb5dfad85c1385d4d6700f5ef29ef59ed19cfac068062ecf75',
 'surface/paired_k5_minus_k25.tsv':'93908e66417ca2949f11dcda7e5497340b25f6cc6f799b37bc2150485aed452c',
 'P0d2/support.tsv':'271518a098cc353a5869bf0103f8f8b76c61d432ee130dfce6aaf304949fe18f',
 '../paper2_P1_science_readout_20261218/results/contrasts.tsv':'539befa5bc799f12c24d989d1f6eea02da93e01f615b5fcf94ec397f3ee2b9fa'}
for k,h in pins.items():need(sha(P/k)==h,k)
receipt=js(V/'receipt.json')
need(receipt['technical']==receipt['geometry']=='PASS','acceptance')
arms={z['arm']:z for z in read(V/'arms.tsv')}
def path(a):return R/arms[a]['node']/'trr'/a
need(set(arms)=={f's{i}_k{k}_{b}'for i in range(1,7)for k in(5,25)for b in 'NF'},'grid')
if __name__=='__main__':
 from concurrent.futures import ThreadPoolExecutor
 for k,h in receipt['sha256'].items():need(sha(P/k)==h,k)
 def prove(a):
  d=path(a)
  tech=js(V/'thermo'/(a+'.json'))
  for name,field in (('md.xtc','traj_sha'),('md.trr','trr_sha'),('md.tpr',None)):
   h=sha(d/name)
   need(h==tech['sha256'][name] and (not field or h==arms[a][field]),a)
  return a
 with ThreadPoolExecutor(3) as pool:checked=list(pool.map(prove,arms))
 record(D/'preflight.json',dict(checked=checked,pins=pins,at=now(),run='WFD-B-261219-001',previous='Only geometry and technical outputs available on this line; other lines unknown; supplement treated as exploratory. Never pool pilots, P1 or frames.'))
 print(now(),len(checked),'verified')
