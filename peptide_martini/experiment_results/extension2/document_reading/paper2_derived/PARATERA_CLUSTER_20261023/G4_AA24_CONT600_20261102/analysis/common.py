"""Run list and time windows of the G4 atomistic runs extended from 300 to 600 ns."""
from pathlib import Path
import hashlib,importlib.util,json
import numpy as np
HERE=Path(__file__).resolve().parent
OLD_WINDOWS={'main':(10000.,300000.,True),'half_1':(10000.,155000.,False),'half_2':(155000.,300000.,True),
 'block_1':(10000.,82500.,False),'block_2':(82500.,155000.,False),'block_3':(155000.,227500.,False),'block_4':(227500.,300000.,True)}
WINDOWS={**OLD_WINDOWS,**{k+'_shift300':(lo+300000,hi+300000,inc)for k,(lo,hi,inc)in OLD_WINDOWS.items()},
 'new_segment':(300010.,600000.,True),'cumulative':(10000.,600000.,True)}
FRAME_COUNTS={k:int((hi-lo)/10)+int(inc)for k,(lo,hi,inc)in WINDOWS.items()}
def need(ok,why):
 if not ok:raise ValueError(why)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb')as f:
  for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
 return h.hexdigest()
def read(p):return json.loads(Path(p).read_text())
def save(p,v):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+'.tmp')
 q.write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n');q.replace(p)
def pin(p,s):need(sha(p)==s,'source_changed:'+str(p))
def load(name,p):
 spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def check_sources():
 lock=read(HERE/'SOURCE_LOCK.json')
 for name,r in lock['sources'].items():
  if name.endswith(('.py','.json','.md')):pin(HERE/'frozen'/name,r['sha256'])
 return lock
def source_row(rid):
 rows=[r for r in read(HERE/'frozen/SOURCE_AND_TARGETS.json')['rows']if r['run_id']==rid]
 need(len(rows)==1,'not_original_E10_24');return rows[0]
def select(times,w):
 lo,hi,inc=WINDOWS[w];return(times>=lo)&((times<=hi)if inc else(times<hi))
def full_grid(times):
 need(np.array_equal(np.asarray(times),np.arange(10000.,600001.,10.)),'full59001_original_identity_grid_required')
