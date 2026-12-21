"""Content-based readout checks, no change to the original acceptance or protocol."""
from setup_io import *
import re,statistics
log=P/'experiment_log/WFD/science_readout/WFD-B-261219-001.md'
def verify():
 r=js(D/'audit/reconciliation.json')
 need(r['status']=='PASS' and r['max_error']<1e-7,'independent comparison')
 for d,j,k in [(D,r,'pins'),(D/'water',js(D/'water/audit.json'),'sha256'),(P,js(D/'encounter/audit20.json'),'sha256')]:
  for path,h in j[k].items():need(sha(d/path)==h,path)
 need(js(D/'bridge/replay.json')['status']=='PASS' and js(D/'encounter/audit20.json')['disagreements']==0,'bridge/encounter')
 core=js(D/'core/checks.json')
 need(sha(D/'measure.py')==core['measurer'],'primary code')
 for row in core['sources']:need(sha(D/'core'/(row['arm']+'.npz'))==row['digest'],row['arm'])
 txt=log.read_text()
 for p in [log,D/'README.md']:
  for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):need((p.parent/link).exists(),link)
 for row in read(D/'levels.tsv'):
  vals=[str(row['k']),row['band'],format(float(row['d_nm_300']),'.4f'),format(float(row['phi30_300'])*100,'.2f')+'%']+[format(float(row[q])*100,'.2f') for q in ['O','G','W','C']]
  need('| '+' | '.join(vals)+' |' in txt,vals)
 for row in read(D/'contrasts.tsv'):
  if row['contrast']=='mean_D' and row['metric'] in ['O','G','W','C']:
   for z in ('mean','lo','hi'):need(format(abs(float(row[z])),'.2f') in txt,z)
 for row in read(D/'residual.tsv'):
  if row['divisor']=='4':
   for z in ('mean','bonf_lo','bonf_hi','delta'):need(format(abs(float(row[z])),'.2f') in txt,z+row['metric'])
 for row in read(D/'opportunity.tsv'):
  if row['minimum']=='8':
   vals=[row['k']+' / '+row['band'],format(int(row['pairs']),','),row['connected'],row['RR'],row['none'],format(float(row['RR_per1000']),'.2f'),format(float(row['nonRR_per1000']),'.2f')]
   need('| '+' | '.join(vals)+' |' in txt,vals)
 for row in read(D/'timeline.tsv'):
  m=[a for a in read(D/'blocks.tsv') if a['k']==row['k'] and a['band']==row['band'] and a['t0']==row['start_ns']]
  need(len(m)==6 and all(abs(sum(float(v[k]) for v in m)/6-float(row[k]))<1e-10 for k in ['O','G','degree','second','closure']),'blocks')
 need(len(read(D/'groups.tsv'))==617,'groups')

 paths=[f for f in D.rglob('*') if f.is_file() and f.name!='readout.json' and not f.name.startswith('.') and '__pycache__' not in f.parts]+[log]
 hashes={str(f.relative_to(P)):sha(f)for f in sorted(paths)}
 output=D/'readout.json'
 if output.exists():
  need(js(output)['sha256']==hashes,'new or changed output')
 else:
  record(output,dict(status='COMPUTED_AND_CROSSCHECKED',acceptance='pending external review',unit='6 matched packings',inputs=pins,
    joint_primary='NOT_MET',created=now(),sha256=hashes))
 print(len(hashes),sha(output))
if __name__=='__main__':verify()
