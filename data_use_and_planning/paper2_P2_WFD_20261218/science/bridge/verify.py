"""Independent table readback. Recheck bridge identity from XTC and all-bead contacts."""
import csv, json, hashlib, os
from pathlib import Path
from collections import Counter
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"): os.environ[var]="1"
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
D=Path(__file__).resolve().parent
P=D.parents[1];raw=P/'raw/experiments/2026.12.19_WFD_WFD-B-261219-001'
def read(name):
    with (D/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
audit=json.loads((D/'audit.json').read_text())
assert all(sha(D/k)==v for k,v in audit['outputs'].items())
core=json.loads((D.parent/'core/checks.json').read_text())['sources']
edges=read('edges.tsv'); trans=read('transitions.tsv'); arms=read('arms.tsv')
tally=Counter()
ring=np.array([False]+[True]*5+[False]+[True]*3+[False]*2)
for a in core:
    arm=a['arm'];n=int(arm[1])
    p=raw/('westc' if n%2 else 'weste')/'trr'/arm/'md.xtc'
    assert sha(p)==a['source']
    records=[q for q in edges if q['arm']==arm and q['minimum']=='8']
    with XTCFile(str(p),'r') as xtc:
        for ps in sorted({int(q['t_ps']) for q in records}):
            xtc.seek(ps//20);x=xtc.read()
            assert x.time==ps and x.step==ps*50
            cell=np.diag(x.box).astype(float)
            coords=x.x.reshape(600,12,3).astype(float)
            tally['decoded_xtc_frames']+=1
            for q in records:
                if int(q['t_ps'])!=ps:continue
                i,j=int(q['i'])-1,int(q['j'])-1
                z=coords[i,:,None,:]-coords[j,None,:,:]
                z-=cell*np.floor(z/cell+.5)
                test=(z*z).sum(2)<=.36
                sides=list(zip(*np.nonzero(test)))
                assert len(sides)==int(q['hits']) and int(np.any(test[ring][:,ring]))==int(q['aa'])
                assert any(u!=a and v!=b for a,b in sides for u,v in sides)
                tally['verified_bridges']+=1
    for size in ('8','60'):
        rows=[q for q in edges if q['arm']==arm and q['minimum']==size]
        armrec,=[q for q in arms if q['arm']==arm and q['minimum']==size]
        assert len(rows)==int(armrec['bridges'])==sum(int(q['small'])>=int(size) for q in records)
        assert sum(int(r['aa']) for r in rows)==int(armrec['aa'])
        keys=set((int(q['t_ps']),q['i'],q['j']) for q in rows)
        assert len(keys)==len(rows)
        for q in rows:
            for field,step in [('prev',-1000),('next',1000)]:
                assert (q[field]=='qualified')==((int(q['t_ps'])+step,q['i'],q['j']) in keys)
        for cls in ('all','1','0'):
            sample=[r for r in rows if cls=='all' or r['aa']==cls]
            flow,=[q for q in trans if q['arm']==arm and q['minimum']==size and q['aa_current']==cls]
            assert int(flow['records'])==len(sample)
            for field in ['prev','next']:
                for role,number in Counter(q[field] for q in sample).items():
                    assert int(flow[field+'_'+role])==number
            tally['flow_rows']+=1
assert tally['verified_bridges']==audit['checked_by_deletion']
with (D/'replay.json').open('x') as f:json.dump(dict(status='PASS',results=tally,code=sha(Path(__file__)),inputs=sha(D/'audit.json')),f,indent=2)
print(tally)
