"""Local read-only release assertions. No original trajectory rerun."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent
p=D/'P0a'
for name in ['audit','bridge_audit']:
    assert json.loads((D/'verify_a'/(name+'.json')).read_text())['status']=='PASS'
a=pd.read_table(p/'bridge_profile.tsv')
bridge=a[a.scope=='bridge'].copy()
bridge['seq']=bridge.run.str[:3]
b=bridge.groupby(['seq','nm'])[['tested','ring_ring','ring_any','DK_SC','BB','lost_no_DK_SC','lost_no_ring_SC']].sum()
assert (b.values==np.array([[30,0,23,30,28,30,16],[31,1,24,31,30,31,12],[42,1,37,42,37,42,20],
                            [32,2,28,30,32,29,23],[35,0,30,35,35,32,23],[40,0,35,40,40,37,30]])).all()
h=pd.read_table(p/'edge_controls.tsv')
assert len(h)==198 and (h.groupby(['run','ps','i','j']).size()==3).all()
assert (h.query('level==1').n_control>0).all()
print('matched controls by run: equal count')
print(h.query('level==1').groupby('run')[['ctrl_ring_ring','ctrl_DK_SC']].mean().round(4))
e=pd.read_table(p/'bridge_windows.tsv')
a=e[(e.lo==50)].pivot(index='run',columns='arm',values='cuts')
for k in ('WFD','KWW'):
    for arm in ('A','H'):
        s=e.query('seq==@k and arm==@arm and lo==50')
        assert len(s)==3 and (s.cuts>0).all()
        print(k,arm,'early run mean', (s.arom_cuts/s.cuts).mean(), 'control',s.arom_E.sum()/s.E.sum())
        m=e.query('seq==@k and arm==@arm and lo==500')
        print('late all',m.arom_E.sum()/m.E.sum(),'late bridge',m.arom_cuts.sum(),m.cuts.sum())
q=pd.read_table(p/'native_grid.tsv')
assert len(q)==28 and q.native_all.sum()==0 and q.one_ns_all.sum()==3 and q.direct1.sum()==32 and q.aromatic_direct.sum()==1
assert q.first_loss_after_1ns_ps.min()==20 and q.first_loss_after_1ns_ps.max()==160
assert q.mult1.sum()==1
v=pd.read_table(p/'counts.tsv')
f=v.query('lo==500 and threshold==60 and nm==0.60 and group=="any"')
assert len(f)==12 and f.join1.sum()==len(q) and f[f.arm=='A'].origin.sum()==0
assert f.through10.sum()==2 and f.through5.sum()==3 and f.direct_given1.sum()==28
s=pd.read_table(p/'cut_totals.tsv')
assert s[(s.lo==500)&(s.minimum==60)].edges.sum()==60
assert s[(s.lo==500)&(s.minimum==60)].ring_ring.sum()==0
print('PASS')
