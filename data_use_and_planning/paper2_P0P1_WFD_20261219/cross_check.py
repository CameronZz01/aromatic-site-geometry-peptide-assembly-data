from pathlib import Path
import json,hashlib
D=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256((D/f).read_bytes()).hexdigest()
def js(f):return json.loads((D/f).read_text())
expect=['aed59037a7d9329f0e00b07c0b6af0916bddaa18f1ff595ad780da04a39520c2','a9dfed0406f20a3508ad1e12ce820f780ce9446d2069c50baec7981da4cc6a6f']
names=set(); vels=set();coords=set();times=0
for i,h in enumerate(['westc','weste']):
 q=js(h+'.json');p=js(h+'.preflight.json')
 assert sha(h+'.preflight.json')==expect[i] and sha(h+'.json')==p['source']
 assert sha('driver.py')==q['driver'] and sha('PLAN.md')==q['plan'] and q['host']==h
 assert set(q['jobs'])==set(p['compiled'])
 for lane in q['lanes']:
  for a,b in lane:
   x,y=[p['compiled'][n] for n in (a,b)]
   assert not {a,b}&names and a!=b and x['n']==y['n']
   names.update((a,b))
   if a.startswith('short/'):
    assert x['v']==y['v'] and x['x']==y['x'] and x['v'] not in vels
    vels.add(x['v']);coords.add(x['x'])
    assert (x['k'],y['k'])==(5,25) and x['steps']==y['steps']==1250000
   else:assert (x['k'],y['k'])==(75,0) and x['steps']==y['steps']==30000
   times+=sum(q['jobs'][n]['steps'] for n in (a,b))
assert names=={key+'/'+k for key in ['native','short'] for k in js(key+'/manifest.json')}
assert len(names)==102 and len(vels)==48 and len(coords)==24 and times==225000000
print('PASS',len(names),len(vels),len(coords),times)
