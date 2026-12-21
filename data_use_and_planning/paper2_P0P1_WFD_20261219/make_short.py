"""Build new pair-specific velocities with unchanged P2a targets. Original sources read only."""
from pathlib import Path
import hashlib,json,shutil,re,os
D=Path(__file__).resolve().parent
P=D.parent/'paper2_P2_WFD_20261218'
M=D/'branches'
def load(f):return json.loads(f.read_text())
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def check(x,y):
 if not x: raise ValueError(y)
def mk():
 old=P/'trr'
 check(sha(old/'manifest.json')=='c57fa1178dc364cf2bc2b9c1f00f097b970fadd3b62eabbceda1a4af4c8a97e8','P2a')
 check(sha(M/'manifest.json')=='28e0cfaefe83e18309b34a4998ea32435bbbe59b41be51bb984b44174a31f3aa','mother')
 b=load(M/'manifest.json');u=load(old/'manifest.json')
 check(len(b)==24 and set(b)==set(u),'all mothers')
 dest=D/'short';dest.mkdir()
 meta={};copies={}
 def copy(src,name):
  h=sha(src)
  if h in copies:os.link(copies[h],name)
  else:shutil.copyfile(src,name);copies[h]=name
 for idx,a in enumerate(sorted(b)):
  s=b[a];ns=u[a]['n'];gro=M/a/'system.gro'
  check(sha(gro)==s['sha256'] and s['n']==ns and min(len(s['a']),len(s['b']))>=60 and not set(s['a'])&set(s['b']) and max(s['trr_min_nm'],s['xtc_min_nm'])<=.80 and 50500<=s['ps']<=324500,a)
  src=old/a
  for f,h in u[a]['hashes'].items():check(sha(src/f)==h,f)
  for v in (1,2):
   seed=1162026000+idx*10+v
   for k in (5,25):
    name=f'{a}_v{v}_to{k}';w=dest/name;w.mkdir()
    copy(gro,w/'system.gro')
    kt=a[:2]+f'_k{k}_'+a[-1]
    for f in ('PEP_0.itp','topol.top','index.ndx','center.itp','martini_v3.0.0.itp','martini_v3.0.0_ions_v1.itp','martini_v3.0.0_solvents_v1.itp'):
     source=old/kt/f
     check(sha(source)==u[kt]['hashes'][f],f)
     if f!='PEP_0.itp':check(sha(source)==u[a]['hashes'][f],f)
     else:check((src/f).read_text().replace(f"12.3 {u[a]['k']} 1",f'12.3 {k} 1')==source.read_text(),name)
     copy(source,w/f)
    mdp=(src/'production.mdp').read_text()
    for key,val in [('nsteps',1250000),('gen-vel','yes'),('ld-seed',seed+1000000),('continuation','no'),('nstenergy',1000),('nstlog',5000)]:
     mdp,n=re.subn(r'^'+key+r'\s*=.*$',key+' = '+str(val),mdp,flags=re.M);check(n==1,key)
    mdp+=f'gen-temp = 303\ngen-seed = {seed}\n'
    (w/'production.mdp').write_text(mdp)
    meta[name]=dict(arm=a,ps=s['ps'],n=ns,k=k,r0=u[a]['r0'],seed=seed,ld=seed+1000000,steps=1250000,dt=.02,hashes={p.name:sha(p) for p in sorted(w.iterdir())})
 check(len(meta)==96 and len(set(r['seed'] for r in meta.values()))==48,'seeds')
 (dest/'manifest.json').write_text(json.dumps(meta,indent=1)+'\n')
 print('prepared',len(meta),sha(dest/'manifest.json'))
if __name__=='__main__':mk()
