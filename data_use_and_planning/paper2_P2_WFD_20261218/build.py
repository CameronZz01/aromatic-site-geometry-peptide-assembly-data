from pathlib import Path
import hashlib,json,sys,re,os,subprocess as sp
R=Path(__file__).resolve().parent
P=R.parent/'paper2_P1a_continuation_and_P1b_strength_20261217'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):
    b=x if isinstance(x,bytes) else x.encode()
    if not p.exists():
        with p.open('xb') as f:f.write(b)
    assert not p.is_symlink() and p.read_bytes()==b,p
def box(p):
    s=p.read_text().splitlines();n=int(s[1])
    assert len(s)==n+3 and n>62000
    out=['P2a 600 WFD plus massless F centre',str(n+600)]
    for h in range(600):
        t=s[2+h*12:14+h*12]
        assert [l[5:10].strip() for l in t]==['TRP']*6+['PHE']*4+['ASP']*2
        x=[sum(float(row[j:j+8]) for row in t[7:10])/3 for j in [20,28,36]]
        out.extend(q[:15]+f'{13*h+j+1:5d}'+q[20:] for j,q in enumerate(t))
        out.append(t[-1][:10]+'  FVC'+f'{13*h+13:5d}'+''.join(f'{v:8.3f}'for v in x))
    out.extend(q[:15]+f'{7801+j:5d}'+q[20:] for j,q in enumerate(s[7202:-1]))
    out.append(s[-1])
    return n+600,'\n'.join(out)+'\n'
def idx(name,v):
    a=list(v)
    return '[ '+name+' ]\n'+''.join(' '.join(map(str,a[j:j+15]))+'\n' for j in range(0,len(a),15))
def seed(v):
    return int.from_bytes(hashlib.sha256(('P2a_motion_'+v).encode()).digest(),'big')%2147483646+1
def generate(group):
    pilot=group=='pilot'
    original=json.loads((P/'inputs.json').read_text())
    table={}
    for r in range(1,3 if pilot else 7):
        parent=('p' if pilot else 's')+str(r)
        for k in (5,25):
            rid=f'WFD_r{r if pilot else 1}_k{k}'
            base=P/'inputs'/rid
            for name,val in original['runs'][rid]['sha256'].items():assert sha(base/name)==val
            start=base if pilot else R/'pack'/parent
            n,x=box(start/'system.gro')
            for arm,dist in [('N',.80),('F',.95)]:
                job=f'{parent}_k{k}_{arm}'
                w=R/group/job;w.mkdir(parents=True,exist_ok=True)
                put(w/'system.gro',x)
                put(w/'index.ndx',idx('Solute',range(1,7801))+idx('Solvent',range(7801,n+1))+idx('Physical',[i for i in range(1,7801) if i%13]))
                put(w/'center.itp','[ atomtypes ]\nZP2 0.0 0.0 V 0.0 0.0\n')
                for f in base.glob('martini*.itp'):
                    target=w/f.name
                    if not target.exists():put(target,f.read_bytes())
                    assert sha(target)==sha(f)
                top=(start/'topol.top').read_text().replace('#include "PEP_0.itp"','#include "center.itp"\n#include "PEP_0.itp"')
                put(w/'topol.top',top)
                pep=(base/'PEP_0.itp').read_text()
                pep=pep.replace('[ position_restraints ]','13 ZP2 3 ASP FVC 13 0.0 0.0\n\n[ position_restraints ]')
                pep=pep.replace('[ bonds ]',f'[ bonds ]\n 4 13 6 {dist:.2f} 8000.0')
                pep=pep.replace('[ exclusions ]','[ virtual_sites3 ]\n 13 8 9 10 1 0.3333333333333333 0.3333333333333333\n\n[ exclusions ]\n 13 1 2 3 4 5 6 7 8 9 10 11 12')
                put(w/'PEP_0.itp',pep)
                for phase in ('em','nvt','npt','production'):
                    mdp=(base/(phase+'.mdp')).read_text()
                    mdp='; P2a '+parent+' '+phase+'\n'+mdp.split('\n',1)[1]
                    def setopt(key,v):
                        nonlocal mdp
                        mdp,c=re.subn('^'+key+r'\s*=.*',key+' = '+str(v),mdp,flags=re.M)
                        if not c:mdp+=key+' = '+str(v)+'\n'
                    if phase=='em':setopt('emstep',.0001)
                    else:
                        setopt('ld-seed',seed(parent+phase))
                        if phase=='nvt':setopt('gen-seed',seed(parent+'velocity'))
                        setopt('compressed-x-grps','Physical')
                        setopt('lincs-order',6);setopt('lincs-iter',2)
                    if phase=='production':
                        setopt('nsteps',1250000 if pilot else 17500000)
                        setopt('nstlog',10000)
                    put(w/(phase+'.mdp'),mdp)
                table[job]=dict(k=k,r0=dist,n=n,seeds=[seed(parent+p)for p in ('nvt','npt','production','velocity')],hashes={p.name:sha(p)for p in w.iterdir() if p.name in set(original['runs'][rid]['sha256'])|{'center.itp'}})
    put(R/group/'manifest.json',json.dumps(table,sort_keys=True,indent=1)+'\n')
if __name__=='__main__':generate(sys.argv[1])
