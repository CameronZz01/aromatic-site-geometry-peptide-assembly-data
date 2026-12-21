from pathlib import Path
import numpy as np
import pandas as pd
import hashlib, json, subprocess,sys
here = Path(__file__).resolve().parent
def sha(p):
    with open(p,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
assert __debug__
assert sha('PLAN.md')=='45810d642a725283ec03d5d779277db29e7174fff737022db0b2d383f94da4c3'
for name,val in json.loads(Path('input/audit.json').read_text())['outputs_sha256'].items():
    assert sha('input/'+name)==val
ix=['model','seq','start','arm']
def run(r,k,test):
    target='mode%d_%d_%d.tsv'%(r,k,test)
    if not Path(target).exists():
        subprocess.run(['./rewire','input/graphs.txt',target,str(r),str(k),str(test)],check=True)
    x=pd.read_csv(target,sep='\t').sort_values(ix+['t'])
    assert len(x)==(12 if r else 24)*(3 if test else 12 if k==3 else 300)
    assert not x.duplicated(ix+['t']).any()
    assert (x.isolates+x.n2to7+x.n8to59+x.n60plus==x.N).all()
    assert (x['first']>=x.second).all()
    assert (x.isolates+x['first']<=x.N).all()
    assert x.groupby(ix).size().min()==(3 if test else 12 if k==3 else 300)
    d=pd.DataFrame({j:x[j] for j in ix+['t','components']})
    d['degree']=2*x.m/x.N
    for j in ['first','second','isolates','n2to7','n8to59','n60plus']:
        d[j]=100*x[j]/x.N
    d['ref']=50*(x.avg0+x.avg1)
    d['gap']=100-d.isolates-d.ref
    assert d.gap.min()>-1e-6
    d['resid']=d['first']-d.ref
    d['stream']=100*(x.avg0-x.avg1)
    d['drift']=50*(x[f'g0_{10*k}']+x[f'g1_{10*k}']-x[f'g0_{16*k}']-x[f'g1_{16*k}'])/x.N
    d['accept']=0.5*(x.accepted0+x.accepted1)
    d['remain']=0.5*(x[f'retained0_{16*k}']+x[f'retained1_{16*k}'])
    d['refsecond']=100*sum(x[f'second{i}_{j*k}'] for i in [0,1] for j in [10,13,16])/(6*x.N)
    assert d.accept.min()>0.05
    return d
def dump(x,n):
    x.to_csv(n+'.tsv',sep='\t',float_format='%.8f')
def execute(r):
    test=run(r,1,1)
    print('pilot',r,len(test),test.accept.min(),test.remain.max(),flush=True)
    if sys.argv[1]=='pilot': return
    x=run(r,1,0)
    y=run(r,3,0)
    p='role' if r else 'degree'
    arms=x.groupby(ix).mean().drop(columns='t')
    arms['longgap']=x[x.t%25==0].groupby(ix).ref.mean()-y.groupby(ix).ref.mean()
    assert not arms.isna().any().any()
    dump(arms,p+'_arms')
    block=x.assign(block=50*(x.t//50)).groupby(ix+['block']).mean().drop(columns='t')
    dump(block,p+'_blocks')
    for key,a in [('pairs',arms),('pairblocks',block)]:
        c=a.xs('H',level='arm')-a.xs('A',level='arm')
        dump(c,p+'_'+key)
        if key=='pairs':
            print(c[['first','ref','resid']].round(3))
            dump(c.groupby(level=[0,1]).mean(),p+'_means')
    print('QA',arms[['stream','drift','longgap','remain']].abs().max(),flush=True)
    assert arms[['stream','drift']].abs().max().max()<=1 and arms.longgap.abs().max()<=2
if __name__=='__main__':
    for r in ([0,1] if sys.argv[1]=='pilot' else [int(sys.argv[1])]): execute(r)
