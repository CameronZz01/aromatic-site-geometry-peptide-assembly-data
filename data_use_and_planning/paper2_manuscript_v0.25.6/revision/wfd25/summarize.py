"""Summarise a verified local Fig. 1 re-read. Columns with pct are percentages; differences are points."""
from read import HERE, REV, N, digest
import json,sys,csv
from collections import defaultdict
from statistics import fmean
from itertools import groupby
from pathlib import Path

out=HERE/'readout'
paths={}
def load(path):
    paths[str(path.relative_to(HERE.parent))]=digest(path)
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
    with (out/(name+'.tsv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def key(d):
    return ('native' if d['model']=='original' else d['model'],int(d['start']),d['arm'],float(d['r_nm']))
ref=load(REV/'new_si/data/assignments.tsv')
ref={(key(d),int(d['lo']),int(d['hi'])):d for d in ref}
packed=load(REV/'local_counts/by_packing.tsv')
over=load(REV/'edge_overlap/by_packing.tsv')
rows=load(out/'frames.tsv')
assert digest(out/'frames.tsv')==json.loads((out/'source.json').read_text())['frames_sha256']
bykey=defaultdict(list)
for d in rows:
    bykey[key(d)].append(d)
assert len(rows)==8400 and len(bykey)==24
def stats(sel):
    def total(k): return sum(int(d[k]) for d in sel)
    def m(k):return total(k)/len(sel)/N
    w,f,i,u=map(m,('nW','nF','I','U'))
    assert abs(w+f-i-u)<1e-10
    return dict(N_W=w,N_F=f,S=w+f,I=i,U=u,W_only=w-i,F_only=f-i,one_only=u-i,
        O_pct=fmean(float(d['O_pct']) for d in sel),noarom_pct=100*m('n_zero'),
        G_ar_pct=100*m('L_ar'),G_all_pct=100*m('L_all'),degree=2*m('E_all'),
        ar_links_in_all_pct=100*total('E_common')/total('E_ar'),
        all_links_in_ar_pct=100*total('E_common')/total('E_all'))
levels={}
for k,series in bykey.items():
    assert [int(d['t_ps']) for d in series]==list(range(500,350000,1000))
    for lo,hi in [(50,350)]+[(j,j+50) for j in range(0,350,50)]:
        s=stats(series[lo:hi])
        a=ref[k,lo,hi]
        for var,col,scale in [('I','I',1),('U','U',1),('G_all_pct','G',100),('O_pct','O',100),('degree','degree',1)]:
            assert abs(s[var]-float(a[col])*scale)<1e-7,(k,lo,hi,var,s[var],a[col])
        levels[k,lo,hi]=s
assert len(levels)==len(ref)==192
for d in packed:
    s=levels[key(d),int(d['lo']),int(d['hi'])]
    for v,q in [('I','sum_I'),('U','sum_U')]:
        assert round(s[v]*int(d['n_peptide_frames']))==int(d[q])
for d in over:
    k=(d['model'],int(d['packing']),d['arm'],.6)
    sub=bykey[k][50:]
    h=sum(int(x['dir_shared_on_link']) for x in sub)
    o=2*sum(int(x['E_common']) for x in sub)-h
    e=2*sum(int(x['E_all']) for x in sub)
    assert e==int(d['directed_edges'])
    assert {'none':e-h-o,'shared':h,'one':o}[d['focal_class']]==int(d['class_and_edge'])

def idx(d):return (d['model'],d['start'],d['arm'],d['t_ps'])
audit=load(HERE/'audit/check.tsv')
ours={idx(d):d for d in rows if float(d['r_nm'])==.60}
assert len(ours)==4200 and len(set(idx(d) for d in audit))==len(audit)==2280
for d in audit:
    row=ours[idx(d)]
    for col in ('nW','nF','I','U','L_ar','L_all'):
        assert int(d[col])==int(row[col]),(idx(d),col,d[col],row[col])
flat=[]
deltas=[]
for (k,lo,hi),s in sorted(levels.items()):
    model,no,arm,r=k
    meta=dict(model=model,start=no,r_nm=r,lo=lo,hi=hi)
    flat.append(dict(**meta,arm=arm,**s))
    if arm=='H':
        a=levels[(model,no,'A',r),lo,hi]
        deltas.append(dict(**meta,**{v:s[v]-a[v] for v in s}))
def group(src,contrast):
    dst=[]
    fields=['model','r_nm','lo','hi']+([] if contrast else ['arm'])
    cols=list(s)
    def order(d):return tuple(d[x] for x in fields)
    for key0,grp in groupby(sorted(src,key=order),order):
        pack=list(grp)
        assert [d['start'] for d in pack]==[1,2,3]
        row=dict(zip(fields,key0))
        for var in cols:
            values=[p[var] for p in pack]
            row[var]=fmean(values)
            if contrast:
                row[var+'_positive']=sum(x>0 for x in values)
                row[var+'_negative']=sum(x<0 for x in values)
                row[var+'_min']=min(values)
                row[var+'_max']=max(values)
        dst.append(row)
    return dst
summary=group(deltas,True)
write('by_run',flat)
write('by_pair',deltas)
write('levels',group(flat,False))
write('changes',summary)
core=['model','r_nm','lo','hi','N_W','N_F','I','U','G_ar_pct','G_all_pct']
compact=[{v:r[v] for v in core} for r in summary]
write('compact',compact)
for x in compact:
    if x['r_nm']==.60 or x['hi']-x['lo']==300:
        print(*(round(a,4) if type(a)==float else a for a in x.values()))
check=dict(checks='PASS',reference_windows=len(ref),S77_runs=len(packed),S78_rows=len(over),
           independent_records=len(audit),independent_integers=6*len(audit),
           inputs=paths,script=digest(Path(__file__)))
(out/'verification.json').write_text(json.dumps(check,ensure_ascii=False,indent=2)+'\n')
print('Checks passed.')
