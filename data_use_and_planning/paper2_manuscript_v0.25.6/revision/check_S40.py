"""Check and print the tables of SI Section S40 from the per-packing counts."""
import csv
from pathlib import Path
from statistics import fmean
import sys
R=Path(__file__).resolve().parent
def read(f):
    with (R/(f+'.tsv')).open(encoding='utf8') as src:
        return list(csv.DictReader(src,delimiter='\t'))

L=read('local_counts/by_packing')
E=read('edge_overlap/by_packing')
A=read('new_si/data/assignments')
B=read('edge_overlap/figure1_checks_and_box')
assert len(L)==84 and len(E)==36 and len(B)==12
data={}
for rec in L:
    m,p,k,s,t=rec['model'],int(rec['start']),int(rec['k']),int(rec['lo']),int(rec['hi'])
    u=lambda col: float(rec[col])
    n=(t-s)*600
    h=u('n_Ipos')
    assert h==u('n_Ipos_U1')+u('n_Ipos_Uge2') and h>0 and n==u('n_peptide_frames')
    vals=(100*h/n,100*(h-u('n_Ipos_U1'))/h,u('sum_Uminus1_Ipos')/h)
    for x,y in zip(vals,[100*u('p_Ipos'),100*u('p_Uge2_given_Ipos'),u('mean_Uminus1_given_Ipos')]):
        assert abs(x-y)<1e-10
    ar,=[r for r in A if r['model']==m and int(r['start'])==p and r['arm']==rec['arm'] and int(r['lo'])==s and int(r['hi'])==t and float(r['r_nm'])==.60]
    for col in ['I','U','O','G','noarom','second']:
        assert abs(float(ar[col])-u(col))<1e-8
    data[m,p,k,s,t]=(*vals,100*u('noarom'),u('U'),u('I'),100*u('G'),100*u('second'),int(h),int(u('n_Ipos_U1')))
M=('original','adapted')
P=(1,2,3)
K=(75,0)
def mean(rows):return [fmean(x) for x in zip(*rows,strict=True)]
def row(*values):return '| '+' | '.join(map(str,values))+' |'
tabs=[[],[],[]]
for m in M:
    sign=1 if m=='original' else -1
    for k in K:
        runs=[data[m,p,k,50,350] for p in P]
        for p,r in enumerate(runs+[mean(runs)],1):
            if p==4:
                h=sum(a[8] for a in runs)
                solo=sum(a[9] for a in runs)
                label='Mean'
            else:
                h,solo=r[8:10]
                label=p
                parts=[data[m,p,k,s,s+50] for s in range(50,350,50)]
                assert sum(q[8] for q in parts)==h and sum(q[9] for q in parts)==solo
                assert abs(sum(q[8]*q[2] for q in parts)/h-r[2])<1e-10
            tabs[0].append(row(m.title(),k,label,f'{h:,}',f'{solo:,}',f'{r[0]:.2f}',f'{r[1]:.4f}',f'{r[2]:.3f}'))
    for s in range(50,350,50):
        for p in P:
            old,new=[data[m,p,k,s,s+50] for k in K]
            for j in (2,4,6):assert sign*(new[j]-old[j])>0
        for k in K:
            r=mean([data[m,p,k,s,s+50] for p in P])
            tabs[1].append(row(m.title(),s,k,f'{r[3]:.3f}',f'{r[4]:.2f}',f'{r[5]:.2f}',f'{r[2]:.2f}',f'{r[6]:.2f}',f'{r[7]:.2f}'))
edge={}
for m in M:
    model='native' if m=='original' else m
    for k in K:
        for p in P:
            source=[r for r in E if r['model']==model and int(r['coefficient'])==k and int(r['packing'])==p]
            ck,=[r for r in B if r['model']==model and int(r['coefficient'])==k and int(r['packing'])==p]
            h=data[m,p,k,50,350]
            assert sum(int(r['class_count']) for r in source)==600*599*300
            assert sum(int(r['class_and_edge']) for r in source)==int(source[0]['directed_edges'])
            for key,v in zip(('shared','one','none'),(h[5],h[4]-h[5],599-h[4])):
                r,=[r for r in source if r['focal_class']==key]
                a=int(r['class_count'])
                b=int(r['class_and_edge'])
                assert abs(a/180000-v)<1e-10 and a-b==int(r['class_no_edge'])
                edge[m,p,k,key]=(100*b/a,100*b/int(r['directed_edges']),b/180000)
            deg=sum(edge[m,p,k,key][2] for key in ['shared','one','none'])
            assert abs(deg-float(ck['degree']))<1e-10
        for key in ['shared','one','none']:
            a,b,c=mean([edge[m,p,k,key] for p in P])
            tabs[2].append(row(m.title(),k,{'shared':'Both','one':'One','none':'Neither'}[key],f'{a:.4f}' if key=='none' else f'{a:.2f}',f'{b:.2f}',f'{c:.3f}'))
    for p in P:
        assert edge[m,p,0,'shared'][2]>edge[m,p,75,'shared'][2]
        assert (edge[m,p,0,'one'][2]>edge[m,p,75,'one'][2])==(m=='original')
    for j in [4,6]:
        print(m,j,'range, k=75', *(fn(data[m,p,75,t,t+50][j] for p in P for t in range(50,350,50)) for fn in (min,max)),file=sys.stderr)
for i,tab in enumerate(tabs):
    content='\n'.join(tab)
    if '--emit' in sys.argv:
        print(content)
        print()
    else:
        si=(R/'si_tables_S66_S88.md').read_text()
        assert si.count(content)==1,76+i
        print(f'Table S{76+i}: {len(tab)} rows verified')
