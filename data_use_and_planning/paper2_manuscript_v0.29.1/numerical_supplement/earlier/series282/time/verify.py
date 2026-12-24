"""Standard library only. Reproduce the packing contrasts and Table S112 using the supplied small files."""
from pathlib import Path
import csv,sys,collections,statistics,math,io
D=Path(__file__).resolve().parent
def read(f):
    with (D/f).open() as stream: return list(csv.DictReader(stream,delimiter='\t'))
def eq(a,b):assert abs(float(a)-float(b))<1.e-9,(a,b)
def out(rows):
    b=io.StringIO()
    writer=csv.DictWriter(b,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return b.getvalue()
mean=statistics.mean
def collect():
    frames=collections.defaultdict(dict)
    for f in ['diagonal.tsv','mixed.tsv']:
        for r in read(f):
            if f=='diagonal.tsv':
                if float(r['r_nm'])!=.6:continue
                family={'native':'Q5/TC5','adapted':'Q4/SC4'}[r['model']]
                start,arm=int(r['start']),r['arm']
            else:
                _,q,c,p,arm=r['arm'].split('_')
                family=q+'/'+c
                start=int(p[1:])
            t=int(r['t_ps'])
            if not 50500<=t<=349500: continue
            assert (t-500)%1000==0
            k=(family,start,arm,t//50000)
            assert t not in frames[k]
            frames[k][t]=[int(r['U'])/600,int(r['I'])/600,100*int(r['L_all'])/600]
    assert len(frames)==144 and all(len(z)==50 for z in frames.values())
    data={k:[mean(col) for col in zip(*z.values())] for k,z in frames.items()}
    for r in read('restrained.tsv'):
        band={'N':'0.80','F':'0.95'}[r['band']]
        block=int(float(r['t0'])//50)
        assert float(r['t0'])==50*block+.5 and float(r['t1'])==50*block+49.5
        k=band,int(r['start']),{'25':'A','5':'H'}[r['k']],block
        assert k not in data
        data[k]=[float(r['U_all']),float(r['I_all']),100*float(r['G'])]
    assert len(data)==288
    rows=[]; summary=[]
    keys=['U','I','G']
    for cell in ['Q5/TC5','Q4/TC5','Q5/SC4','Q4/SC4','0.95','0.80']:
        n=3 if '/' in cell else 6
        for b in range(1,7):
            x=[]
            for p in range(1,n+1):
                a,h=[data[cell,p,arm,b] for arm in 'AH']
                change=[y-z for y,z in zip(h,a)]
                x.append(change)
                rows.append(dict(cell=cell,packing=p,t0=b*50+.5,t1=b*50+49.5,**{i+j:v for i,g in [('reference_',a),('changed_',h),('d_',change)] for j,v in zip(keys,g)}))
            u,i,g=zip(*x)
            summary.append(dict(cell=cell,t0=b*50+.5,t1=b*50+49.5,n=n,dU=mean(u),Uup=sum(v>0 for v in u),dG=mean(g),Gup=sum(v>0 for v in g),Gdown=sum(v<0 for v in g)))
    assert len(rows)==144 and len(summary)==36
    for r in read('runs.tsv'):
        if float(r['cutoff'])==.60:
            for i,k in enumerate(['U','I','G_pct']):
                eq(r[k],mean(data[r['cell'].replace('_','/'),int(r['packing']),r['arm'],b][i] for b in range(1,7)))
    for r in read('crossed.tsv'):
        if r['contrast'] not in ('RF','RN'):continue
        z=[t for t in rows if t['cell']=={'RF':'0.95','RN':'0.80'}[r['contrast']] and int(r['packing'])==t['packing']]
        assert len(z)==6
        for k in keys: eq(mean(t['d_'+k] for t in z),r[k])
    assert len([t for t in read('crossed.tsv') if t['contrast'] in ('RF','RN')])==12
    last=read('after_merging.tsv')
    assert len(last)==12
    for r in last:assert (min(float(r['G_retained']),float(r['G_removed']))>=95)==(r['both_single_cluster']=='True')
    sel=[float(r['O_removed'])-float(r['O_retained']) for r in last if r['both_single_cluster']=='True']
    assert len(sel)==8 and round(min(sel),2)==16.65 and round(max(sel),2)==23.28
    return rows,summary
if __name__=='__main__':
    x,y=collect()
    for name,rows in [('packings.tsv',x),('blocks.tsv',y)]:
        target=D/name
        if sys.argv[1:]==['--save'] and not target.exists():target.write_text(out(rows))
        assert target.read_text()==out(rows)
    print(out(y))
    print("Verified: S94 and 48 arms x six blocks; 144 packing contrasts; 36 block summaries.")
