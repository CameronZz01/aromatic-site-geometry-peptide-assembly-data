"""Draw Figure 8."""
from plot_style import D, Plate, grid, ink, mid, light, signed, rows, save
import hashlib, json
from matplotlib.colors import to_rgb
import numpy as np
from PIL import Image
from scipy.stats import t
SOURCE=D.parents[1]/'paper2_manuscript_v0.29.1'/'source'
DATA=SOURCE/'fig25/data'

def branch_pairs(alt):
    """Predefined main subset: 24 parents, 2 velocity pairs per parent, six packings."""
    output=[]; audit=[]
    for metric in ['occupancy','w_ab']:
        v=[r for r in alt if r['window']==r['stratum']=='all' and r['metric']==metric]
        assert [r['start'] for r in v]==[f's{k+1}' for k in range(6)]
        assert all(r['n_mothers']=='4' for r in v)
        pairs=100*np.array([[float(r['k25']),float(r['k5'])] for r in v])
        assert pairs.shape==(6,2) and np.logical_and(pairs>=0,pairs<=100).all()
        z=pairs[:,1]-pairs[:,0]
        np.testing.assert_allclose(z,[100*float(r['delta']) for r in v])
        m=z.mean(); half=t.ppf(.975,5)*z.std(ddof=1)/np.sqrt(6)
        lo=m-half;hi=m+half
        np.testing.assert_allclose([m,lo,hi],
            [-14.20,-34.88,6.48] if metric=='occupancy' else [-5.89,-6.41,-5.38],atol=.005)
        assert sum(z>0)==(2 if metric=='occupancy' else 0)
        output.append(dict(metric=metric,mean=m,lower95=lo,upper95=hi,
                           **{f's{k+1}':q for k,q in enumerate(z)}))
        for k,(l,r) in enumerate(pairs,1):
            audit.append(dict(metric=metric,packing=k,stronger_pct=l,weaker_pct=r,delta_pp=r-l))
        yield metric,pairs,m,lo,hi
    save('qa/figure8_unlinked.tsv',output[::-1])
    save('qa/figure8_branches.tsv',audit)

def fig8():
    cd=rows(DATA/'curves.tsv');paired=rows(DATA/'pairs.tsv')
    events=rows(DATA/'event_counts.tsv')
    alt=rows(SOURCE/'matched_branches.tsv')
    assert len(cd)==720 and len(paired)==18 and len(alt)==36
    curves={};summary=[];counts=[0,0]
    for row in paired:
        main=row['size_limit']=='5%'
        assert row['gap_ns']=='10' and row['follow_ns']=='20'
        a,b=(row['sequence'],int(row['packing']))
        means=[]
        for j,(name,tag) in enumerate([('unmodified','before'),('aromatic term','after')]):
            hits=[v for v in cd if v['change']==name and all(v[z]==row[z] for z in ('size_limit','beads','peptides','sequence','packing'))]
            assert list(map(lambda v:int(v['ns_after_contact']),hits))==list(range(20))
            ys=100*np.array([float(r['together']) for r in hits])
            n=int(row['followed_'+tag])
            evt=[v for v in events if v['archive']==('cc5' if main else 'cco6') and v['min_size']==(str(int(row['peptides'])//20) if main else '6') and v['change']==name and all(v[z]==row[z] for z in ('beads','sequence','packing'))]
            assert len(evt)==1 and int(evt[0]['complete'])==n>0 and all(int(r['contacts'])==n for r in hits)
            assert abs(ys.mean()-100*float(row['kept_'+tag]))<1e-8
            means.append(ys.mean())
            if main:
                assert row['beads']=='adapted'
                curves[a,b,j]=ys;counts[j]+=n
        summary.append(dict(minimum=row['size_limit'],beads=row['beads'],sequence=a,packing=b,
                       retained_pct=means[0],removed_pct=means[1],change_pp=means[1]-means[0]))
    assert counts==[144,294] and len(curves)==24
    save('qa/figure8_joined.tsv',summary)
    p=Plate(606)
    p.letter(3,10,'a')
    p.txt(51,10,'WFD',9.35,bold=True)
    p.txt(51,23,'≥60 peptides per cluster',8.3,mid)
    frames=json.loads((DATA/'contacts.json').read_text())
    signatures=json.loads((DATA/'sha256.json').read_text())
    S=4.02
    p.line(41,93,41+5*S,color=ink,width=1.65)
    p.txt(51,84,'5 nm',8.2)
    for i,cond in enumerate(('retained','removed')):
        y=18+76*i
        p.txt(51,y+33,'Torsion\n'+cond,9,ink,bold=True)
        for j,tim in enumerate([0,5,15]):
            rec=next(v for v in frames if v['condition']==cond and v['ns_after_contact']==tim)
            src=DATA/f'contact_{cond}_{tim}.png'
            assert hashlib.sha256(src.read_bytes()).hexdigest()==signatures[src.name]
            assert min(rec['peptides'])>=60
            links=rec['links']
            assert links==[[1,5,20],[1,0,0]][i][j]
            x=110+131*j
            if not i:p.txt(x+59,10,f'{tim} ns',9.1,bold=True)
            a=p.ax(f'a{i}{j}',x,y,118,57)
            a.set_axis_off()
            with Image.open(src) as im:
                assert im.size==(1200,840) and im.mode=='RGBA'
                a.imshow(np.asarray(im),origin='upper',extent=(0,1200,840,0),aspect='auto',interpolation='lanczos')
            a.set(xlim=(600-59*60/S,600+59*60/S),ylim=(420+28.5*60/S,420-28.5*60/S))
            p.txt(x+59,y+65,f'{links} direct link'+('s' if links!=1 else ''),8.45,mid)
    p.line(4,173,500)
    p.txt(18,188,'≥5% per cluster',8.3,bold=True,ha='left')
    p.letter(3,188,'b');p.letter(228,188,'c')
    colors=[ink,'#16799A']
    linestyles=['solid',(0,(3,1.5))]
    for j,txt in enumerate(['Retained','Removed']):
        x=95+65*j
        p.line(x,188,x+17,color=colors[j],width=1.65,ls=linestyles[j])
        p.line(x+8.5,188,x+8.5,color=colors[j],width=0,marker='o',ms=4.9,mew=1,
               mec=colors[j],mfc=colors[j] if j else 'white')
        p.txt(x+21,188,txt,8.4,colors[j],ha='left')
    for x,txt,width,tone in [(248,'Mean',2.1,mid),(303,'Packing',.8,'#A1B8C6')]:
        p.line(x,188,x+12,color=tone,width=width)
        p.txt(x+16,188,txt,8.4,ha='left')
    p.txt(498,188,'Removed − retained (pp)',8.45,ink,ha='right',bold=True)
    coeff=['WFD','KWW','KFF','FFK']
    p.txt(10,311,'Cross-group pairs in the same cluster (%)',8.6,rotation=90,rotation_mode='anchor')
    baseline=[]
    for i,seq in enumerate(coeff):
        y=205+i*56
        p.txt(38,y+22,seq,8.9,bold=True)
        a=p.ax(f'b{i}',75,y,142,44)
        a.set(xlim=(-.2,19.2),xticks=[0,5,10,15,19],ylim=(-3,103),yticks=[0,50,100])
        a.tick_params(axis='x',labelbottom=i==3,bottom=i==3)
        a.grid(axis='y',lw=.5,color=light);a.set_axisbelow(True)
        ar=[]
        for j in [0,1]:
            ys=np.stack([curves[seq,q,j] for q in [1,2,3]])
            ar.append(ys.mean(axis=1))
            for vals in ys:a.plot(range(20),vals,color=colors[j],ls=linestyles[j],lw=.55,alpha=.28)
            a.plot(range(20),ys.mean(0),color=colors[j],lw=1.8,ls=linestyles[j],zorder=4)
        v=ar[1]-ar[0]
        assert (v<0).all()
        baseline.append(dict(sequence=seq,n=len(v),retained_pct=ar[0].mean(),
                             removed_pct=ar[1].mean(),difference_pp=v.mean()))
        r=p.ax(f'c{i}',240,y,214,44)
        grid(r,(0,100),[0,25,50,75,100],44,zero=False)
        r.tick_params(axis='x',labelbottom=i==3,bottom=i==3)
        r.spines['bottom'].set_visible(i==3)
        for k,level in enumerate([7,18,26.5,35]):
            ends=[a.mean() if k==0 else a[k-1] for a in ar]
            size,edge=(5.4,1.1) if k==0 else (3.3,.8)
            assert (ends[0]-ends[1])*214/100>size+edge+1.5
            r.plot(ends,[level]*2,lw=2.1 if not k else .8,
                   color=mid if not k else '#A1B8C6',solid_capstyle='butt')
            for j,x in enumerate(ends):
                color=colors[j] if not k else .71*np.array(to_rgb(colors[j]))+.29
                r.plot(x,level,'o',ms=size,mfc=color if j else 'white',mec=color,
                       mew=edge,clip_on=False,zorder=3)
        p.txt(479,y+7,signed(v.mean(),1),9.7,ink,bold=True)
    save('qa/figure8_levels.tsv',baseline)
    p.txt(146,441,'Time after joining (ns)')
    p.txt(347,441,'Pairs in the same cluster, 0–19 ns mean (%)')
    p.line(4,453,500,color=mid,width=.75)
    p.letter(3,468,'d')
    p.txt(20,468,'WFD  ·  Initially unlinked  ·  25 ns',9,ha='left',bold=True)
    p.txt(496,468,'Trp–Phe torsion  ·  6 matched packings',8.55,mid,ha='right')
    for i,(metric,pairs,m,lo,hi) in enumerate(branch_pairs(alt)):
        x=78+i*257
        ax=p.ax('d'+str(i),x,484,161,83)
        yr,ticks,lab=[((0,70),[0,20,40,60],'Time with a\ndirect link (%)'),
                      ((56,70),[56,60,64,68],'Aromatic beads\nnear water (%)')][i]
        assert pairs.min()>yr[0] and pairs.max()<yr[1]
        p.txt(x-(48 if i==0 else 51),525.5,lab,8.5,bold=True)
        ax.set(xticks=[0,1],xticklabels=['25 kJ/mol','5 kJ/mol'],xlim=(-.445,1.445),yticks=ticks,ylim=yr)
        ax.tick_params(axis='x',length=0,pad=5)
        ax.set_axisbelow(True)
        for tick in ticks:
            if tick>yr[0]:ax.plot([-.17,1.17],[tick,tick],color=light,lw=.55,zorder=0)
        dx=np.array([-13.6,-9.0,-4.5,4.5,9.0,13.6])*1.89/161
        for shift,vv in zip(dx,pairs):
            ax.plot([shift,1+shift],vv,color='#88ABBF',lw=.88,zorder=2)
        for shift,vv in zip(dx,pairs):
            ax.plot([shift,1+shift],vv,ls='none',marker='o',ms=3.25,mec='#628CA6',
                    mew=.82,mfc='white',zorder=3)
        means=pairs.mean(axis=0)
        ax.plot([0,1],means,color=ink,lw=2.1,marker='o',ms=5.0,zorder=4)
        for j,v in enumerate(means):
            ax.annotate(f'{v:.1f}',(j,v),xytext=(18 if j else -18,0),textcoords='offset points',
                        ha='left' if j else 'right',va='center',color=ink,fontsize=8.8,fontweight='bold')
        p.txt(x+80.5,595,f'Δ {signed(m,1)} pp  [95% CI: {signed(lo,1)}, {signed(hi,1)}]',8.65,ink,bold=True)
    p.export(8,[['a00','a01','a02'],['a10','a11','a12'],['d0','d1']]+[[f'b{i}',f'c{i}'] for i in range(4)],
        [[f'a0{j}',f'a1{j}'] for j in range(3)]+[[f'{j}{i}' for i in range(4)] for j in 'bc'])


if __name__ == '__main__':
    assert __debug__
    fig8()
