"""Draw Figure 4."""
import math
import pandas as pd
import numpy as np
from scipy.stats import t
from plot_style import D, Plate, key, grid, save, ink, mid, blue, rust, light
M29=D.parents[1]/'paper2_manuscript_v0.29.1'
def read(p):return pd.read_csv((D/'data' if p.startswith('cross/') else M29)/p,sep='\t',float_precision='round_trip')
def vals(x):return np.asarray(x,dtype=float)
def eq(x,y,tol=1e-9):np.testing.assert_allclose(x,y,rtol=0,atol=tol)
def prep5():
    raw=read('source/surface/frames.tsv.gz')
    arms=read('source/surface/runs.tsv')
    s=read('source/surface/pairs.tsv')
    water=read('source/sensitivity_pairs.tsv')
    original=read('source/fig56/figure5.tsv')
    assert [len(raw),len(arms),len(s),len(water),len(original)]==[39600,132,90,630,26]
    for row in original.itertuples():
        if row.panel=='5a':
            x=water.loc[(water.group==row.group)&(water.r_nm==.6)&(water.contrast==row.contrast)]
        else:
            x=s.loc[(s.seq==(row.group if row.panel=='5c' else 'WFD'))&(s.probe_nm==.14)&(s.difference==row.contrast)]
        v=vals(x.sort_values('start')[row.field])*row.multiplier
        eq(v,[getattr(row,'packing'+str(k+1)) for k in range(row.n)])
        d=t.ppf(.975,row.n-1)*v.std(ddof=1)/math.sqrt(row.n)
        bounds=[v.mean()-d,v.mean()+d] if row.panel=='5a' else [min(v),max(v)]
        eq([v.mean(),*bounds],[row.mean,row.low,row.high])
    # Same frames for the two geometric measures. Preserve area and path denominators.
    keys=['seq','arm','start','probe_nm']
    names=['aro_self','aro_full','aro_buried','aro_share_pct','total_full','aro_minus_other_buried_pp']
    raw=raw.merge(arms[['uid']+keys],on=['uid','probe_nm'],validate='many_to_one')
    assert len(raw)==39600
    full=raw.groupby(keys)[names].mean().sort_index()
    eq(full,arms.set_index(keys)[names].sort_index())
    sf=raw[(raw.time_ns-50.5)%10==0]
    assert sf.groupby(keys).size().eq(30).all() and sf.time_ns.max()==340.5
    ss=sf.groupby(keys)[names].mean()

    delta=read('cross/sameframes.tsv')
    rr=read('cross/runs.tsv')
    pp=read('cross/pairs.tsv')
    assert len(delta)==84 and len(pp)==351 and len(rr)==540
    assert ((rr.trials>=rr.s)&(rr.s>=rr.a)&(rr.a>=0)).all()
    eq(rr.S,rr.s/rr.trials*100); eq(rr.A,rr.a/rr.trials*100)
    tab=rr.set_index(['seq','mode','start','probe','cut_nm'])
    for row in pp.itertuples():
        k=row.seq,row.mode,row.start,row.probe,row.cut_nm
        ref=row.seq,'A',row.start,row.probe,row.cut_nm
        eq(tab.loc[k,['S','A']]-tab.loc[ref,['S','A']],[row.S,row.A])
    disp=[]
    for r in delta.itertuples():
        q=full if r.frames==300 else ss
        b0=(r.seq,'A',r.start,r.probe_nm)
        b1=(r.seq,r.mode,r.start,r.probe_nm)
        eq(q.loc[b1]-q.loc[b0],[getattr(r,f) for f in names])
        if r.frames==30 and r.probe_nm==.14:
            rec={'seq':r.seq,'mode':r.mode,'start':r.start}
            for srcidx,tag in [(b0,'before'),(b1,'after')]:
                for k in names:rec[k+'_'+tag]=q.loc[srcidx,k]
                v=tab.loc[(r.seq,srcidx[1],r.start,'fixed_WFD',.4)]
                for k in ['S','A','s','a','trials']:rec[k+'_'+tag]=v[k]
            for k in names+['S','A']:rec['d_'+k]=rec[k+'_after']-rec[k+'_before']
            disp.append(rec)
    save('data/figure4_sameframes.tsv',disp)
    z=pd.DataFrame(disp)
    assert len(z)==21 and set(z[z['mode']=='OFF'].seq)=={'WDF','WKW','FKF'}
    paired=z.loc[z['mode']=='OFF'].sort_values(['seq','start'])
    assert paired.groupby('seq').start.apply(list).tolist()==[[1,2,3]]*3
    assert (paired.loc[paired.seq=='WKW','d_S']<0).all()
    eq(np.sign(paired.loc[paired.seq=='WKW','d_A']),[-1,1,-1])
    assert (paired.loc[paired.seq=='FKF','d_S']<0).all()
    assert (paired.loc[paired.seq=='FKF','d_A']>0).all()
    assert (z.loc[z['mode']=='H',['d_S','d_A','d_aro_self','d_aro_full']]<0).all().all()
    return original,paired

def paired_plot(p,rows):
    columns=['WKW','FKF','WDF']
    top=[262,391]
    axes=[('c','Δ Aromatic SASA\n(nm² per peptide)',(-.135,.075),[-.12,-.06,0,.06],
           ('d_aro_self','d_aro_full')),
          ('d','Δ Open paths for a\nWFD probe (pp)',(-.23,.13),[-.2,-.1,0,.1],
           ('d_S','d_A'))]
    h=105
    span=130
    x0=62
    spacing=151
    for i,seq in enumerate(columns):
        p.txt(x0+i*spacing+span/2,248,seq,9.65,bold=True)
    for j,(panel,lab,lim,ticks,fields) in enumerate(axes):
        p.letter(4,top[j]+1,panel)
        p.txt(15,top[j]+h/2,lab,8.75,rotation=90,rotation_mode='anchor',linespacing=1.12)
        for i,seq in enumerate(columns):
            v=vals(rows.loc[rows.seq==seq,list(fields)])
            assert v.shape==(3,2) and lim[0]<v.min() and v.max()<lim[1]
            a=p.ax(panel+str(i),x0+i*spacing,top[j],span,h)
            a.set(xlim=(0,1),ylim=lim,yticks=ticks,xticks=[])
            a.spines['bottom'].set_visible(False)
            if i:
                a.spines['left'].set_visible(False)
                a.tick_params(left=False,labelleft=False)
            else:
                a.set_yticklabels(['0' if t==0 else f'{t:+.{2-j}f}'.replace('-','−') for t in ticks])
            for t in ticks:
                a.axhline(t,color=mid if t==0 else light,lw=.86 if t==0 else .48,zorder=0)
            xx=np.array([.18,.82])
            offsets=np.array([-10,-4,8,2])
            assert np.diff(np.sort(offsets)).min()>5
            for k,pair in enumerate(v):
                xs=xx+offsets[k]/span
                a.plot(xs,pair,color='#84A7BA',lw=1.05,zorder=2)
                a.plot(xs,pair,'o',ms=3.35,mec='#698CA3',mew=.85,mfc='white',zorder=4)
            a.plot(xx+offsets[3]/span,v.mean(axis=0),color=ink,lw=2.05,marker='o',ms=5.1,
                   mec=ink,mew=.55,mfc=ink,zorder=3)
            if j==1:
                for x,t in zip(xx,('Target alone','In assembly')):
                    p.txt(x0+i*spacing+span*x,508,t,8.8,mid)


def fig4():
    orig,allp=prep5()
    p=Plate(520)
    p.txt(5,10,'WFD',9.6,bold=True,ha='left')
    p.txt(36,10,'Trp–Phe torsion: 5 − 25 kJ/mol',8.8,ha='left')
    p.txt(173,10,'6 packings',8.8,mid,'left')
    p.txt(286,10,'Target spacing',8.8,mid,'left')
    key(p,361,10,blue,'o','0.95 nm')
    key(p,441,10,rust,'s','0.80 nm')
    p.letter(4,35,'a')
    p.letter(290,35,'b')
    p.txt(114,35,'Δ Water beads per peptide bead',9.15,bold=True)
    p.txt(402,35,'Δ SASA in assembly (nm² per peptide)',9.15,bold=True)
    top,h=50,113
    p.txt(248,top+27,'Trp + Phe\npooled',8.7,mid,'right',linespacing=1.17)
    p.txt(265,top+13.5,'Trp',8.9,mid,'left')
    p.txt(265,top+40.5,'Phe',8.9,mid,'left')
    p.line(256,top+10,256,top+44)
    for y in (top+54,top+83.5):
        p.line(11,y,493,color='#D3DFE5',width=.6)
    p.txt(253,top+68.75,'Backbone',8.9,mid)
    p.txt(253,top+98.25,'Asp',8.9,mid)
    w=192
    for j,(x,groups,lim,ticks,interval) in enumerate([
        (12,[('aromatic',27),('BB',68.75),('Asp',98.25)],(-.55,.55),[-.5,-.25,0,.25,.5],'Mean and paired 95% CI'),
        (301,[('W',13.5),('F',40.5),('BB',68.75),('D',98.25)],(-.165,.115),[-.15,-.10,-.05,0,.05,.10],'Mean and range')]):
        a=p.ax('ab'[j],x,top,w,h)
        grid(a,lim,ticks,h)
        a.set_xticklabels(['0' if z==0 else f'{z:+.2f}'.replace('-','−') for z in ticks])
        for g,y in groups:
            for k,band in enumerate(['F','N']):
                part=orig[(orig.panel==('5a','5b')[j])&(orig.group==g)&orig.contrast.str.startswith(band)]
                assert len(part)==1
                r=part.iloc[0]
                assert r.low<=r['mean']<=r.high and r.n==6
                color=[blue,rust][k]
                marker=['o','s'][k]
                y0=y+[-5.2,5.2][k]
                a.plot([0,r['mean']],[y0,y0],color=color,alpha=.22,lw=2.6,
                       solid_capstyle='butt',zorder=1.5)
                a.plot(r['mean'],y0,marker=marker,ms=5.5 if k==0 else 4.95,
                       color=color,mec=color,mew=.55,zorder=3)
                a.plot([r.low,r.high],[y0,y0],color=ink,lw=1.0,solid_capstyle='butt',zorder=4)
                if j==0:
                    a.vlines([r.low,r.high],y0-2.8,y0+2.8,color=ink,lw=.85,zorder=4)
        p.txt(x+w/2,191,interval,8.6,mid)
    p.line(4,206,500,color=mid,width=.7)
    p.txt(5,222,'No spacing restraint',9.1,bold=True,ha='left')
    p.txt(103,222,'Both torsions: removed − retained',8.8,ha='left')
    for x,c,weight,ms,fill,lab in [(317,ink,2,5.1,ink,'Mean'),
                (386,'#779EB5',1,3.6,'white','3 paired packings')]:
        p.line(x,222,x+16,color=c,width=weight)
        p.line(x+8,222,x+8,color=c,width=0,marker='o',ms=ms,mfc=fill,mec=c,mew=.8)
        p.txt(x+23,222,lab,8.7,ha='left')
    paired_plot(p,allp)
    p.export(4,[['a','b'],['c0','c1','c2'],['d0','d1','d2']],
             [[f'c{i}',f'd{i}'] for i in range(3)])


if __name__=='__main__':
    assert __debug__
    fig4()
