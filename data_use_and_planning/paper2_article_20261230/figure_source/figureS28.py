"""Draw Figure S28."""
from pathlib import Path
import sys, csv, json, hashlib, subprocess as sp, math
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from PIL import Image
from scipy.stats import t
import numpy as np
import pymupdf
from audit_panel_alignment import require_matplotlib_panel_alignment
D=Path(__file__).resolve().parent
Q=D/'qa'; Q.mkdir(exist_ok=True)
F=D.parent/'figures'; F.mkdir(exist_ok=True)


ink='#192F41'; mid='#425C70'; rule='#C3D2DB'; light='#DFE7EC'
blue='#176791'; rust='#B54D23'; W=504
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
    'font.size':8.6, 'svg.fonttype':'none','svg.hashsalt':'peptide-review','pdf.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':mid,
    'text.color':ink, 'axes.labelcolor':ink,'xtick.color':mid,'ytick.color':mid,
    'xtick.labelsize':8.1,'ytick.labelsize':8.1,'xtick.major.size':2.6,
    'ytick.major.size':2.6,'xtick.major.pad':2.5,'ytick.major.pad':2.5,
    'xtick.major.width':.6,'ytick.major.width':.6,'legend.frameon':False})
font_manager.findfont("Arial",fallback_to_default=False)
def rows(file):
    with file.open() as stream: return list(csv.DictReader(stream,delimiter='\t'))
def save(name,data):
    with (D/name).open('w') as stream:
        w=csv.DictWriter(stream,fieldnames=list(data[0]),delimiter='\t')
        w.writeheader();w.writerows(data)
def signed(x,d=2):
    return f'{x:+.{d}f}'.replace('-','−')
def audit(args,path):
    result=sp.run([sys.executable,'-B','-m',*map(str,args)],capture_output=True,text=True)
    (Q/path).write_text(result.stdout+result.stderr)
    print(path,result.returncode,result.stdout[:125])
    return result.returncode
class Plate:
    def __init__(self,h):
        self.h=h;self.f=plt.figure(figsize=(7,h/72),dpi=300);self.axes={}
    def ax(self,key,x,y,w,h):
        ax=self.f.add_axes([x/W,1-(y+h)/self.h,w/W,h/self.h])
        self.axes[key]=ax
        return ax
    def txt(self,x,y,label,sz=8.7,col=ink,ha='center',bold=False,**kw):
        self.f.text(x/W,1-y/self.h,label,fontsize=sz,color=col,ha=ha,va='center',
                    fontweight='bold' if bold else 'normal',**kw)
    def letter(self,x,y,c):
        self.txt(x,y,c,11.7,ha='left',bold=True)
    def line(self,x,y,x2,y2=None,color=rule,width=.6,**kw):
        self.f.add_artist(Line2D([x/W,x2/W],[1-y/self.h,1-(y if y2 is None else y2)/self.h],
                              color=color,lw=width,transform=self.f.transFigure,**kw))
    def export(self,n,rg,cg=()):
        tag=f'figure{n}'
        self.f.canvas.draw()
        require_matplotlib_panel_alignment(self.f,axes=list(self.axes.values()),panel_ids=list(self.axes),
          row_groups=rg,column_groups=list(cg),require_panel_labels=False,strict=True,
          tolerance_pt=1.5,gutter_tolerance_pt=1.5,json_out=str(Q/(tag+'.alignment.json')),
          overlay_svg=str(Q/(tag+'.alignment.svg')))
        for ext in ['svg','pdf','png']:
            self.f.savefig(F/(tag+'.'+ext),dpi=600,facecolor='white')
        pdf=F/(tag+'.pdf')
        statuses=[audit(['audit_figure_collisions',pdf,'--json-out',Q/(tag+'.collision.json'),
                '--overlay-pdf',Q/(tag+'.check.pdf')],tag+'.collision.txt'),
                audit(['audit_pdf_text',pdf,'--min-pt','8','--json'],tag+'.type.json')]
        with pymupdf.open(pdf) as doc:
            for mult,clr,ext in [(2,pymupdf.csRGB,'.png'),(1.4,pymupdf.csGRAY,'.gray.png')]:
                doc[0].get_pixmap(matrix=pymupdf.Matrix(mult,mult),colorspace=clr).save(Q/(tag+ext))
        assert not any(statuses),statuses
        plt.close(self.f)
def grid(ax,xlim,ticks,span,zero=True):
    ax.set(xlim=xlim,xticks=ticks,ylim=(span,0),yticks=[])
    ax.spines['left'].set_visible(False)
    ax.set_axisbelow(True);ax.grid(axis='x',color=light,lw=.55)
    if zero: ax.axvline(0,color=mid,lw=.85,zorder=1)
def whisk(ax,v,lo,hi,y,color,marker='D',hollow=False):
    assert lo<=v<=hi
    ax.errorbar([v],[y],xerr=[[v-lo],[hi-v]],fmt=marker,ms=5.1,mew=1,mec=color,
                mfc='white' if hollow else color,color=color,elinewidth=1.25,capsize=2.3,zorder=4)

import pandas as pd
M29=D.parents[1]/'paper2_manuscript_v0.29.1'
def read(p):return pd.read_csv((D/'data' if p.startswith('cross/') else M29)/p,sep='\t',float_precision='round_trip')
def vals(x):return np.asarray(x,dtype=float)
def eq(x,y,tol=1e-9):np.testing.assert_allclose(x,y,rtol=0,atol=tol)
def key(p,x,y,c,mark,label,open_=False):
    p.line(x,y,x,color=c,width=0,marker=mark,ms=5.3,mec=c,mew=.9,mfc='white' if open_ else c)
    p.txt(x+7,y,label,8.6,ha='left')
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
    save('qa/figureS28_sameframes.tsv',disp)
    z=pd.DataFrame(disp)
    assert len(z)==21 and set(z[z['mode']=='OFF'].seq)=={'WDF','WKW','FKF'}
    assert ((z[z.seq=='WKW'].d_A>0).sum()==1 and (z[z.seq=='FKF'].d_A>0).sum()==3)
    assert (z.loc[z['mode']=='H',['d_S','d_A','d_aro_self','d_aro_full']]<0).all().all()
    return original,z
def figS():
    p=Plate(412)
    p.letter(4,12,'a')
    p.txt(22,12,'WFD',9.3,bold=True,ha='left')
    p.txt(61,12,'Target spacing:',8.6,mid,'left')
    for x,c,m,l in [(136,ink,'D','Unrestrained (3 packings)'),(268,blue,'o','0.95 nm (6 packings)'),(381,rust,'s','0.80 nm (6 packings)')]:key(p,x,12,c,m,l)
    free=read('source/plot23/data/figure3b_packings.tsv')
    held=read('source/plot23/data/figure3c_packings.tsv')
    assert len(free)==12 and len(held)==24
    check=[]
    for j,(field,label,lim,yt) in enumerate([('spacing_nm','Ring spacing (nm)',(.5,1.2),[.6,.8,1.,1.2]),
        ('sharing_pct','Sharing fraction (%)',(0,40),[0,10,20,30,40]),
        ('largest_pct','Largest cluster (%)',(0,102),[0,25,50,75,100])]):
        x=40+j*164;w=130
        p.txt(x+w/2,40,label,8.8,bold=True)
        a=p.ax('a'+str(j),x,55,w,118)
        a.set(xlim=(-.5,8.5),ylim=lim,yticks=yt,xticks=[0,1,2,3,4.75,5.75,7,8],
              xticklabels=['75','25','5','0','25','5','25','5'])
        a.set_axisbelow(True);a.grid(axis='y',lw=.55,color=light)
        for loc in [3.875,6.375]:a.axvline(loc,color=rule,lw=.6,ls=(0,(2,2)))
        for m,(ds,locs,col,marker) in enumerate([(free,[0,1,2,3],ink,'D'),(held[held.target_nm==.95],[4.75,5.75],blue,'o'),(held[held.target_nm==.8],[7,8],rust,'s')]):
            kk=[75,25,5,0] if not m else [25,5]
            v=ds.pivot(index='packing',columns='coefficient_kJ_per_mol',values=field)[kk].to_numpy()
            assert v.shape==(6 if m else 3,len(kk)) and np.all((v>lim[0])&(v<lim[1]))
            for st in v:a.plot(locs,st,c=col,lw=.7,alpha=.38)
            a.plot(locs,v.mean(0),marker=marker,c=col,ms=4.6,lw=1.6)
            check.append(dict(measure=field,target=['free',.95,.8][m],mean_diff_5_minus_25=np.mean(v[:,kk.index(5)]-v[:,kk.index(25)])))
    save('data/figureS28_series.tsv',check)
    p.txt(269,200,'Trp–Phe torsion coefficient (kJ/mol)',8.8)
    p.line(4,218,500)

    p.letter(4,233,'b')
    p.txt(22,233,'Aromatic torsion removed − retained',8.6,ha='left')
    p.txt(496,233,'3 packings · mean and range',8.6,mid,'right')
    orig=prep5()[0]
    for j,(field,label,c,marker) in enumerate([('aro_self','Target alone',mid,'s'),('aro_buried','Neighbor contribution',blue,'o'),('aro_full','In assembly',ink,'D')]):
        x=44+156*j
        p.txt(x+65,255,label,8.9,bold=True)
        if j:p.txt(x-13,255,'+' if j==1 else '=',11,bold=True)
        a=p.ax('b'+str(j),x,269,130,102)
        grid(a,(-.81,.46),[-.8,-.4,0,.4],102)
        for i,seq in enumerate(['WFD','KWW','KFF','FFK']):
            r=orig[(orig.panel=='5c')&(orig.group==seq)&(orig.field==field)].iloc[0]
            y=(i+.5)*25.5
            if not j:p.txt(36,269+y,seq,8.6,ha='right',bold=True)
            if i:a.axhline(i*25.5,color=light,lw=.5)
            a.barh(y,r['mean'],height=5,color=c,alpha=.22)
            whisk(a,r['mean'],r.low,r.high,y,c,marker,j==0)
    p.txt(265,402,'Change in aromatic SASA (nm² per peptide)',8.85)
    p.export('S28',[[f'{q}{i}' for i in range(3)] for q in 'ab'])

if __name__=='__main__':
    assert __debug__
    assert audit(['validate_figure',__file__,'--json'],'source.json')==0
    figS()
