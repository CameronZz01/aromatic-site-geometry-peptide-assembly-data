"""Draw Figures 7 and S29."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

import numpy as np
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
        self.f.savefig(F/(tag+'.svg'),facecolor='white')
        self.f.savefig(F/(tag+'.pdf'),facecolor='white',metadata={'CreationDate':None})
        self.f.savefig(F/(tag+'.png'),dpi=600,facecolor='white')
        plt.close(self.f)
def grid(ax,xlim,ticks,span,zero=True):
    ax.set(xlim=xlim,xticks=ticks,ylim=(span,0),yticks=[])
    ax.spines['left'].set_visible(False)
    ax.set_axisbelow(True);ax.grid(axis='x',color=light,lw=.55)
    if zero: ax.axvline(0,color=mid,lw=.85,zorder=1)
import pandas as pd
def read(p):return pd.read_csv(D.parents[1]/p,sep='\t',float_precision='round_trip')
def vals(x):return np.asarray(x,dtype=float)
def eq(x,y,tol=1e-9):np.testing.assert_allclose(x,y,rtol=0,atol=tol)
def prep3():
    a=read('paper2_manuscript_v0.29.1/assets/data/aggregation_propensity.tsv')
    g=read('paper2_manuscript_v0.29.1/source/plot23/data/figure3a_packings.tsv')
    main=read('paper2_manuscript_v0.29.1/source/s16/display.tsv')
    secondary=read('paper2_manuscript_v0.29.1/source/s16/sensitivity.tsv')
    g['arm']=g.aromatic_term.map({'retained':'A','removed':'H'})
    eq(g.largest_pct+g.other_clusters_pct+g.isolated_pct,100)
    z=g.rename(columns={'packing':'start'}).merge(a,on=['sequence','beads','arm','start'],validate='one_to_one')
    assert len(z)==len(g)==30 and len(main)==len(secondary)==12
    for p in ['0.14','0.191']:
        eq(a['sasa_first_'+p]/a['sasa_window_'+p],a['AP_'+p])
    allpairs=[]
    for (seq,setting),v in z.groupby(['sequence','beads']):
        s1,s2=[v[v.arm==arm].sort_values('start') for arm in ['A','H']]
        assert list(s1.start)==list(s2.start)==[1,2,3]
        orig,removed=vals(s1['AP_0.14']),vals(s2['AP_0.14'])
        before,after=vals(s1.largest_pct),vals(s2.largest_pct)
        common=vals(s1['sasa_first_0.14'])/vals(s2['sasa_window_0.14'])
        alt=vals(s2['AP_0.191'])-vals(s1['AP_0.191'])
        def select(df):
            return df[(df.sequence==seq)&(df.beads==setting)&(df.removed=='aromatic term')].iloc[0]
        m=select(main);s=select(secondary)
        eq([orig.mean(),removed.mean(),before.mean(),after.mean()],[m.AP_before,m.AP_after,m.largest_before,m.largest_after],1e-7)
        eq([np.mean(after-before),np.mean(removed-orig),np.mean(common-orig),alt.mean()],[s.G_pp,s.dAP,s.dAP_reference_A,s.dAP_probe_0191],1e-7)
        for j in range(3):
            allpairs.append(dict(seq=seq,beads=setting,start=j+1,AP_A=orig[j],AP_H=removed[j],AP_H_common=common[j],
                dAP=removed[j]-orig[j],dAP_common=common[j]-orig[j],dAP_0191=alt[j],
                G_A=before[j],G_H=after[j],dG_pp=after[j]-before[j]))
    save('data/figure7_pairs.tsv',allpairs)
    x=pd.DataFrame(allpairs)
    y=x[x.beads=='adapted']
    assert (y.dG_pp<0).all() and ((y.dAP>0)==(y.seq=='FFK')).all()
    ff=y[y.seq=='FFK']
    assert (ff[['dAP','dAP_common','dAP_0191']]>0).all().all()

    net=read('paper2_manuscript_v0.25.6/revision/network252/mode0_1_0.tsv')
    net=net[net.model=='adapted']
    assert len(net)==5400
    eq(net.isolates+net.n2to7+net.n8to59+net.n60plus,net.N)
    extra=read(D/'data/KWW_frames.tsv')
    assert len(extra)==1800 and set(extra.seq)=={'KWW'}
    data=pd.concat([net[extra.columns],extra],ignore_index=True)
    assert (data.model=='adapted').all() and len(data)==7200
    assert set(data.seq)==set(ORDER)
    assert (data['first']>=60).all() and (data.n60plus>=data['first']).all()
    assert (data.n60plus<=data.N).all() and (data['first']>=data.second).all()
    parts=[]
    for (seq,arm,i),r in data.groupby(['seq','arm','start']):
        assert sorted(r.t)==list(range(50,350))
        N=1200 if seq in ('KFF','FFK') else 600
        assert (r.N==N).all()
        item=y.loc[(y.seq==seq)&(y.start==i)].iloc[0]
        largest=r['first'].sum()
        large=r.n60plus.sum()
        norm=N*300
        eq(100*largest/norm,item['G_'+arm],1e-7)
        parts.append(dict(seq=seq,arm=arm,start=i,N=N,AP=item["AP_"+arm],
            largest=100*largest/norm,other60=100*(large-largest)/norm,
            smaller=100*(norm-large)/norm,total60=100*large/norm))
    out=pd.DataFrame(parts)
    assert len(out)==24
    eq(out.largest+out.other60+out.smaller,100)
    out.to_csv(D/'data/figure7_by_packing.tsv',sep='\t',index=False)
    summary=out.groupby(['seq','arm'])[['AP','largest','other60','smaller','total60']].mean()
    summary=summary.reindex(pd.MultiIndex.from_product([ORDER,['A','H']],names=['seq','arm']))
    eq(summary.total60,[95.87,85.79,96.46,76.52,98.76,95.16,97.14,91.60],.005)
    eq(summary.loc[('KFF','H'),'other60'],48.103241,1e-5)
    eq(summary.loc[('FFK','H'),'other60'],48.110556,1e-5)
    summary.to_csv(D/'data/figure7_means.tsv',sep='\t')
    return y,summary

ORDER=('WFD','KWW','KFF','FFK')
ref='#626E77'
marks={'WFD':('o',4.6,ref,'white'),'KWW':('^',5.3,ref,'white'),
       'KFF':('s',6.75,'#176791','#176791'),'FFK':('D',6.75,'#BE4C22','#BE4C22')}
colors=[ink,'#78B7C9','#DEE6ED']

def legend(p,y):
    for x,col,label in zip([114,216,376],colors,['Largest cluster','Other clusters ≥60 peptides','<60 or unclustered']):
        p.line(x,y,x+12,color=col,width=7,solid_capstyle='butt')
        p.txt(x+17,y,label,8.7,ha='left')

def block(p,pid,top,seqs,summary,header_gap=15):
    height=138
    ax=p.ax(pid,114,top,375,height)
    grid(ax,(0,100),[0,25,50,75,100],height,False)
    ax.grid(False)
    p.txt(92,top-header_gap,'AP',8.8,mid,bold=True)
    p.line(6,top+69,489,color=light)
    for j,seq in enumerate(seqs):
        y=34+j*70
        col=marks[seq][2]
        p.txt(5,top+y,seq,9.6,col,ha='left',bold=True)
        for i,arm in enumerate(['A','H']):
            row=summary.loc[(seq,arm)]
            yc=y+(-14 if i==0 else 14)
            p.txt(33,top+yc,['Retained','Removed'][i],8.8,ink,'left')
            p.txt(92,top+yc,f'{row.AP:.2f}',9.25,ink,bold=False)
            left=0
            for h,k in enumerate(['largest','other60','smaller']):
                w=float(row[k])
                assert 0<=w<=100
                if w>0:
                    ax.barh(yc,w,left=left,height=20,color=colors[h])
                    if w>=4.6:
                        ax.text(left+w/2,yc,f'{w:.1f}',ha='center',va='center',fontsize=8.6 if w<6 else 9.2,
                                color=ink if h else 'white',weight='bold')
                left+=w
            eq(left,100)
    p.txt(301.5,top+163,'Peptides in the box (%)',9.1)

def joint(full,summary):
    p=Plate(454)
    p.letter(4,12,'a')
    p.txt(52,12,'Aromatic torsion removed − retained',9,ink,'left',True)
    ax=p.ax('a',114,29,375,175)
    ax.set(xlim=(-1,.36),ylim=(-82,3),xticks=[-1,-.8,-.6,-.4,-.2,0,.2],yticks=[-80,-60,-40,-20,0])
    ax.axvspan(-1,0,color='#F2F7FA',lw=0,zorder=0)
    ax.axvspan(0,.36,color='#FFF5EE',lw=0,zorder=0)
    ax.set_axisbelow(True)
    ax.grid(color='#D7E1E7',lw=.45)
    ax.axvline(0,color=mid,lw=.9)
    ax.axhline(0,color=mid,lw=.85)
    p.txt(43,116,'Change in\nlargest-cluster\nfraction (pp)',9.2,ink,linespacing=1.35)
    p.txt(301,228,'Change in aggregation propensity (AP)',9.1)
    for i,seq in enumerate(('KFF','FFK','WFD','KWW')):
        mk,size,edge,fc=marks[seq]
        v=full.loc[full.seq==seq].sort_values('start')
        assert len(v)==3 and v.dAP.between(-1,.36).all() and v.dG_pp.between(-82,3).all()
        params=dict(marker=mk,mec=edge,mfc=fc,ms=size,mew=(.45 if i<2 else 1.05),linestyle='none')
        ax.plot(v.dAP,v.dG_pp,zorder=(5 if i<2 else 6),**params)
        if i>=2:
            x=388+63*(i-2)
            p.line(x,12,x,width=0,**params)
            p.txt(x+8,12,seq,8.9,edge,'left',False)
    near=full.loc[full.seq.isin(('WFD','KFF')) & (full.start==3),['dAP','dG_pp']]
    actual=ax.transData.transform(near.to_numpy())*72/p.f.dpi
    assert np.linalg.norm(actual[0]-actual[1]) < .6
    ax.annotate('WFD',xy=near.loc[full.loc[near.index,'seq']=='WFD'].iloc[0].to_numpy(),xytext=(-.292,-51.5),
                arrowprops=dict(arrowstyle='-',lw=.60,color=ref,shrinkA=1.4,shrinkB=5.1),
                color=ref,fontsize=8.15,ha='center',va='center',annotation_clip=False)
    for seq,x,y in [('KFF',-.100,-32.),('FFK',.249,-32.)]:
        ax.text(x,y,seq,ha='center',va='center',color=marks[seq][2],
                fontsize=10.6,weight='bold',zorder=8)
    p.line(4,244,500)
    p.letter(4,265,'b')
    legend(p,265)
    block(p,'b',280,('KFF','FFK'),summary)
    p.export('7',[],[['a','b']])

def supplement(summary):
    p=Plate(453)
    legend(p,13)
    for letter,top,size,pair in [('a',57,'600 peptides per box',ORDER[:2]),('b',271,'1,200 peptides per box',ORDER[2:])]:
        p.letter(4,top-23,letter)
        p.txt(23,top-23,size,9.35,ink,ha='left',bold=True)
        block(p,letter,top,pair,summary,header_gap=7)
    p.line(4,234,500)
    p.export('S29',[],[['a','b']])

if __name__=='__main__':
    full,summary=prep3()
    joint(full,summary)
    supplement(summary)
