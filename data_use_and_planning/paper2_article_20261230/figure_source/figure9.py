"""Draw Figure 9."""
from pathlib import Path
from alignment import check
import csv, math
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
from matplotlib.patches import FancyBboxPatch
D=Path(__file__).resolve().parent
Q=D/'qa'; Q.mkdir(exist_ok=True)
F=D.parent/'figures'; F.mkdir(exist_ok=True)
CHAIN=D.parents[1]/'paper2_manuscript_v0.29.1'/'source/fig48'
ink='#192F41'; mid='#425C70'; rule='#C3D2DB'; light='#DFE7EC'
blue='#176791'; rust='#B54D23'; W=504
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
    'font.size':8.6, 'svg.fonttype':'none','svg.hashsalt':'peptide-review','pdf.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':mid,
    'text.color':ink, 'axes.labelcolor':ink,'xtick.color':mid,'ytick.color':mid,
    'xtick.labelsize':8.25,'ytick.labelsize':8.25,'xtick.major.size':2.6,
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

    def export(self, variant):
        tag = '9'+variant
        for a in self.axes.values():
            a.tick_params(axis='x',pad=3.2)
        self.f.canvas.draw()
        groups = [['a0','a1','a2'],[k for k in self.axes if k[0]=='b'],['c','d']]
        for group in groups:
            edges=[self.axes[k].get_position().bounds[1::2] for k in group]
            np.testing.assert_allclose(edges,[edges[0]]*len(edges))
        check(self.f,tag,self.axes,groups)
        for suffix in ('.svg','.pdf','.png'):
            self.f.savefig(F/('figure'+tag+suffix),dpi=600,facecolor='white')
        plt.close(self.f)

    def sequence(self,center,y,seq,col):
        for i,aa in enumerate(seq):
            x=center+10.85*(i-2)
            active=aa in 'FW'
            if active:
                self.f.add_artist(FancyBboxPatch(((x-5.1)/W,1-(y+6.45)/self.h),
                    10.2/W,12.9/self.h,boxstyle='round,pad=0,rounding_size=0.003',
                    facecolor=col,edgecolor='none',transform=self.f.transFigure,zorder=1))
            self.txt(x,y,aa,9.0,'white' if active else mid,bold=active,zorder=4)
def grid(ax,xlim,ticks,span,zero=True):
    ax.set(xlim=xlim,xticks=ticks,ylim=(span,0),yticks=[])
    ax.spines['left'].set_visible(False)
    ax.set_axisbelow(True);ax.grid(axis='x',color=light,lw=.55)
    if zero: ax.axvline(0,color=mid,lw=.85,zorder=1)
GROUPS=[('KFF',4),('KFF',5),('KFF',7),('KWW',5),('KWW',7),('WFD',5),('WFD',7)]
COLS={'KFF':blue,'KWW':rust,'WFD':ink}
MODELS={'M3':'Adapted Martini 3','M2':'Martini 2.1'}

def source_audit(out,raw):
    counts=[]; identities=[]; paired={}
    for j,m in enumerate(MODELS):
        for i,(fam,length) in enumerate(GROUPS):
            rr=[r for r in out if r['model']==m and r['family']==fam and int(r['length'])==length]
            k=sum(r['U_higher_minus_lower_sharing']>0 for r in rr)
            assert len(rr)==[8,4,4,4,4,2,2][i] and k==[[8,4,4,0,0,1,0],[0,4,3,0,0,2,0]][j][i]
            counts.append(dict(model=m,core=fam,length=length,positive=k,total=len(rr)))
            for r in rr:
                first,second=r['one_three'],r['adjacent']
                foo=first,second,r['peptides']
                assert m not in paired.setdefault(foo,{})
                paired[foo][m]=r
                rev=r['O_pp']<0
                assert rev==(m=='M2' and length==4)
                if rev: first,second=second,first
                identities.append(dict(**r,higher_share=first,lower_share=second,
                                       contrast='Adjacent' if rev else 'Spaced',
                                       positive=int(r['U_higher_minus_lower_sharing']>0)))
    assert len(paired)==28 and len(identities)==56
    save('qa/figure9_choices.tsv',identities)
    save('qa/figure9_counts.tsv',counts)
    # The plotted chemical order and the separate high-share selection rule.
    panel=[];checks=[]
    for win,expected in [('main',[26,20,17,17,17,9]),('late',[23,20,15,20,15,12])]:
        batch=[]
        for key,paired_rows in paired.items():
            r=paired_rows['M3']
            row=dict(window=win, family=r['family'],length=r['length'],
                     spaced=key[0],adjacent=key[1],peptides=key[2])
            for m in MODELS:
                src,=[z for z in raw if z['model']==m and
                      (z['one_three'],z['adjacent'],z['peptides'])==key]
                u=float(src['U_'+win]);o=100*float(src['O_'+win])
                assert o*u!=0
                if win=='main': assert u==paired_rows[m]['U'] and o==paired_rows[m]['O_pp']
                row.update({m+'_U':u,m+'_sharing_pp':o,m+'_select_spaced':int(u>0),
                            m+'_share_agrees':int(o*u>0)})
            for field in ['U','sharing_pp']:
                row['same_'+field]=int(row['M3_'+field]*row['M2_'+field]>0)
            batch.append(row)
        fields=['same_U','same_sharing_pp','M3_select_spaced','M2_select_spaced','M3_share_agrees','M2_share_agrees']
        tally=[sum(a[f] for a in batch) for f in fields]
        assert tally==expected and all(a['same_U'] and a['M3_U']>0 and not a['same_sharing_pp']
                                      for a in batch if a['length']=='4')
        checks.append(dict(window=win,comparisons=len(batch),**dict(zip(fields,tally))))
        panel.extend(batch)
    save('qa/figure9_fixed_order.tsv',panel)
    save('qa/figure9_window_counts.tsv',checks)
    return paired

def family_ranges(p,pairs):
    col={'M3':'#1E425C','M2':'#00857F'}
    p.txt(253,127,'Min–max',8.65,mid,'right')
    for m,x in zip(MODELS,[270,397]):
        p.line(x,127,x+15,color=col[m],width=4.2,solid_capstyle='butt')
        p.txt(x+20,127,MODELS[m],8.7,ink,'left')
    top,h=160,195
    levels=(13,39,65,96,122,153,179)
    specs=[('O_pp','Sharing fraction (pp)',87,(-14,40),[-10,0,10,20,30,40]),
           ('U','Distinct partners / peptide',304,(-1.35,2.55),[-1,0,1,2])]
    p.txt(24,148,'Family',8.6,bold=True)
    p.txt(63,148,'Length',8.6,bold=True)
    for at in (80.5,137.5):
        p.line(4,top+at,500,color=rule,width=.55)
    for name,l,r in [('KFF',0,2),('KWW',3,4),('WFD',5,6)]:
        p.txt(24,top+(levels[l]+levels[r])/2,name,9.2,bold=True)
    for (_,length),at in zip(GROUPS,levels):
        p.txt(63,top+at,str(length),9.1)
    report=[]
    for j,(field,label,x,lim,ticks) in enumerate(specs):
        p.txt(x+96,148,label,8.9,bold=True)
        a=p.ax('b'+str(j),x,top,192,h)
        grid(a,lim,ticks,h)
        breaks=[]
        for i,((family,length),at) in enumerate(zip(GROUPS,levels)):
            for m,offset in zip(MODELS,[-4.35,4.35]):
                values=[v[m][field] for v in pairs.values() if v[m]['family']==family
                        and int(v[m]['length'])==length]
                pos=sum(v>0 for v in values)
                n=len(values)
                assert n==[8,4,4,4,4,2,2][i]
                if field=='U':
                    assert pos==dict(M3=[8,4,4,0,0,1,0],M2=[8,4,3,0,0,2,0])[m][i]
                else:
                    assert pos==(0 if m=='M2' and length==4 else n)
                lo,hi=min(values),max(values)
                report.append(dict(family=family,length=length,model=m,metric=field,
                                   n=n,positive=pos,low=lo,high=hi))
                y=at+offset
                a.barh(y,hi-lo,left=lo,height=3.9,color=col[m],edgecolor=col[m],lw=.55,zorder=3)
                if lo<0<hi:
                    breaks.append(y)
                    a.annotate(f'{pos} of {n} positive',(hi,y),xytext=(6,0),textcoords='offset points',
                               va='center',ha='left',color=ink,fontsize=8.35)
        if breaks:
            assert field=='U' and len(breaks)==2
            a.xaxis.get_gridlines()[ticks.index(1)].set_visible(False)
            for low,high in zip([0]+[y+6 for y in breaks],[y-6 for y in breaks]+[h]):
                a.plot([1,1],[low,high],color=light,lw=.55,zorder=.3)
    save('qa/figure9_groups.tsv',report)

def fig9(variant=''):
    data=rows(CHAIN/'isomers.tsv')
    assert len(data)==68
    bymodel={m:[x for x in data if x['model']==m] for m in ['M3','M2']}
    idx=lambda x:(x['one_three'],x['adjacent'],x['peptides'])
    assert len(set(map(idx,bymodel['M3'])))==34
    assert list(map(idx,bymodel['M2']))==list(map(idx,bymodel['M3']))
    out=[]
    for model,dd in bymodel.items():
        for j,r in enumerate(dd):
            d,o,u=[float(r[z+'_main']) for z in ['d','O','U']]
            assert d*o*u!=0 and (d*o<0)==(r['closer_shares_more_main']=='True')
            assert np.isclose(-np.sign(d)*100*o,float(r['closer_minus_farther_main_pp']))
            out.append(dict(model=model,column=j+1,**{k:r[k] for k in ('length','family','one_three','adjacent','peptides')},
                d_nm=d,O_pp=100*o,U=u,U_higher_minus_lower_sharing=np.sign(o)*u,
                closer_shares_more=d*o<0,fig8b=int(r['length'])>3))
        assert sum(r['closer_shares_more_main']=='True' for r in dd)=={'M3':34,'M2':26}[model]
    save('qa/figure9_index.tsv',out)
    pairs=source_audit(out,data)
    p=Plate(548)
    p.letter(3,10,'a')
    p.txt(79,10,'Adapted Martini 3   ·   600 peptides',8.35,mid)
    for x,txt in [(32,'Spaced'),(69,'−'),(106,'Adjacent')]:
        p.txt(x,27,txt,8.6,ink,bold=True)
    keys=[('SFKFS','SKFFS'),('SWKWS','SKWWS')]
    for i,(s,a) in enumerate(keys):
        y=47+29*i
        for center,seq in [(32,s),(106,a)]:
            p.sequence(center,y,seq,(blue,rust)[i])
        p.txt(69,y,'−',10,mid)
    conf=[('d_nm','Ring spacing (nm)',(-.815,.045),[-.6,-.3,0],3),
          ('O_pp','Sharing fraction (pp)',(-1,45),[0,15,30],1),
          ('U','Distinct partners / peptide',(-2.1,2.95),[-1,0,1,2],2)]
    for j,(key,label,limits,ticks,precision) in enumerate(conf):
        x,w=146+123*j,107
        p.txt(x+w/2,27,label,8.5,bold=True)
        a=p.ax('a'+str(j),x,32,w,59)
        grid(a,limits,ticks,59);a.grid(False)
        for i,seq in enumerate(keys):
            r,=[r for r in out if r['model']=='M3' and r['peptides']=='600' and (r['one_three'],r['adjacent'])==seq]
            v=r[key];y=15+29*i;col=(blue,rust)[i]
            a.barh(y,v,height=9,color=col,zorder=2)
            a.annotate(signed(v,precision),(v,y),xytext=(3.5 if v>0 else -3.5,0),
                textcoords='offset points',ha='left' if v>0 else 'right',va='center',
                fontsize=8.6,fontweight='bold',color=col)
    p.line(4,114,500)
    p.letter(3,127,'b')
    p.txt(23,127,'Spaced − adjacent',9.0,ink,'left',True)
    family_ranges(p,pairs)
    p.line(4,383,500)
    p.letter(3,397,'c');p.letter(256,397,'d')
    p.txt(129,397,'Springs off − on',9.35,bold=True)
    p.txt(382,397,'SWKWS − SKWWS',9.35,bold=True)
    p.txt(129,410,'Martini 2.1   ·   Mean and range',8.45,mid)
    p.txt(382,410,'Martini 2.1   ·   Cross-run range',8.45,mid)
    row_top, row_span = 424, 92
    c=p.ax('c',95,row_top,148,row_span)
    d=p.ax('d',351,row_top,146,row_span)
    grid(c,(-.115,.135),[-.1,-.05,0,.05,.1],row_span)
    c.grid(False)
    grid(d,(-8,8),[-8,-4,0,4,8],row_span)
    c.axhline(row_span/2,lw=.5,color=light)
    d.axhline(row_span/2,lw=.5,color=light)
    cr=rows(CHAIN/'spring_distance.tsv')
    dr=rows(CHAIN/'spring_order.tsv');raw=rows(CHAIN/'spring_runs.tsv')
    for i,seq in enumerate(['SWKWS','SKWWS']):
        p.txt(4,row_top+23+46*i,seq,8.7,bold=True,ha='left')
        for j,(q,lbl) in enumerate([('B','Backbone'),('d','Trp rings')]):
            match=[r for r in cr if r['sequence']==seq]
            vals=np.array([float(r['delta_'+q+'_nm']) for r in match])
            assert len(vals)==3
            np.testing.assert_allclose(vals,[float(r[q+'_removed_nm'])-float(r[q+'_retained_nm']) for r in match])
            ypos=13+46*i+20*j
            p.txt(87,row_top+ypos,lbl,8.45,mid,ha='right')
            c.barh(ypos,vals.mean(),height=9.2,color=('#93A9B8','#3589AE')[j],zorder=2)
            c.plot([vals.min(),vals.max()],[ypos,ypos],lw=1.25,color=ink,
                   solid_capstyle='butt',zorder=4)
    for i,(metric,lbl) in enumerate([('O','Sharing\nfraction'),('R100','100 ns\nretention')]):
        p.txt(260,row_top+23+46*i,lbl,8.65,bold=True,ha='left')
        for j,(arm,tag) in enumerate([('A','On'),('SPRING0','Off')]):
            ypos=13+46*i+20*j
            p.txt(344,row_top+ypos,'Springs '+tag.lower(),8.3,mid,ha='right')
            vx,vy=[np.array([float(r['value']) for r in raw if r['sequence']==s and r['metric']==metric and r['arm']==arm]) for s in ['SWKWS','SKWWS']]
            assert vx.shape==vy.shape==(3,)
            v=vx[:,None]-vy
            zz=next(r for r in dr if r['metric']==metric and r['arm']==arm)
            vv=np.array([v.mean(),v.min(),v.max()])
            np.testing.assert_allclose(vv,[float(zz[q]) for q in ('center','lo','hi')])
            center,low,high=100*vv
            d.barh(ypos,high-low,left=low,height=5.8,fc='#ADC7D4',lw=0,zorder=2)
            d.plot(center,ypos,'D',ms=4.8,mew=.95,mfc='white' if j==1 else ink,mec=ink,zorder=4)
    p.txt(169,540,'Change in distance (nm)',8.8)
    p.txt(424,540,'Difference (pp)',8.8)
    p.export(variant)

if __name__=='__main__':
    fig9()
