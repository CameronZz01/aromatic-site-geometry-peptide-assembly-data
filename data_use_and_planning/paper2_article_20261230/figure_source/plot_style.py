"""Colors, axes and layout checks shared by the figure scripts."""
from alignment import check
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
D=Path(__file__).resolve().parent
Q=D/'qa'; Q.mkdir(exist_ok=True)
F=D.parent/'figures'; F.mkdir(exist_ok=True)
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

    def export(self,number,rows,columns=()):
        self.f.canvas.draw()
        for groups,offset in ((rows,1),(columns,0)):
            for group in groups:
                align=[self.axes[k].get_position().bounds[offset::2] for k in group]
                np.testing.assert_allclose(align,[align[0]]*len(align))
        ren=self.f.canvas.get_renderer()
        labels=list(self.f.texts)
        for axis in self.axes.values():
            if axis.axison: labels.extend(axis.get_xticklabels()+axis.get_yticklabels())
        boxes=[]
        for label in labels:
            if not label.get_text() or not label.get_visible(): continue
            assert label.get_fontsize() >= 8.15
            rect=label.get_window_extent(ren)
            assert self.f.bbox.contains(*rect.min) and self.f.bbox.contains(*rect.max), label.get_text()
            for name,b in boxes:
                assert not b.overlaps(rect), (name,label.get_text())
            boxes.append((label.get_text(),rect))
        check(self.f,number,self.axes,rows,columns)
        for ext in ('.svg','.pdf','.png'):
            self.f.savefig(F/(f'figure{number}'+ext),dpi=600,facecolor='white')
        print(f'Figure {number}: {len(boxes)} label boxes checked, geometry OK.')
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

def key(p,x,y,c,mark,label,open_=False):
    p.line(x,y,x,color=c,width=0,marker=mark,ms=5.3,mec=c,mew=.9,mfc='white' if open_ else c)
    p.txt(x+7,y,label,8.6,ha='left')
