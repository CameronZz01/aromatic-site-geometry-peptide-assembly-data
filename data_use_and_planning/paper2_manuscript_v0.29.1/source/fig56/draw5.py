"""Draw Figure 5."""
from pathlib import Path
import csv
import math
import statistics as stats
import sys
import subprocess
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image
try:
    import pymupdf
except ModuleNotFoundError:
    pymupdf = None
from audit_panel_alignment import require_matplotlib_panel_alignment

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
font_manager.findfont("Arial", fallback_to_default=False)
BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent
QA, OUT = SOURCE.parent/'qa/fig56', SOURCE.parent/'figures'
QA.mkdir(parents=True,exist_ok=True)
OUT.mkdir(exist_ok=True)
INK, MID, RULE, PALE = "#22303C", "#506174", "#C9D1D8", "#E3E8ED"
FAR, NEAR, BLUE = "#205A80", "#B75225", "#1B5A96"
W = 178*72/25.4
plt.rcParams.update({
    "font.size":8.4, "pdf.fonttype":42, "svg.fonttype":"none", "svg.hashsalt":"fig5-296", "text.color":INK,
    "axes.edgecolor":MID, "axes.labelcolor":INK, "axes.linewidth":.6,
    "axes.spines.right":False, "axes.spines.top":False, "legend.frameon":False,
    "figure.facecolor":"white", "savefig.facecolor":"white",
    **{a+"tick."+k:v for a in "xy" for k,v in
       (("color",INK),("major.size",2.4),("major.width",.6),("major.pad",2),("labelsize",8.0))}
})


def table(name, directory=SOURCE):
    with (directory/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def audit(module, report, *args):
    r = subprocess.run([sys.executable,'-B','-m',module,*args],cwd=BASE,capture_output=True,text=True)
    (QA/report).write_text(r.stdout)
    if r.returncode:
        print(r.stdout,r.stderr)
        r.check_returncode()


class Page:
    def __init__(self,h):
        self.h = h
        self.fig = plt.figure(figsize=(W/72,h/72),dpi=300)
        self.axes = {}

    def ax(self,name,x,y,w,h):
        a = self.fig.add_axes([x/W,1-(y+h)/self.h,w/W,h/self.h])
        self.axes[name] = a
        return a

    def text(self,x,y,s,**kw):
        return self.fig.text(x/W,1-y/self.h,s,va="center",**kw)

    def rule(self,x,y,x2,y2=None,color=RULE,lw=.6):
        self.fig.add_artist(Line2D([x/W,x2/W],[1-y/self.h,1-(y2 or y)/self.h],
                                   color=color,lw=lw,solid_capstyle='butt'))

    def letter(self,ax,code,x,y):
        box = ax.get_position()
        dx,dy = x-box.x0*W,(1-box.y1)*self.h-y
        t0 = ax.transAxes+ScaledTranslation(dx/72,dy/72,self.fig.dpi_scale_trans)
        ax.text(0,1,code,transform=t0,fontsize=11,weight='bold',va='baseline',color=INK)

    def finish(self,name,rows,cols,need_labels):
        self.fig.canvas.draw()
        require_matplotlib_panel_alignment(
            self.fig,axes=list(self.axes.values()),panel_ids=list(self.axes),
            row_groups=rows,column_groups=cols,require_panel_labels=need_labels,
            tolerance_pt=1.5,gutter_tolerance_pt=1.5,strict=True,
            json_out=QA/f'{name}.alignment.json',overlay_svg=QA/f'{name}.alignment.svg')
        pdf = OUT/f'{name}.pdf'
        self.fig.savefig(pdf,dpi=600,metadata={'CreationDate':None})
        self.fig.savefig(OUT/f'{name}.svg',dpi=600,metadata={'Date':None})
        self.fig.savefig(OUT/f'{name}.png',dpi=600)
        plt.close(self.fig)
        with Image.open(OUT/f'{name}.png') as im:
            assert abs(im.width-W*600/72)<1 and abs(im.info["dpi"][0]-600)<.01
        audit('audit_pdf_text',name+'.text.json',Path('../../figures')/pdf.name,'--min-pt','7','--json')
        svg = ET.parse(OUT/f'{name}.svg')
        assert len(svg.findall('.//{http://www.w3.org/2000/svg}text'))>15
        if pymupdf is not None:
            collision = QA/f'{name}.collision.json'
            overlay = QA/f'{name}.collision.pdf'
            audit('audit_figure_collisions',name+'.collision.txt',Path('../../figures')/pdf.name,'--json-out',collision,
                  '--overlay-pdf',overlay,'--strict')
            with pymupdf.open(pdf) as doc:
                page = doc[0]
                assert abs(page.rect.width-W)<.001 and abs(page.rect.height-self.h)<.001 and self.h<=384
                assert all('Arial' in font[3] and font[2]!='Type3' for font in page.get_fonts())
                assert '\ufffd' not in page.get_text()
                page.get_pixmap(dpi=300,colorspace=pymupdf.csGRAY).save(QA/f'{name}.gray.png')
                for suffix,scale in [('preview',2),('size',96/72)]:
                    page.get_pixmap(matrix=pymupdf.Matrix(scale,scale)).save(QA/f'{name}.{suffix}.png')
        print(name,'passed geometry / PDF / SVG / PNG checks')


def verify_table(rows):
    frozen = table('figure5', BASE)
    assert len(rows) == len(frozen) == 26
    for row, old in zip(rows, frozen):
        assert {k:str(v) for k,v in row.items()} == {k:v for k,v in old.items() if v}


def contrast(rows, field, panel, group, arm, n, sign=1):
    order=[r['start'].lstrip('s') for r in rows]
    assert order==list(map(str,range(1,n+1)))
    v=[sign*float(r[field]) for r in rows]
    assert np.isfinite(v).all()
    mean=stats.mean(v)
    ci=panel=='5a'
    if ci:
        assert n==6
        hw=2.570581835636305*stats.stdev(v)/math.sqrt(n)
        lo,hi=mean-hw,mean+hw
    else:
        lo,hi=min(v),max(v)
    unit={'5a':'water beads per bead'}.get(panel,'nm2 per peptide')
    return dict(panel=panel,group=group,contrast=arm,field=field,multiplier=sign,unit=unit,
                n=n,interval='paired t 95%' if ci else 'min-max',mean=mean,low=lo,high=hi,
                **{'packing'+str(i):x for i,x in enumerate(v,1)})


def values(row):
    return [row['packing'+str(i)] for i in range(1,row['n']+1)]


def summary(a,row,y,marker,color,size=4.8):
    m,lo,hi=(row[k] for k in ('mean','low','high'))
    v=values(row)
    assert a.get_xlim()[0]<min(v+[lo])<=m<=max(v+[hi])<a.get_xlim()[1]
    a.errorbar(m,y,xerr=[[m-lo],[hi-m]],fmt=marker,ms=size,color=color,
               elinewidth=1.1,capsize=2.8,
               mew=.9,zorder=5)


def grid(a,xlim,ticks,labels):
    a.set(xlim=xlim,xticks=ticks,ylim=(len(labels),0),yticks=np.arange(len(labels))+.5,
          yticklabels=labels)
    a.tick_params(axis='y',length=0,pad=5)
    a.spines['left'].set_visible(False)
    a.set_axisbelow(True)
    a.grid(axis='x',color=PALE,lw=.55)
    for i in range(1,len(labels)):
        a.axhline(i,color=PALE,lw=.55)
    a.axvline(0,color=MID,lw=.8,ls=(0,(3,2)))


def figure5():
    water=table('sensitivity_pairs',SOURCE)
    area=table('surface/pairs',SOURCE)
    assert len(water)==630 and len(area)==90
    p=Page(305)
    bands=[('F','0.95 nm','o',FAR),('N','0.80 nm','s',NEAR)]
    keys=[Line2D([],[],color=col,marker=sym,ls='none',ms=4.8,label=lab)
          for _,lab,sym,col in bands]
    p.fig.legend(handles=keys,loc='center',ncol=2,handlelength=1,handletextpad=.35,
                 borderpad=0,borderaxespad=0,columnspacing=1.7,bbox_to_anchor=((W*.45-25)/W,1-10/p.h))
    a=p.ax('a',67,21,176,112)
    b=p.ax('b',316,21,176,112)
    p.letter(a,'a',37,13)
    p.letter(b,'b',286,13)
    grid(a,(-.55,.55),[-.5,-.25,0,.25,.5],['Aromatic','Backbone','Asp side chain'])
    grid(b,(-.165,.115),[-.15,-.1,-.05,0,.05,.1],['Trp','Phe','Backbone','Asp side chain'])
    a.set_xlabel('Δ Water count per peptide bead',labelpad=5)
    b.set_xlabel('Δ Exposed SASA (nm² per peptide)',labelpad=5)
    rows=[]
    for j,(band,_,sym,col) in enumerate(bands):
        for i,g in enumerate(('aromatic','BB','Asp')):
            arm=band+':k5-k25'
            part=[r for r in water if r['group']==g and r['r_nm']=='0.6' and r['contrast']==arm]
            row=contrast(part,'n','5a',g,arm,6)
            rows.append(row)
            summary(a,row,i+.36+.28*j,sym,col,3.6)
        arm=f'{band}5-{band}25'
        part=[r for r in area if r['operation']=='distance_held' and r['seq']=='WFD' and
              r['probe_nm']=='0.14' and r['difference']==arm]
        for i,g in enumerate(('W','F','BB','D')):
            row=contrast(part,g+'_full','5b',g,arm,6)
            rows.append(row)
            summary(b,row,i+.34+.32*j,sym,col,3.6)
    p.rule(4,168,500)
    seqs=['KWW','FFK','WFD','KFF']
    specs=[('Δ Isolated SASA','aro_self',1,MID,'^'),
           ('Neighbor contribution','aro_buried',-1,'#087267','h'),
           ('Δ Exposed SASA','aro_full',1,INK,'D')]
    for j,(title,col,sign,color,marker) in enumerate(specs):
        x=43+j*157
        ax=p.ax('c'+str(j+1),x,192,135,82)
        if not j:
            p.letter(ax,'c',37,183)
        else:
            p.text(x-11,180,'+' if j==1 else '=',weight='bold',size=12,ha='center')
        p.text(x+67.5,180,title,color=color,ha='center',weight='bold',size=8.5)
        grid(ax,(-.85,.45),[-.8,-.4,0,.4],seqs)
        ax.tick_params(axis='y',labelleft=not j)
        for i,s in enumerate(seqs):
            part=[r for r in area if r['operation']=='single' and r['seq']==s and
                  r['probe_nm']=='0.14' and r['difference']=='H-A']
            for r in part:
                assert abs(float(r['aro_self'])-float(r['aro_buried'])-float(r['aro_full']))<1e-12
            row=contrast(part,col,'5c',s,'H-A',3,sign)
            rows.append(row)
            for k,v in enumerate(values(row)):
                assert ax.get_xlim()[0]<v<ax.get_xlim()[1]
                ax.plot(v,i+.26+k*.24,marker=marker,color=color,ms=3.4,mew=.48)
    p.text(267.5,297,'Δ Aromatic SASA, removed − retained (nm² per peptide)',ha='center')
    verify_table(rows)
    p.finish('figure5',[['a','b'],['c1','c2','c3']],[],False)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['5']):
        raise SystemExit("Usage: draw5.py [5]")
    audit('validate_figure','figure5.source.json','draw5.py','--json')
    figure5()
