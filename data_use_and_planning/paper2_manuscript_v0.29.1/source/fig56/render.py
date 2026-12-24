"""Render Figures 5 and 6; optional argument: 5 or 6. Audit helpers must be on PYTHONPATH."""
from pathlib import Path
import csv
import hashlib
import math
import statistics as stats
import json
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
from audit_figure_collisions import write_overlay_pdf

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
font_manager.findfont("Arial", fallback_to_default=False)
BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent
DATA, QA, OUT = SOURCE/'fig25/data', SOURCE.parent/'qa/fig56', SOURCE.parent/'figures'
QA.mkdir(parents=True,exist_ok=True)
OUT.mkdir(exist_ok=True)
INK, MID, RULE, PALE = "#22303C", "#506174", "#C9D1D8", "#E3E8ED"
FAR, NEAR, BLUE = "#205A80", "#B75225", "#1B5A96"
MODELS = ('original', 'adapted')
ARMS = ('retained', 'removed')
SEQ = ('WFD','KWW','KFF','FFK')
W = 178*72/25.4
plt.rcParams.update({
    "font.size":8.4, "pdf.fonttype":42, "svg.fonttype":"none", "svg.hashsalt":"fig56-282", "text.color":INK,
    "axes.edgecolor":MID, "axes.labelcolor":INK, "axes.linewidth":.6,
    "axes.spines.right":False, "axes.spines.top":False, "legend.frameon":False,
    "figure.facecolor":"white", "savefig.facecolor":"white",
    **{a+"tick."+k:v for a in "xy" for k,v in
       (("color",INK),("major.size",2.4),("major.width",.6),("major.pad",2),("labelsize",8.0))}
})


def table(name, directory=DATA):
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

    def head(self,ax,code,title,x,y):
        box = ax.get_position()
        dx,dy = x-box.x0*W,(1-box.y1)*self.h-y
        for offset,s,size in [(0,code,10.6),(13,title,9.2)]:
            t = ax.transAxes+ScaledTranslation((dx+offset)/72,dy/72,self.fig.dpi_scale_trans)
            ax.text(0,1,s,transform=t,fontsize=size,weight='bold',va='baseline')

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
        if pymupdf is not None:
            collision = QA/f'{name}.collision.json'
            overlay = QA/f'{name}.collision.pdf'
            audit('audit_figure_collisions',name+'.collision.txt',Path('../../figures')/pdf.name,'--json-out',collision,
                  '--overlay-pdf',overlay,'--strict')
            write_overlay_pdf(pdf,overlay,json.loads(collision.read_text())['findings'])
            audit('audit_pdf_text',name+'.text.json',Path('../../figures')/pdf.name,'--min-pt','7','--json')
            with pymupdf.open(pdf) as doc:
                page = doc[0]
                assert abs(page.rect.width-W)<.001 and abs(page.rect.height-self.h)<.001 and self.h<=(560 if name=='figure6' else 170*72/25.4)
                assert all('Arial' in font[3] and font[2]!='Type3' for font in page.get_fonts())
                assert '\ufffd' not in page.get_text()
                page.get_pixmap(dpi=300,colorspace=pymupdf.csGRAY).save(QA/f'{name}.gray.png')
                for suffix,scale in [('preview',2),('size',96/72)]:
                    page.get_pixmap(matrix=pymupdf.Matrix(scale,scale)).save(QA/f'{name}.{suffix}.png')
        print(name,'passed geometry / PDF / SVG / PNG checks')


def write_table(name, rows):
    with (BASE/(name+'.tsv')).open('w') as out:
        w=csv.DictWriter(out, list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def contrast(rows, field, panel, group, arm, n, sign=1):
    order=[r['start'].lstrip('s') for r in rows]
    assert order==list(map(str,range(1,n+1)))
    v=[sign*float(r[field]) for r in rows]
    assert np.isfinite(v).all()
    mean=stats.mean(v)
    ci=panel in ('5a','6e')
    if ci:
        assert n==6
        hw=2.570581835636305*stats.stdev(v)/math.sqrt(n)
        lo,hi=mean-hw,mean+hw
    else:
        lo,hi=min(v),max(v)
    unit={'5a':'water beads per bead','6e':'pp'}.get(panel,'nm2 per peptide')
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
               elinewidth=1.1,capsize=2.3 if row['panel']=='6e' else 3.3,
               mew=.95 if row['panel']=='6e' else .9,zorder=5)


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


def signed(v,prec=3):
    return f'{v:+.{prec}f}'.replace('-','−')


def figure5():
    water=table('sensitivity_pairs',SOURCE)
    area=table('surface/pairs',SOURCE)
    assert len(water)==630 and len(area)==90
    p=Page(384)
    p.text(4,9,'WFD: weaker minus stronger torsion (5 vs 25 kJ/mol)',weight='bold',size=9.2)
    bands=[('F','0.95 nm','o',FAR),('N','0.80 nm','s',NEAR)]
    keys=[Line2D([],[],color=col,marker=sym,ls='none',ms=4.8,label=lab)
          for _,lab,sym,col in bands]
    p.fig.legend(handles=keys,loc='center right',ncol=2,handlelength=1,handletextpad=.35,
                 borderpad=0,borderaxespad=0,columnspacing=1.7,bbox_to_anchor=(496/W,1-9/p.h))
    p.rule(4,18,500)
    a=p.ax('a',67,54,176,116)
    b=p.ax('b',316,54,176,116)
    p.head(a,'a','Water neighbours within 0.60 nm',4,32)
    p.head(b,'b','Exposed area in the assembly',261,32)
    p.text(17,44,'Mean and 95% paired interval, 6 packings',color=MID)
    p.text(274,44,'Mean and range, 6 packings, 0.14 nm probe',color=MID)
    grid(a,(-.55,.55),[-.5,-.25,0,.25,.5],['Aromatic','Backbone','Asp side chain'])
    grid(b,(-.165,.115),[-.15,-.1,-.05,0,.05,.1],['Trp','Phe','Backbone','Asp side chain'])
    a.set_xlabel('Change in water count per bead',labelpad=5)
    b.set_xlabel('Change in SASA (nm² per peptide)',labelpad=5)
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
    p.rule(4,205,500,color=MID,lw=.7)
    p.text(17,229,'Same conformations with and without neighbours   |   0.14 nm probe   |   3 packing differences and their mean',color=MID)
    seqs=['KWW','FFK','WFD','KFF']
    specs=[('Δ Isolated area','aro_self',1,MID,'^'),
           ('Neighbour contribution','aro_buried',-1,'#087267','h'),
           ('Δ Exposed area','aro_full',1,INK,'D')]
    for j,(title,col,sign,color,marker) in enumerate(specs):
        x=46+j*155
        ax=p.ax('c'+str(j+1),x,262,106,90)
        if not j:
            p.head(ax,'c','Aromatic surface without a distance restraint: torsion removed minus retained',4,219)
        else:
            p.text(x-10.5,248,'+' if j==1 else '=',weight='bold',size=12,ha='center')
        p.text(x+67,243 if j==1 else 248,title,color=color,ha='center',weight='bold',size=9)
        if j==1:
            p.text(x+67,254,'(−Δ Buried area)',color=color,ha='center')
        grid(ax,(-.82,.42),[-.8,-.4,0,.4],seqs)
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
            p.text(x+140,262+22.5*(i+.5),signed(row['mean']),ha='right',
                   weight='bold' if j==2 else 'normal',color=color)
    p.text(268,376,'Change in aromatic SASA (nm² per peptide)',ha='center')
    write_table('figure5',rows)
    p.finish('figure5',[['a','b'],['c1','c2','c3']],[],False)


def snapshots(p):
    snapshots = json.loads((DATA/'contacts.json').read_text())
    frames = {(r['condition'],r['ns_after_contact']):r for r in snapshots}
    scale = 4.67
    a = p.ax('a',4,32,496,66)
    a.set_axis_off()
    a.set(xlim=(0,496),ylim=(66,0))
    p.head(a,'a','Direct links between two WFD groups',4,11)
    p.text(218,8,'Adapted beads, each cluster ≥10% of the box',color=MID)
    p.rule(499-5*scale,8,499,color=INK,lw=1.5)
    p.text(499-5*scale-4,8,'5 nm',ha='right')
    images = {}
    for arm,t in frames:
        with Image.open(DATA/f'contact_{arm}_{t}.png') as im:
            assert im.mode=='RGBA' and im.size==(1200,840)
            images[arm,t] = np.array(im.crop(im.getchannel('A').getbbox()))
    gap = (496-18-sum(img.shape[1] for img in images.values())*scale/60)/4
    assert gap>3
    x = 0
    for arm in ARMS:
        left = x
        for t in (0,5,15):
            img = images[arm,t]
            n = frames[arm,t]['links']
            h,w = np.array(img.shape[:2])*scale/60
            assert h < 66
            a.imshow(img,interpolation='lanczos',origin='upper',aspect='auto',
                     extent=(x,x+w,33+h/2,33-h/2))
            p.text(4+x+w/2,102,f'{t} ns: {n} link'+('s' if n!=1 else ''),ha='center')
            x+=w+gap
        x-=gap
        p.text(4+(left+x)/2,21.5,'Aromatic term '+arm,ha='center',weight='bold')
        p.rule(4+left,28,4+x)
        x+=18
    assert abs(x-18-496)<1e-8


def draw_curves(p,curves):
    styles = [(INK,'-',INK,'Term retained'),(BLUE,(0,(3.2,1.6)),'white','Term removed')]
    keys = [Line2D([],[],color=col,ls=ls,marker='o',mfc=face,mec=col,ms=4.2,
                   mew=1,lw=1.6,label=lbl) for col,ls,face,lbl in styles]
    p.fig.legend(handles=keys,loc='center right',ncol=2,handlelength=2.6,handletextpad=.6,
                 borderpad=0,borderaxespad=0,columnspacing=1.4,bbox_to_anchor=(499/W,1-121/p.h))
    for j,seq in enumerate(SEQ):
        x = 33+120*j
        a = p.ax('b'+str(j+1),x,146,103,70)
        if not j:
            p.head(a,'b','After clusters join',4,124)
            p.text(122,121,'Adapted beads, each cluster ≥5% of the box',color=MID)
            a.set_ylabel('Connected pairs (%)',labelpad=3)
        a.set(xlim=(-.65,19.65),xticks=[0,5,10,15,19],ylim=(-3,104),yticks=[0,50,100])
        a.tick_params(axis='y',labelleft=j==0)
        a.grid(axis='y',color=PALE,lw=.55)
        a.set_axisbelow(True)
        a.set_title(seq,size=8.5,pad=3,weight='bold')
        for arm,(color,ls,face,_) in zip(('unmodified','aromatic term'),styles):
            vals = np.array([[100*float(r['together']) for r in curves if
                              (r['size_limit'],r['beads'],r['sequence'],r['change'],r['packing'])
                              == ('5%','adapted',seq,arm,str(n))] for n in (1,2,3)])
            assert vals.shape==(3,20) and np.all((vals>=0)&(vals<=100.00001))
            for row in vals:
                a.plot(range(20),row,color=color,ls=ls,alpha=.32,lw=.65,zorder=2)
            a.plot(range(20),vals.mean(0),color=color,ls=ls,lw=1.5,zorder=4,
                   marker='o',mec=color,mfc=face,ms=3.6,mew=.9,markevery=[5,10,15,19])
    p.text(264,235,'Time since joining (ns)',ha='center')


def draw_pairs(p,data,code,y,groups):
    pitch=20
    h = len(groups)*pitch
    a = p.ax(code,56,y,350,h)
    a.set(ylim=(h,0),xlim=(-1,101),yticks=[],xticks=[0,25,50,75,100])
    a.spines['left'].set_visible(False)
    a.grid(axis='x',color=PALE,lw=.55)
    a.set_axisbelow(True)
    group_title = 'Adapted beads, each cluster ≥5% of the box' if code=='c' else 'WFD, each cluster ≥6 peptides'
    p.head(a,code,'Connectivity over 0–19 ns (%)',4,y-9)
    p.text(157,y-12,group_title.replace('Adapted beads, each cluster ≥5% of the box','Adapted, ≥5% per cluster').replace('WFD, each cluster ≥6 peptides','WFD, ≥6 peptides per cluster'),color=MID)
    for px,lab,col,face in [(282,'Retained',INK,INK),(335,'Removed',BLUE,'white')]:
        p.fig.add_artist(Line2D([px/W],[1-(y-12)/p.h],marker='o',ms=4.1,color=col,mfc=face,mew=.9,transform=p.fig.transFigure))
        p.text(px+6,y-12,lab,fontsize=8.1,color=col)
    p.text(456,y-12,'Mean of 3 packings',ha='center',weight='bold')
    for j,(limit,bead,seq) in enumerate(groups):
        center = (j+.5)*pitch
        if j:
            a.axhline(j*pitch,lw=.5,color=PALE)
        label = seq if code=='c' else bead.capitalize()
        p.text(45,y+center,label,ha='right',weight='bold')
        records = [r for r in data if (r['size_limit'],r['beads'],r['sequence'])==(limit,bead,seq)]
        assert [r['packing'] for r in records]==['1','2','3']
        v = np.array([[100*float(r['kept_'+tag]) for tag in ('before','after')] for r in records])
        assert np.all((v[:,0]>v[:,1])==(bead=='adapted'))
        for dy,(before,after) in zip((-5.4,0,5.4),v):
            a.plot([before,after],[center+dy]*2,color=MID,lw=.85)
            for val,col,face in [(before,INK,INK),(after,BLUE,'white')]:
                a.plot(val,center+dy,color=col,mfc=face,marker='o',mew=.9,ms=3.9,zorder=5)
        p.text(456,y+center,' → '.join(f'{x:.1f}' for x in v.mean(0)),ha='center',weight='bold')


def verify_connectivity(pairs,curves):
    counts=table('event_counts')
    hashes=json.loads((DATA/'sha256.json').read_text())
    for condition in ARMS:
        for t in (0,5,15):
            key=f'contact_{condition}_{t}.png'
            assert hashlib.sha256((DATA/key).read_bytes()).hexdigest()==hashes[key]
    assert len(pairs)==18 and len(curves)==720
    out=[]
    for r in pairs:
        for arm,tag in [('unmodified','before'),('aromatic term','after')]:
            part=[x for x in curves if x['change']==arm and all(x[k]==r[k] for k in
                  ('size_limit','beads','peptides','sequence','packing'))]
            assert [int(x['ns_after_contact']) for x in part]==list(range(20))
            n=int(r['followed_'+tag])
            assert all(int(x['contacts'])==n for x in part)
            mean=stats.mean(float(x['together']) for x in part)
            assert abs(mean-float(r['kept_'+tag]))<1e-10
            main=r['size_limit']=='5%'
            events=[e for e in counts if e['archive']==('cc5' if main else 'cco6') and
                    e['min_size']==(str(int(r['peptides'])//20) if main else '6') and
                    e['change']==arm and all(e[k]==r[k] for k in ('beads','sequence','packing'))]
            assert len(events)==1 and int(events[0]['complete'])==n
            out.append(dict(panel='6bc' if main else '6d',min_size=events[0]['min_size'],
                            beads=r['beads'],seq=r['sequence'],packing=r['packing'],
                            arm='retained' if tag=='before' else 'removed',complete=n,
                            mean_connected_pct=100*mean))
    for arm,count in [('retained',144),('removed',294)]:
        assert sum(v['complete'] for v in out if v['panel']=='6bc' and v['arm']==arm)==count
    write_table('figure6_connectivity',out)


def branches(p):
    dat=table('matched_branches',SOURCE)
    assert len(dat)==36
    p.rule(4,434,500,color=MID,lw=.75)
    y0, pitch = 463, 37.5
    h = 2 * pitch
    a = p.ax('e', 76, y0, 330, h)
    a.set(ylim=(h, 0), xlim=(-1, 101), yticks=[], xticks=[0, 25, 50, 75, 100])
    a.spines['left'].set_visible(False)
    a.grid(axis='x', color=PALE, lw=.55)
    a.set_axisbelow(True)
    a.set_xlabel('Share over 25 ns (%)', fontsize=8.0, labelpad=2.2)

    p.head(a, 'e', 'Same close approach (25 ns, %)', 4, y0 - 14)
    p.text(164, y0 - 17, 'WFD, 6 packings (24 starts)', color=MID, fontsize=8.0)
    for px, lab, col, face in [(280, 'k = 25', INK, INK), (324, 'k = 5 (↓)', NEAR, 'white'), (374, 'k = 5 (↑)', BLUE, 'white')]:
        p.fig.add_artist(Line2D([px/W], [1-(y0-17)/p.h], marker='o', ms=3.9,
                                color=col, mfc=face, mew=.95, transform=p.fig.transFigure))
        p.text(px + 5.5, y0 - 17, lab, fontsize=7.8, color=col)
    p.text(456, y0 - 17, 'Δ Mean [95% CI], pp', ha='center', weight='bold', fontsize=8.0, color=INK)

    rows = []
    dys = np.linspace(-13.2, 13.2, 6)
    for i, (g, title, sub) in enumerate([('w_ab', 'Aromatic beads\nnear water', 'Local'), ('occupancy', 'Time with a\ndirect link', 'Collective')]):
        part = [r for r in dat if r['window']=='all' and r['stratum']=='all' and r['metric']==g]
        assert all(r['n_mothers']=='4' and abs(float(r['k5'])-float(r['k25'])-float(r['delta']))<1e-12 for r in part)
        row = contrast(part, 'delta', '6e', g, 'k5-k25', 6, sign=100)
        rows.append(row)
        k25 = [100*float(r['k25']) for r in part]
        k5 = [100*float(r['k5']) for r in part]
        center = (i + .5) * pitch
        if i:
            a.axhline(i * pitch, lw=.55, color=PALE)
        p.text(70, y0 + center - 3.5, title, ha='right', weight='bold', fontsize=7.7, color=INK, linespacing=1.08)
        p.text(70, y0 + center + 10.5, sub, ha='right', fontsize=7.1, color=MID)
        for dy, v25, v5 in zip(dys, k25, k5):
            col = BLUE if v5 > v25 else NEAR
            a.plot([v25, v5], [center + dy]*2, color=col, lw=.95, alpha=.85, zorder=3)
            a.plot(v25, center + dy, marker='o', ms=3.4, color=INK, mfc=INK, mew=.7, zorder=4)
            a.plot(v5, center + dy, marker='o', ms=3.4, color=col, mfc='white', mew=.95, zorder=5)
        num = [signed(row[k], 2) for k in ('mean', 'low', 'high')]
        p.text(456, y0 + center - 4.8, f'{stats.mean(k25):.1f} → {stats.mean(k5):.1f}%', ha='center', fontsize=7.8, color=MID)
        p.text(456, y0 + center + 5.0, f'{num[0]} [{num[1]}, {num[2]}]', ha='center', weight='bold', fontsize=8.0, color=INK)
    write_table('figure6_branches', rows)


def figure6():
    global W
    W=504
    p=Page(560)
    pairs,curves=table('pairs'),table('curves')
    verify_connectivity(pairs,curves)
    snapshots(p)
    draw_curves(p,curves)
    draw_pairs(p,pairs,'c',264,[('5%','adapted',s) for s in SEQ])
    draw_pairs(p,pairs,'d',375,[('6 peptides',b,'WFD') for b in MODELS])
    branches(p)
    p.finish('figure6',[['b1','b2','b3','b4']],[['c','d']],False)


if __name__=='__main__':
    audit('validate_figure','source.json','render.py','--json')
    for k in sys.argv[1:] or ['5','6']:
        {'5':figure5,'6':figure6}[k]()

