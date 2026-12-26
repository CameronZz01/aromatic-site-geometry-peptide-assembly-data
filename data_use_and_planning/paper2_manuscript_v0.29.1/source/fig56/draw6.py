"""Draw Figure 6."""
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
    "font.size":8.4, "pdf.fonttype":42, "svg.fonttype":"none", "svg.hashsalt":"fig6-296", "text.color":INK,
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

    def head(self,ax,code,title,x,y,title_weight='bold',title_color=INK,title_size=9.1):
        box = ax.get_position()
        dx,dy = x-box.x0*W,(1-box.y1)*self.h-y
        t0 = ax.transAxes+ScaledTranslation(dx/72,dy/72,self.fig.dpi_scale_trans)
        ax.text(0,1,code,transform=t0,fontsize=10.6,weight='bold',va='baseline',color=INK)
        if title:
            t1 = ax.transAxes+ScaledTranslation((dx+13)/72,dy/72,self.fig.dpi_scale_trans)
            ax.text(0,1,title,transform=t1,fontsize=title_size,weight=title_weight,va='baseline',color=title_color)

    def finish(self,name,rows,cols,need_labels):
        self.fig.canvas.draw()
        require_matplotlib_panel_alignment(
            self.fig,axes=list(self.axes.values()),panel_ids=list(self.axes),
            row_groups=rows,column_groups=cols,require_panel_labels=need_labels,
            exemptions=[dict(panels=['c','d','e'],checks=['vertical-gutter'],
               reason='c and d share an axis. Panel e uses a separate experiment, a second axis and a divider.')],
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
            write_overlay_pdf(pdf,overlay,json.loads(collision.read_text())['findings'])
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


def snapshots(p):
    snapshots_list = json.loads((DATA/'contacts.json').read_text())
    frames = {(r['condition'],r['ns_after_contact']):r for r in snapshots_list}
    scale = 4.67
    a = p.ax('a',4,31,496,66)
    a.set_axis_off()
    a.set(xlim=(0,496),ylim=(66,0))
    p.head(a,'a','',4,11,title_weight='normal',title_color=MID,title_size=8.3)
    p.rule(499-5*scale,8,499,color=INK,lw=1.5)
    p.text(499-5*scale-4,8,'5 nm',ha='right',size=8.2)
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
            p.text(4+x+w/2,102,f'{t} ns',ha='center',size=8.2)
            x+=w+gap
        x-=gap
        p.text(4+(left+x)/2,21.0,arm.capitalize(),ha='center',weight='bold',size=8.5)
        p.rule(4+left,27.5,4+x)
        x+=18
    assert abs(x-18-496)<1e-8


def draw_curves(p,curves):
    styles = [(INK,'-',INK,'Torsion retained'),(BLUE,(0,(3.2,1.6)),'white','Torsion removed')]
    keys = [Line2D([],[],color=col,ls=ls,marker='o',mfc=face,mec=col,ms=4.2,
                   mew=1,lw=1.6,label=lbl) for col,ls,face,lbl in styles]
    p.fig.legend(handles=keys,loc='center right',ncol=2,handlelength=2.5,handletextpad=.55,
                 borderpad=0,borderaxespad=0,columnspacing=1.35,bbox_to_anchor=(348/W,1-119/p.h))
    for j,seq in enumerate(SEQ):
        x = 33+120*j
        a = p.ax('b'+str(j+1),x,145,103,70)
        if not j:
            p.head(a,'b','',4,124,title_weight='normal',title_color=MID,title_size=8.3)
            a.set_ylabel('Connected pairs (%)',labelpad=3)
        a.set(xlim=(-.65,19.65),xticks=[0,5,10,15,19],ylim=(-3,104),yticks=[0,50,100])
        a.tick_params(axis='y',labelleft=j==0)
        a.grid(axis='y',color=PALE,lw=.55)
        a.set_axisbelow(True)
        a.text(.5,1.055,seq,ha='center',va='bottom',size=8.5,transform=a.transAxes)
        for arm,(color,ls,face,_) in zip(('unmodified','aromatic term'),styles):
            vals = np.array([[100*float(r['together']) for r in curves if
                              (r['size_limit'],r['beads'],r['sequence'],r['change'],r['packing'])
                              == ('5%','adapted',seq,arm,str(n))] for n in (1,2,3)])
            assert vals.shape==(3,20) and np.all((vals>=0)&(vals<=100.00001))
            for row in vals:
                a.plot(range(20),row,color=color,ls=ls,alpha=.32,lw=.65,zorder=2)
            a.plot(range(20),vals.mean(0),color=color,ls=ls,lw=1.5,zorder=4,
                   marker='o',mec=color,mfc=face,ms=3.6,mew=.9,markevery=[5,10,15,19])
    p.text(264,234,'Time since joining (ns)',ha='center',size=8.3)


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
    prior=table("figure6_connectivity",BASE)
    assert len(prior)==len(out) and all(all(str(x[k])==y[k] for k in x) for x,y in zip(out,prior))



from scipy.stats import t
W=504
H=558
off=246
p=Page(H)
fig=p.fig
verify_connectivity(table('pairs'),table('curves'))
snapshots(p)
draw_curves(p,table('curves'))
p.rule(4,243,500)
src=SOURCE
def get_table(f):
    with (src / f).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))
pairs = get_table("fig25/data/pairs.tsv")
angles = get_table("matched_branches.tsv")
means = get_table("fig56/figure6_connectivity.tsv")
check = get_table("fig56/figure6_branches.tsv")
assert (len(pairs),len(angles),len(means)) == (18,36,36)
def delta(size,beads,seq):
    sel = [r for r in pairs if (r["size_limit"],r["beads"],r["sequence"]) == (size,beads,seq)]
    assert [r["packing"] for r in sel]==["1","2","3"]
    x = 100*np.array([[float(r["kept_before"]),float(r["kept_after"])] for r in sel])
    for i,r in enumerate(sel):
        for j,arm in enumerate(["retained","removed"]):
            v = [s for s in means if s["arm"]==arm and s["seq"]==seq and s["beads"]==beads and s["packing"]==r["packing"] and s["panel"]==("6bc" if size=="5%" else "6d")]
            assert len(v)==1 and abs(x[i,j]-float(v[0]["mean_connected_pct"])) < 1e-8
    return x[:,1]-x[:,0]
c = [(s,delta("5%","adapted",s)) for s in ["WFD","KWW","KFF","FFK"]]
d = [("WFD, "+b,delta("6 peptides",b,"WFD")) for b in ["original","adapted"]]
e = []
for key,lab in [("occupancy","Direct-link time"),("w_ab","Aromatic beads\nnear water")]:
    rr=[r for r in angles if (r["window"],r["stratum"],r["metric"])==("all","all",key)]
    assert [r["start"] for r in rr]==["s1","s2","s3","s4","s5","s6"]
    u=np.array([100*(float(r["k5"])-float(r["k25"])) for r in rr])
    half=t.ppf(.975,5)*u.std(ddof=1)/np.sqrt(6)
    ref=next(v for v in check if v["group"]==key)
    assert np.allclose([u.mean(),u.mean()-half,u.mean()+half],[float(ref[k]) for k in ["mean","low","high"]],atol=1e-10,rtol=0)
    e.append((lab,u))
for row,v in c+d+e:
    print(row, v.round(3),round(v.mean(),3))
ink="#172F43"
blue="#176E89"
line="#647F8F"
assert fig is p.fig
axes=p.axes
def panel(code,top,h,rows,islast=False):
    a=fig.add_axes([103/W,1-(off+top+h)/H,387/W,h/H],label=code)
    axes[code]=a
    a.set_ylim(h,0)
    a.spines["left"].set_visible(False)
    a.set_yticks([(i+.5)*h/len(rows) for i in range(len(rows))],labels=[name for name,_ in rows])
    a.tick_params(axis="y",length=0,pad=8,labelsize=9.4)
    a.set_xlim((-45.5,17.5) if code=="e" else (-65,25))
    a.tick_params(axis="x",labelsize=8.4)
    a.set_xticks(([-40,-30,-20,-10,0,10] if code=="e" else [-60,-40,-20,0,20]))
    a.spines["bottom"].set_visible(islast)
    a.spines["bottom"].set_color(line)
    if not islast:
        a.tick_params(axis="x",bottom=False,labelbottom=False)
    for x in a.get_xticks():
        a.axvline(x,color=line if x==0 else "#E2E8EC",lw=1.0 if x==0 else .55,zorder=0)
    a.text((5-103)/387,1,code,fontsize=11.5,fontweight="bold",transform=a.transAxes,va="top",ha="left")
    if islast:
        a.set_xlabel("Post-contact connectivity, removed − retained (pp)" if code=="d" else "Change, 5 minus 25 kJ/mol (pp)",labelpad=3.2)
    for i,(_,v) in enumerate(rows):
        cy=(i+.5)*h/len(rows)
        if i: a.axhline(i*h/len(rows),lw=.5,color="#EFF2F5",zorder=0)
        if code=="e":
            hci=t.ppf(.975,5)*v.std(ddof=1)/np.sqrt(6)
            a.errorbar(v.mean(),cy-12,xerr=hci,fmt="D",ms=2.9,markeredgewidth=.7,
                        capsize=3,color=ink,elinewidth=1.05,zorder=4)
            dy=np.zeros(6)+3.9
            if np.ptp(v)<2: dy=np.arange(6)*4.52-4.7
        else:
            ordered = v.argsort()
            dy = np.zeros(3)
            dy[:] = 2.8
            near = np.diff(v[ordered])*387/90 < 5.1
            if near.all():
                dy[ordered] = [-1.8,2.85,7.5]
            elif near.any():
                ix = int(np.argmax(near))
                dy[ordered[ix:ix+2]] = [0.7,5.6]
            a.plot(v.mean(),cy-4.1,marker="D",ms=4.6,mew=.55,mec=ink,color=ink,zorder=3)
            a.barh(cy-4.1,v.mean(),height=5.7,color="#B4D1DE",edgecolor="none",zorder=1.5)
        a.scatter(v,cy+dy,s=11.8,edgecolors=blue,facecolors="white",linewidths=.8,zorder=2)
panel("c",21,84,c)
panel("d",109,42,d,True)
panel("e",196,86,e,True)
fig.add_artist(Line2D([.009,.988],[1-(off+188)/H]*2,color="#A7B7C0",lw=.6,transform=fig.transFigure))
fig.legend(handles=[Line2D([],[],marker="o",ls="none",mec=blue,mfc="white",ms=4.0,label="Packing"),
                    Line2D([],[],marker="D",ls="none",color=ink,ms=5,label="Mean")],
           frameon=False,loc="upper center",bbox_to_anchor=(.55,1-off/H),ncol=2,fontsize=8.6,handlelength=1,handletextpad=.45,columnspacing=2)
p.finish("figure6",[["b1","b2","b3","b4"]],[["c","d","e"]],False)
