"""Render at 504 pt and run all preflights; provide nature-figure scripts on PYTHONPATH."""
from pathlib import Path
import sys
import json
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
import pymupdf
import audit_panel_alignment
from audit_figure_collisions import write_overlay_pdf
from audit_panel_alignment import require_matplotlib_panel_alignment
from data import HERE, ROOT, cells, groups, counts, seq, size, bins, curves, audit, ret, aro

out=ROOT/"figures"
qa=HERE/"qa"
qa.mkdir(exist_ok=True)
W,H=504,444
ink="#23384c"
green="#087f70"
mid="#506275"
rule="#cad4db"
plt.rcParams.update({
    "font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
    "font.size":8.3,"axes.edgecolor":mid,"text.color":ink,"xtick.color":ink,"ytick.color":ink,
    "axes.labelcolor":ink,"axes.linewidth":.55,"axes.spines.top":False,"axes.spines.right":False,
    "xtick.major.size":2.6,"ytick.major.size":2.6,"xtick.major.width":.55,"ytick.major.width":.55,
    "pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"s15","legend.frameon":False,
    "axes.unicode_minus":True, "figure.facecolor":"white", "savefig.facecolor":"white"})
fig=plt.figure(figsize=(7.0,H/72),dpi=300)
def axis(x,y,w,h):
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])

def text(x,y,s,align="left",size=8.3,color=ink,bold=False):
    return fig.text(x/W,1-y/H,s,ha=align,va="center",color=color,
                    fontsize=size,fontweight="bold" if bold else "normal")

def head(x,y,letter,title):
    text(x,y,letter,size=11,bold=True)
    text(x+12,y,title,size=9.2,bold=True)

def line(x,y,u,v,color=rule,lw=.5):
    fig.add_artist(Line2D([x/W,u/W],[1-y/H,1-v/H],transform=fig.transFigure,color=color,lw=lw,zorder=.1))

top=35
pitch=12.6
height=17*pitch
A=133
B=322
wid=146
a,b=[axis(x,top,wid,height) for x in (A,B)]
head(A,10,"a","Post-contact connectivity")
head(B,10,"b","New contact rate")
text(A,24,"Removed − retained (percentage points)",size=8,color=mid)
text(B,24,"Removed / retained (log scale)",size=8,color=mid)
for x in (A,B):
    text(x+wid+17,24,"Lower","center",size=8,bold=True)
text(5,24,"Removal",bold=True)
text(91,24,"Box",align="center",bold=True)
text(5,10,"Adapted beads",bold=True,size=9.2)
a.set(xlim=(-72,72),xticks=[-60,-30,0,30,60])
assert all(r["ratio"] > 0 for _,_,_,rows in cells for r in rows)
b.set_xscale("log")
b.set(xlim=(.024,10),xticks=[.03,.1,.3,1,3,10],xticklabels=["0.03","0.1","0.3","1","3","10"])
b.minorticks_off()
for ax,ref in [(a,0),(b,1)]:
    ax.set(yticks=[],ylim=(17,0))
    ax.spines["left"].set_visible(False)
    ax.axvline(ref,color=ink,lw=.85,zorder=2)
    ax.patch.set_alpha(0)
for j in range(18):
    cut=j in [0,4,10,12,14,17]
    y=top+j*pitch
    line(5 if cut else 64,y,499,y,"#aabac6" if cut else "#e2e9ed",.58 if cut else .35)

def stagger(ax,xx):
    # Separate colliding dots only across the row, never along the value axis.
    display=ax.transData.transform([(x,0) for x in xx])[:,0]/fig.dpi*72
    index=np.argsort(display)
    levels=np.zeros(len(display))
    start=0
    for i in range(1,len(display)+1):
        if i==len(display) or display[index[i]]-display[index[i-1]]>=3.95:
            cluster=index[start:i]
            # Reuse lanes when points are far enough apart.
            ends=[]
            for k in cluster:
                lane=next((j for j,x in enumerate(ends) if display[k]-x>=3.95),len(ends))
                if lane==len(ends):
                    ends.append(display[k])
                else:
                    ends[lane]=display[k]
                levels[k]=lane
            levels[cluster]-=(len(ends)-1)/2
            start=i
    assert max(abs(levels))<=1
    return levels*3.7/pitch
for j,(g,q,n,rs) in enumerate(cells):
    if j==0 or cells[j-1][0]!=g:
        title,who,_,items=groups[g]
        y=top+pitch*(j+len(items)/2)
        note=g in (1,4)
        text(5,y-5.0-(5 if note else 0),title,bold=True)
        text(5,y+5.0-(5 if note else 0),who)
        if note:
            text(5,y+10,"Spaced sites" if g==4 else "Adjacent sites",color=mid)
    cy=top+pitch*(j+.5)
    text(67,cy,q,bold=True)
    text(120,cy,f"{n:,}","right")
    for ax,x,field,k in ((a,A,"delta",1),(b,B,"ratio",2)):
        values=[r[field] for r in rs]
        assert min(values)>ax.get_xlim()[0] and max(values)<ax.get_xlim()[1]
        ax.plot(values,j+.5+stagger(ax,values),ls="none",marker="o",ms=3.75,
                mfc=green,mec="white",mew=.35,zorder=4)
        text(x+wid+17,cy,f"{counts(rs)[k]}/{len(rs)}","center",size=8)

head(5,283,"c","Connectivity (%)")
head(126,283,"d","Direct links between the original groups")
sty=[(ink,"-",ink),(green,(0,(3,1.4)),"white")]
for x,(color,ls,face),label in zip((337,420),sty,("Retained","Removed")):
    fig.add_artist(Line2D([x/W,(x+10)/W,(x+20)/W],[1-283/H]*3,
        transform=fig.transFigure,color=color,lw=1.6,ls=ls,markevery=[1],
        marker="o",ms=4,mfc=face,mec=color,mew=.85))
    text(x+24,283,label)
lower=311
h=78
c=axis(24,lower,82,h)
text(65,300,"By initial size","center",bold=True,color=mid)
c.set(xlim=(-.31,2.31),ylim=(0,100),yticks=[0,50,100],xticks=[0,1,2],
      xticklabels=[s.replace("-","–") for s in bins])
c.tick_params(axis="x",labelsize=8)
c.grid(axis="y",color=rule,lw=.42)
for row,(color,ls,face) in zip(size,sty):
    c.plot(range(3),[v*100 for v,count in row],color=color,ls=ls,lw=1.6,
           marker="o",ms=4.4,mfc=face,mec=color,mew=1)
text(60,415,"Smaller cluster (% of box)","center")

lower_axes=[]
for j,(q,n) in enumerate(seq):
    x=144+93*j
    ax=axis(x,lower,73,h)
    lower_axes.append(ax)
    ax.set(xlim=(-.5,19.5),ylim=(0,44),xticks=[0,10,19],yticks=[0,20,40])
    ax.grid(axis="y",color=rule,lw=.42)
    text(x+36.5,300,f"{q}  ({n:,})","center",bold=True)
    for t,(color,ls,face) in zip((ret,aro),sty):
        values=np.array(curves[q,t])
        for ys in values:
            ax.plot(range(20),ys,color=color,ls=ls,lw=.6,alpha=.41,zorder=2)
        ax.plot(range(20),values.mean(0),color=color,ls=ls,lw=1.55,markevery=[0,10,19],
                marker="o",ms=3.6,mfc=face,mec=color,mew=.9,zorder=4,clip_on=False)
        zero=audit["links"][f"{q} {t}"]["mean_zero_19"]
        text(x+36.5+(-6 if t==ret else 6),432,f"{zero:.0%}",
             "right" if t==ret else "left",color=color,bold=True)
    text(x+36.5,432,"/","center",color=mid)
text(320,415,"Time since contact (ns)","center")
text(152,432,"Events with no direct link at 19 ns:","right",size=8,bold=True)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,axes=[a,b,c]+lower_axes,
    panel_ids=["a","b","c","d1","d2","d3","d4"],
    row_groups=[["a","b"],["c","d1","d2","d3","d4"],["d1","d2","d3","d4"]],
    exemptions=[{"panels":["c"],"checks":["horizontal-gutter","panel-width"],
                 "reason":"Size strata and time curves have distinct axes; only d1–4 are repeated time facets."}],
    json_out=qa/"alignment.json",overlay_svg=qa/"alignment.svg",
    strict=True,tolerance_pt=1.5,gutter_tolerance_pt=1.5)

pdf=out/"si_s15.pdf"
fig.savefig(pdf,metadata={"CreationDate":None})
fig.savefig(out/"si_s15.svg",metadata={"Date":None})
fig.savefig(out/"si_s15.png",dpi=600)
plt.close(fig)
scripts=Path(audit_panel_alignment.__file__).parent
codes=[]
for name,opts in (("audit_figure_collisions",[pdf,"--json-out",qa/"collisions.json","--overlay-pdf",qa/"overlay.pdf","--strict"]),
                  ("audit_pdf_text",[pdf,"--min-pt","8"]),("validate_figure",[Path(__file__)])):
    result=subprocess.run([sys.executable,"-B",scripts/(name+".py"),*opts],
                          capture_output=True,text=True)
    report=(result.stdout+result.stderr).replace(str(ROOT)+"/","")
    (qa/(name+".txt")).write_text(report)
    print(report)
    codes.append(result.returncode)
collision=json.loads((qa/"collisions.json").read_text())
collision["pdf"]="figures/si_s15.pdf"
(qa/"collisions.json").write_text(json.dumps(collision,indent=2))
write_overlay_pdf(pdf,qa/"overlay.pdf",collision["findings"])
with pymupdf.open(pdf) as doc:
    pg=doc[0]
    assert pg.rect.width==W and pg.rect.height==H
    pg.get_pixmap(matrix=pymupdf.Matrix(2.5,2.5)).save(qa/"proof.png")
    pg.get_pixmap(matrix=pymupdf.Matrix(4/3,4/3)).save(qa/"print.png")
with Image.open(out/"si_s15.png") as im:
    assert im.width==4200 and abs(im.info["dpi"][0]-600)<.01
assert len(list(ET.parse(out/"si_s15.svg").iter("{http://www.w3.org/2000/svg}text")))>90
assert not any(codes),codes
