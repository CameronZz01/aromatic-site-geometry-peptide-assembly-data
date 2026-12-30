"""Draw Figures 2 and 3; optional argument: 2 or 3."""
from pathlib import Path
import sys
import subprocess
from tempfile import TemporaryDirectory
import json
import statistics as st

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle
import numpy as np
from PIL import Image
import audit_panel_alignment
from audit_panel_alignment import require_matplotlib_panel_alignment
from observations import ROOT, QA, OUT, DATA, beads, grid, SEQ, CELLS, CONTRASTS, account
from trial_panel import draw as draw_probe

W=504
INK,MID,BLUE,RUST="#172F43","#425D70","#14658E","#B14C23"
GRID,RULE,TINT="#DFE7EC","#B7C8D4","#ECF3F7"
font_manager.findfont("Arial",fallback_to_default=False)
mpl.rcParams.update({
    "font.family":"Arial","font.size":8.8,"text.color":INK,
    "svg.fonttype":"none","pdf.fonttype":42,"svg.hashsalt":"F8-KWW",
    "savefig.facecolor":"white","axes.spines.top":False,"axes.spines.right":False,
    "axes.spines.left":False,"axes.edgecolor":MID,"axes.labelcolor":INK,"axes.linewidth":.65,
    "xtick.major.size":2.6,"xtick.major.width":.6,"xtick.major.pad":3,
    "xtick.labelsize":8.4,"xtick.color":MID,"axes.unicode_minus":True,
})

def canvas(h):
    f=plt.figure(figsize=(7,h/72),dpi=300)
    f.pt=h
    return f

def note(f,x,y,s,**kw):
    kw.setdefault('va','center')
    return f.text(x/W,1-y/f.pt,s,**kw)

def line(f,x1,y,x2,col=RULE,lw=.65,**kw):
    f.add_artist(Line2D([x1/W,x2/W],[1-y/f.pt]*2,transform=f.transFigure,
                   lw=lw,color=col,solid_capstyle='butt',**kw))

def rect(f,x,y,w,h,fc):
    f.add_artist(Rectangle((x/W,1-(y+h)/f.pt),w/W,h/f.pt,
                          transform=f.transFigure,facecolor=fc,lw=0,zorder=-10))

def axis(f,x,y,w,h,visible=False):
    ax=f.add_axes((x/W,1-(y+h)/f.pt,w/W,h/f.pt))
    if not visible:ax.set_axis_off()
    return ax

def scale(f,x,y,w,h,limits,ticks,lab,letter,offset=0):
    ax=axis(f,x,y,w,h,True)
    ax.patch.set_alpha(0)
    ax.set_xlim(*limits);ax.set_ylim(h,0)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f'{t:g}'.replace('-','−') for t in ticks])
    ax.set_yticks([])
    ax.set_axisbelow(True)
    ax.grid(axis='x',lw=.58,color=GRID)
    ax.set_xlabel(lab,fontsize=8.8,labelpad=4.4)
    if limits[0]<=0:ax.axvline(0,color='#627887',lw=.8,zorder=1)
    ax.annotate(letter,(0,1),xycoords='axes fraction',xytext=(offset,11.5),
                textcoords='offset points',fontsize=11.8,weight='bold',va='center')
    return ax

def align(fig,axes,ids,group,name,labels=True):
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig,axes=axes,panel_ids=ids,row_groups=[group],
        tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=labels,strict=True,
        json_out=QA/(name+'.alignment.json'),overlay_svg=QA/(name+'.alignment.svg'))

def save(fig,n):
    base=OUT/f'figure{n}'
    with TemporaryDirectory(dir=OUT) as tmp:
        page=Path(tmp)/base.name
        fig.savefig(page.with_suffix('.pdf'),dpi=600,metadata={'CreationDate':None})
        fig.savefig(page.with_suffix('.svg'),dpi=600,metadata={'Date':None})
        fig.savefig(page.with_suffix('.png'),dpi=600)
        for file in page.parent.iterdir():
            file.replace(OUT/file.name)
    plt.close(fig)
    with Image.open(base.with_suffix('.png')) as im:
        assert im.width==4200
    toolkit=Path(audit_panel_alignment.__file__).resolve().parent
    for tool,opts in [('audit_figure_collisions.py',['--json-out',str(QA/f'figure{n}.collisions.json'),'--overlay-pdf',str(QA/f'figure{n}.overlay.pdf')]),
                      ('audit_pdf_text.py',['--min-pt','8','--json'])]:
        res=subprocess.run([sys.executable,'-B',str(tool),str(base.with_suffix('.pdf')),*opts],
                           cwd=toolkit,text=True,capture_output=True)
        (QA/(f'figure{n}.'+tool[:-3]+'.txt')).write_text(res.stdout+res.stderr)
        print(n,tool,res.returncode,(res.stdout+res.stderr)[:380])
        if res.returncode: raise RuntimeError(tool)

def endpoints(ax,y,a,b):
    sign=1 if b>a else -1
    color=BLUE if sign>0 else RUST
    dx=np.ptp(ax.get_xlim())/(ax.get_position().width*W)
    head=min(3.8*dx,abs(b-a)*.74)
    stem=b-sign*head
    ax.plot([a,stem],[y,y],lw=1.05,color=color,solid_capstyle='butt')
    ax.plot([a,a],[y-1.55,y+1.55],lw=.78,color=INK,solid_capstyle='butt')
    ax.add_patch(Polygon([[b,y],[stem,y-1.8],[stem,y+1.8]],color=color,lw=0))

def figure2():
    data=beads()
    fig=canvas(491)
    start,height=31,226
    specs=[((0,2.55),[0,.5,1,1.5,2,2.5],'Shared partners, ΔI per peptide'),
           ((-2.65,5.65),[-2,0,2,4],'Distinct partners, ΔU per peptide'),
           ((-1,101),[0,25,50,75,100],'Largest cluster, G (%)')]
    axes=[scale(fig,x,start,117,height,*s,l) for x,s,l in zip([104,241,378],specs,'abc')]
    a,b,c=axes
    c.grid(False)
    for x in (25,50,75,100):
        for y,z in ([(0,31),(50,87),(106,height)] if x in (50,75) else [(0,height)]):
            c.plot([x,x],[y,z],color=GRID,lw=.58,zorder=0)
    note(fig,5,19.5,'Termini',color=MID,fontsize=8.1)
    note(fig,40,19.5,'Rings',color=MID,fontsize=8.1)
    note(fig,69,19.5,'Peptide',color=MID,fontsize=8.1)
    for x in [117,254]:note(fig,x,19.5,'Removed − retained',weight='bold',fontsize=8.45)
    note(fig,391,19.5,'Retained → removed',weight='bold',fontsize=8.45)
    for j,key in enumerate(CELLS):
        top=start+56.5*j
        if j==2:
            rect(fig,65,top+.6,433,28,TINT);rect(fig,65,top+.6,1.9,28,BLUE)
        if j:line(fig,4,top,498,col=RULE if j==2 else GRID,lw=.85 if j==2 else .62)
        term,ring=key.split('_')
        note(fig,19,top+28.25,term,ha='center',fontsize=9.25)
        note(fig,51,top+28.25,ring,ha='center',weight='bold',fontsize=9.25)
        for i,seq in enumerate(SEQ):
            y=top+15.7+25.1*i
            rows=data[key,seq]
            note(fig,84,y,seq,ha='center',fontsize=8.85,weight='bold' if j==2 and i==0 else 'normal')
            for off,r in zip([-5.3,0,5.3],rows):
                loc=y-start+off
                for ax,var in [(a,'I'),(b,'U')]:
                    val=r[var]
                    assert ax.get_xlim()[0]<val<ax.get_xlim()[1]
                    ax.barh(loc,val,height=3.26,lw=0,color=BLUE if val>0 else RUST)
                endpoints(c,loc,r['GI'],r['GF'])
            if seq=='KWW' and j<2:
                lo,hi=[st.mean(q[k] for q in rows) for k in ('GI','GF')]
                assert max(max(q['GI'],q['GF']) for q in rows)<29
                c.text(33,y-start,f'Mean {lo:.1f} → {hi:.1f}%',va='center',color=MID,fontsize=8.1)
    line(fig,4,300,499)
    rect(fig,20,309,78,17,TINT);rect(fig,20,309,1.9,17,BLUE)
    note(fig,26,317.5,'WFD · Q5/SC4',weight='bold',fontsize=9.1)
    line(fig,332,317.5,352,MID,7)
    note(fig,358,317.5,'Mean')
    for yy in [313.5,317.5,321.5]:line(fig,400,yy,420,MID,1.85)
    note(fig,426,317.5,'Packings 1–3')
    for yy in [4.2,7,9.8]:line(fig,4,yy,14,MID,1.35)
    note(fig,18,7,'Packings 1–3',color=MID,fontsize=8.15)
    d=scale(fig,106,329,388,129,(-1.19,1.78),[-1,-.5,0,.5,1,1.5],
            'Removed − retained (partners per peptide)','d',-102)
    d.grid(False)
    rows=data['Q5_SC4','WFD']
    def series(k):
        vals=[r[k] for r in rows]
        return [st.mean(vals),*vals]
    trp=series('site1');phe=series('site2')
    assert min(trp+phe)>0
    for i,(name,field,col) in enumerate([('Sum of lists, ΔL','L',BLUE),('Overlap, ΔI','I',BLUE),('Distinct partners','U',RUST)]):
        y=12+43*i
        vals=series(field)
        assert min(vals)>d.get_xlim()[0] and max(vals)<d.get_xlim()[1]
        tracks=np.array([y,y+12,y+16.1,y+20.2])
        hh=[15,1.95,1.95,1.95]
        note(fig,97,329+y,name,ha='right',weight='bold')
        if i==0:
            d.barh(tracks,trp,height=hh,color=['#154E75']+['#447D9B']*3,lw=0)
            d.barh(tracks,phe,height=hh,left=trp,color=['#9CCCDC']+['#B1D7E2']*3,lw=0)
            for x,s,clr in [(trp[0]/2,'Trp','white'),(trp[0]+phe[0]/2,'Phe',INK)]:
                d.text(x,y,s,color=clr,va='center',ha='center',weight='bold')
        else:
            d.barh(tracks,vals,height=hh,color=[col]+(['#588CAD'] if i==1 else ['#CE805A'])*3,lw=0)
        if i==2:note(fig,97,343+y,'ΔU = ΔL − ΔI',color=MID,ha='right')
        d.annotate(f'{vals[0]:+.3f}'.replace('-','−'),(vals[0],y),xytext=(5 if vals[0]>0 else -5,0),
            textcoords='offset points',ha='left' if vals[0]>0 else 'right',va='center',weight='bold',fontsize=9.4,color=col)
    align(fig,axes+[d],list('abcd'),list('abc'),'figure2')
    save(fig,2)


def legend(ax,items):
    for pos,s,mark,color in items:
        ax.plot([pos],[1+11.5/(ax.get_position().height*ax.figure.pt)],marker=mark,
                ms=4.8,color=color,transform=ax.transAxes,clip_on=False,linestyle='none')
        ax.text(pos+.055,1+11.5/(ax.get_position().height*ax.figure.pt),s,
                transform=ax.transAxes,clip_on=False,va='center',fontsize=8.45)

def figure3():
    data=grid()
    fig=canvas(461)
    meta=json.loads((Path(__file__).parent/'pymol_assets/fig4a_rays.json').read_text())
    assert (meta['frame_tot_self_open'],meta['frame_tot_all_open'])==(38185,972)
    assert (meta['n_self_open'],meta['n_all_open'],meta['n_neighbor_blocked'])==(66,3,63)
    def ftext(x,y,s,**opts):
        opts.setdefault('va','baseline')
        return note(fig,x,y,s,**opts)
    top=draw_probe(fig,ftext,axis,meta)
    line(fig,4,126,500)
    start,height=157,268
    specs=[((-1.28,1.08),[-1,-.5,0,.5,1],'Δ Partners per peptide'),
           ((-1.18,.54),[-1,-.5,0,.5],'Δ Open paths (pp)'),
           ((-49,24),[-45,-30,-15,0,15],'Δ Largest cluster, G (pp)')]
    axes=[scale(fig,x,start,118,height,*s,l) for x,s,l in zip([101,240,379],specs,'bcd')]
    b,c,d=axes
    azure,jade='#194E78','#148274'
    legend(b,[(.135,'Distinct, U','o',azure),(.64,'Shared, I','s',jade)])
    legend(c,[(.135,'Target only','o',azure),(.633,'All peptides','s',jade)])
    d.plot([.19],[1+11.5/height],marker='D',ms=4.5,color=INK,transform=d.transAxes,clip_on=False)
    note(fig,414,start-11.5,'Mean and range',fontsize=8.45)
    d.plot([.118,.262],[1+11.5/height]*2,color=INK,lw=.85,transform=d.transAxes,clip_on=False)
    for x in [.118,.262]:
        d.plot([x,x],[1+9.5/height,1+13.5/height],color=INK,lw=.8,transform=d.transAxes,clip_on=False)
    note(fig,47,start-11.5,'Fixed',ha='center',color=MID,fontsize=8.4)
    note(fig,82,start-11.5,'Target',ha='center',color=MID,fontsize=8.4)
    for j,(contrast,label) in enumerate(zip(CONTRASTS,['0.95 nm','0.80 nm','k = 25','k = 5'])):
        y0=start+j*height/4
        if j:line(fig,3 if j==2 else 27,y0,498,col=MID if j==2 else RULE,lw=.75 if j==2 else .55)
        note(fig,47,y0+height/8,label,ha='center',fontsize=8.6,weight='bold')
        for i,seq in enumerate(SEQ):
            y=y0+(18.5 if i==0 else 48.5)
            note(fig,82,y,seq,ha='center',fontsize=8.8)
            rows=data[contrast,seq]
            for ax,metrics in zip(axes,['UI','SA','G']):
                for index,m in enumerate(metrics):
                    vals=[r[m] for r in rows]
                    lo,mid,hi=min(vals),st.mean(vals),max(vals)
                    assert ax.get_xlim()[0]<lo<=mid<=hi<ax.get_xlim()[1]
                    yy=y-start+([0] if m=='G' else [-5.55,5.55])[index]
                    col=INK if m=='G' else [azure,jade][index]
                    mark='D' if m=='G' else ['o','s'][index]
                    ax.plot([lo,hi],[yy]*2,color=col,lw=1.3,solid_capstyle='butt',zorder=3)
                    for x in [lo,hi]:
                        ax.plot([x,x],[yy-1.9,yy+1.9],lw=.85,color=col,zorder=3,solid_capstyle='butt')
                    ax.plot([mid],[yy],marker=mark,ms=4.9 if m!='G' else 4.45,color=col,
                            markeredgewidth=.35,linestyle='none',zorder=4)
    for y,s,cmp in [(start+height/4,'Weaker torsion','5 − 25 kJ/mol'),(start+3*height/4,'Shorter spacing','0.80 − 0.95 nm')]:
        note(fig,7.8,y,s,ha='center',rotation=90,rotation_mode='anchor',weight='bold',fontsize=9.3)
        note(fig,19,y,cmp,ha='center',rotation=90,rotation_mode='anchor',color=MID,fontsize=8.65)
    align(fig,top,['start','end','assembly'],['start','end','assembly'],'figure3a',labels=False)
    align(fig,axes,list('bcd'),list('bcd'),'figure3bcd')
    save(fig,3)

if __name__=='__main__':
    tasks={'2':figure2,'3':figure3}
    for key in sys.argv[1:] or list(tasks): tasks[key]()
    if len(account)==7:
        (QA/'input_checks.json').write_text(json.dumps(account,indent=2)+'\n')
