"""Figure 5."""
import json,csv
from pathlib import Path
from statistics import mean
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from audit_panel_alignment import require_matplotlib_panel_alignment
from PIL import Image
here=Path(__file__).resolve().parent
qa=here/'qa'
qa.mkdir(exist_ok=True)
out=here.parent/'figures'
navy='#173448'; blue='#14648A'; rust='#B74C22'; grid='#DFE8EC'; steel='#506C7C'
mpl.rcParams.update({'font.family':'Arial','font.size':8.6,'text.color':navy,'axes.labelcolor':navy,
 'xtick.color':navy,'ytick.color':navy,'pdf.fonttype':42,'svg.fonttype':'none',
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':steel,'axes.linewidth':.65,
 'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,
 'svg.hashsalt':'N200-F10.1','axes.axisbelow':True})
def read(name):
    with (here/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
rows=[r for r in read('starts.tsv') if r['window']=='primary']
assert [r['sequence']+r['start'] for r in rows]==[s+b+i for s in ('WFD','KWW') for b in 'AB' for i in '123']
sample=json.loads((here/'cg_example.json').read_text())['examples']
assert [(s['time_ns'],s['target_id'],s['partner_id'],s['mask']) for s in sample]==[(3.5,0,29,5),(3.5,0,55,13)]
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
assert len(read("starts.tsv"))==24 and len(read('levels.tsv'))==96
assert [rec['matrix'] for rec in sample]==[[[1,0],[1,0]],[[1,0],[1,1]]]
W,H=504,444
fig=plt.figure(figsize=(7.0,H/72))
gs=fig.add_gridspec(2,3,left=44/W,right=491/W,bottom=46/H,top=406/H,
    height_ratios=[107,167],wspace=21/135,hspace=86/137)
a,b,c,d,e=[fig.add_subplot(cell) for cell in (gs[0,0],gs[0,1:],gs[1,0],gs[1,1],gs[1,2])]
for i,ax in enumerate((a,b,c,d,e)):
    ax.annotate("abcde"[i],(0,1),xycoords="axes fraction",xytext=(-37 if i in (0,2) else -4,21),
        textcoords="offset points",fontsize=11,weight="bold",annotation_clip=False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=5)
def label(ax,x,y,value,**opts):
    ax.text(x,y,value,ha='center',va='center',**opts)
def legend_handles():
    return [Line2D([],[],marker='o',ms=5.4,ls="none",mec=navy,markerfacecolor=fc,mew=1,label=txt)
            for fc,txt in [("white","Retained"),(navy,"Removed")]]
def zero(ax):
    ax.grid(axis='x',color=grid,lw=.55)
    ax.axvline(0,color=steel,lw=.97,zorder=1)
def endpoint(ax,x,y,filled,color):
    ax.plot(x,y,'o',ms=5.35,mew=.96,mec=color,mfc=color if filled else 'white',zorder=4)
# a: contacting residue pairs. Matrices describe two partners at a single time.
a.set(xlim=(0,135),ylim=(0,107))
a.axis('off')
label(a,54,131,"1 target + 199 neighbors",weight='bold',fontsize=9.1)
label(a,54,105,"WFD target 0 (both sites)",weight='bold')
for j,rec in enumerate(sample):
    center=17+j*84
    label(a,center,86,"Partner "+str(rec['partner_id']))
    for m,name in enumerate(('W1','F2')):
        label(a,center+(m-.5)*20,71,name)
        label(a,center-31,51-20*m,name)
    for i,row in enumerate(rec['matrix']):
        for k,hit in enumerate(row):
            x=center+20*(k-1)
            y=41-20*i
            a.add_patch(Rectangle((x,y),20,20,ec="white",lw=1.1,
                    fc=('#F7DDCE' if j==0 else '#C9E5EF') if hit else '#F0F3F5'))
            if hit:
                a.plot(x+10,y+10,marker='s',ls='none',ms=7.8,mew=0,color=rust if not j else blue)
    label(a,center,9,["Target only","Joint use"][j],weight='bold',color=[rust,blue][j])
    label(a,center,-3,['1 partner site','2 partner sites'][j],color=steel)
label(a,54,-21,'Contacting target–partner pairs',color=steel)
# b: four comparisons of first-order responses; horizontal lines are sample ranges.
b.set(xlim=(-35,30),ylim=(0,8.8),xticks=[-15,-10,-5,0,5,10,15,20,25,30],yticks=[])
b.spines["bottom"].set_bounds(-15,30)
zero(b)
b.axhline(4.4,color='#B9CCD4',lw=.6)
b.set_xlabel("Target torsions: removed − retained (pp)",labelpad=4)
b.text(.055,1.225,"Neighbor torsions",transform=b.transAxes,weight='bold',va='center')
b.legend(handles=legend_handles(),loc='center',bbox_to_anchor=(.545,1.224),
    ncol=2,columnspacing=1.12,handlelength=.8,handletextpad=.37,borderaxespad=0,frameon=False)
b.text(1,1.225,'Mean and range',transform=b.transAxes,ha='right',va='center',color=steel)
for seq,cen in [('WFD',6.6),('KWW',2.2)]:
    label(b,-31.4,cen,seq,weight='bold')
    sub=[r for r in rows if r['sequence']==seq]
    assert len(sub)==6
    for k,name,tone,yy in [('target','Target total',navy,cen+1.04),('observed','Joint use',blue,cen-1.04)]:
        b.text(-16.7,yy,name,color=tone,ha='right',va='center')
        for f,col in enumerate(['retained','removed']):
            vals=[float(r[k+'_'+col]) for r in sub]
            assert -15<min(vals)<=max(vals)<30
            y=yy+.38-.76*f
            b.plot([min(vals),max(vals)],[y,y],color=tone,lw=1.18,alpha=.67,solid_capstyle='round')
            endpoint(b,mean(vals),y,f,tone)
heights=[13,12,11,9.8,8.8,7.8,6,5,4,2.8,1.8,.8]
for ax in (c,d,e):
    ax.set(ylim=(0,13.8))
    zero(ax)
    ax.axhline(6.9,lw=.7,color='#ABC0CA')
    ax.set_yticks(heights,[r['start'] for r in rows] if ax==c else [])
    for i,y in enumerate(heights):
        ax.axhline(y,xmin=.502 if ax==e and i==3 else 0,color='#E1E9EC',lw=.42,zorder=0)
c.set(xlim=(-20,27),xticks=[-20,-10,0,10,20],xlabel='Change in response (pp)\nNeighbor terms: removed − retained')
for y,seq in [(10.4,"WFD"),(3.4,"KWW")]:
    c.annotate(seq,(0,y),xycoords=('axes fraction','data'),xytext=(-31,0),textcoords='offset points',
        rotation=90,rotation_mode='anchor',ha='center',va='center',weight='bold')
for ax,k,description,ink in [(d,'observed','Observed',blue),(e,'product','Marginal product',steel)]:
    ax.set(xlim=(-15,15),xticks=range(-15,16,5))
    ax.text(.5,1.162,description,ha="center",va="center",weight="bold",transform=ax.transAxes)
    nr=sum(float(r[k+'_retained'])<0<float(r[k+'_removed']) for r in rows)
    assert nr==(11 if ax==d else 5)
    ax.text(.5,1.063,f'Negative to positive: {nr}/12',transform=ax.transAxes,ha='center',va='center',color=ink)
    for t,line in zip(ax.get_xticks(),ax.get_xgridlines()):
        line.set_visible(abs(t)==10)
    for r,y in zip(rows,heights):
        u,v=[float(r[k+'_'+setting]) for setting in ('retained','removed')]
        assert -15<u<v<15
        ax.plot([u,v],[y,y],color=ink,lw=1.3,solid_capstyle='round',zorder=3)
        endpoint(ax,u,y,False,ink)
        endpoint(ax,v,y,True,ink)
        if ax==e and abs(u)<.01:
            ax.text(u-1.35,y,'−0.0032',ha='right',va='center',color=steel,fontsize=8.2)
for j,(r,y) in enumerate(zip(rows,heights)):
    only,both,total=[float(r[f+'_pp']) for f in ['target_only','observed','target']]
    assert -20<only<0<both<27 and abs(only+both-total)<1e-9
    for val,col,mark,name in [(only,rust,'v','Target only'),(both,blue,'s','Joint use'),(total,navy,'D','Target total')]:
        c.plot(val,y,ls='none',marker=mark,ms=4.9,mew=.94,mec=col,
            mfc=col if mark!='D' else 'white',label=name if j==0 else None,zorder=4)
c.legend(loc='lower center',bbox_to_anchor=(.47,1.026),ncol=2,handlelength=.85,
    labelspacing=.45,handletextpad=.36,columnspacing=.87,borderaxespad=0,frameon=False)
d.text(1.078,-.166,'Joint response to target torsion removal (pp)',ha='center',va='center',transform=d.transAxes)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,axes=[a,b,c,d,e],panel_ids=list('abcde'),require_panel_labels=True,
     json_out=qa/'figure5.alignment.json',overlay_svg=qa/'figure5.alignment.svg',strict=True)
fig.savefig(out/'figure5.pdf',dpi=600)
fig.savefig(out/'figure5.svg',dpi=600)
fig.savefig(out/'figure5.png',dpi=600)
with Image.open(out/'figure5.png') as img:
    img.thumbnail((1150,1050),Image.Resampling.LANCZOS)
    img.save(qa/'figure5.preview.png')
    img.convert('L').save(qa/'figure5.gray.png')
