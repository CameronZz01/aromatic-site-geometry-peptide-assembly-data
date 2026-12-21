from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from audit_panel_alignment import require_matplotlib_panel_alignment
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
    "font.size":8,"axes.spines.top":False,"axes.spines.right":False,
    "axes.linewidth":.65,"axes.edgecolor":"#415465","text.color":"#1c3242",
    "axes.labelcolor":"#1c3242","xtick.color":"#1c3242","ytick.color":"#1c3242",
    "svg.fonttype":"none","pdf.fonttype":42,"legend.frameon":False})
base=Path(__file__).resolve().parent
dest=base/"evidence"
dest.mkdir(exist_ok=True)
with (base/"readout/by_pair.tsv").open() as f:
    rows=[d for d in csv.DictReader(f,delimiter="\t") if float(d["r_nm"])==.6]
assert len(rows)==48
def a(model,l,h,vars):
    sel=sorted([d for d in rows if d['model']==model and int(d['lo'])==l and int(d['hi'])==h],key=lambda r:r["start"])
    assert [d["start"] for d in sel]==["1","2","3"]
    return np.array([[float(d[v]) for v in vars] for d in sel])
fig,axs=plt.subplots(2,2,figsize=(178/25.4,126/25.4))
fig.subplots_adjust(left=.11,right=.974,top=.827,bottom=.145,wspace=.31,hspace=.60)
settings=[('native','Original','#00649a','o'),('adapted','Adapted','#b94a08','s')]
for i,(ax,title) in enumerate(zip(axs.flat,['First 50 ns (exploratory)','Primary window (50–350 ns)','Aromatic contacts','All-bead links'])):
    ax.annotate('abcd'[i],(0,1),xycoords='axes fraction',xytext=(-34,9),textcoords='offset points',
                size=10,weight='bold',annotation_clip=False)
    ax.set_title(title,fontsize=9.2,weight='bold',loc='left',pad=9)
    ax.tick_params(length=2.5,width=.6,labelsize=7.6)
    ax.axhline(0,color='#677988',lw=.8,zorder=0)
    if i<2:
        lo,hi=[(0,50),(50,350)][i]
        for j,(model,name,col,mark) in enumerate(settings):
            x=np.arange(4)+(j-.5)*.26
            val=a(model,lo,hi,['N_W','N_F','I','U'])
            assert np.allclose(val[:,0]+val[:,1]-val[:,2],val[:,3])
            m=val.mean(0)
            ax.errorbar(x,m,yerr=[m-val.min(0),val.max(0)-m],fmt=mark,ms=4.3,
                        color=col,elinewidth=1,capsize=2.4,capthick=.9)
        ax.set(xticks=np.arange(4),xticklabels=['Trp','Phe','Shared','Distinct'],
               xlim=(-.48,3.48),ylim=(-1.85,2.55),yticks=[-1,0,1,2])
        ax.set_ylabel("Δ Partners per peptide")
    else:
        ax.axvspan(0,50,color='#eef1f3',zorder=-2)
        for model,name,col,mark in settings:
            v=['G_ar_pct','G_all_pct'][i-2]
            x=np.arange(25,350,50)
            y=np.column_stack([a(model,l,l+50,[v])[:,0] for l in range(0,350,50)])
            for vals in y:
                ax.plot(x,vals,color=col,alpha=.34,lw=.75)
            ax.plot(x,y.mean(0),color=col,marker=mark,ms=3.3,lw=1.55)
        ax.set(xlim=(0,350),xticks=np.arange(0,351,50),ylim=(-72,29),yticks=[-60,-40,-20,0,20])
        ax.set_ylabel('Δ Largest cluster (pp)')
        ax.set_xlabel('Time (ns)')
fig.text(.043,.946,'WFD   /   Trp–Phe term removed minus retained',size=9,weight='bold')
fig.legend(handles=[Line2D([],[],marker=m,color=c,ls='none',label=n,ms=5) for _,n,c,m in settings],
    loc='center right',bbox_to_anchor=(.985,.955),ncol=2,handletextpad=.25,columnspacing=1)
fig.text(.5,.025,'Three matched packings. Symbols: means. Bars: range. Thin lines: individual packings. Shading: first 50 ns.',
         ha='center',fontsize=7.4)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,json_out=dest/'alignment.json',overlay_svg=dest/'alignment.svg',
    tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True,strict=True)
fig.savefig(dest/'WFD.pdf')
fig.savefig(dest/'WFD.svg')
fig.savefig(dest/'WFD.png',dpi=600)
fig.savefig(dest/'WFD.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
