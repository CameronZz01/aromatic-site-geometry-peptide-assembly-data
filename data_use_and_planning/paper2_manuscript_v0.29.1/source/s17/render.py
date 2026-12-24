"""Rebuild S17 with plotting QA helpers on PYTHONPATH."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from decimal import Decimal
from audit_panel_alignment import require_matplotlib_panel_alignment
from recount import recalculate, HERE

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams["svg.fonttype"] = "none"
ink, green, muted, grey = "#23384c", "#087f70", "#4f6373", "#8194a4"
plt.rcParams.update({"font.size":8.5, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.linewidth":.65, "xtick.major.width":.6, "ytick.major.width":.6,
                     "xtick.major.size":2.7, "ytick.major.size":2.7, "xtick.major.pad":2,
                     "ytick.major.pad":2, "axes.labelcolor":ink, "axes.edgecolor":muted,
                     "text.color":ink, "xtick.color":ink, "ytick.color":ink, "pdf.fonttype":42,
                     "svg.fonttype":"none","svg.hashsalt":"one-site-and-connectivity"})
main, pairs, corr = recalculate()
W,H = 504,396
fig = plt.figure(figsize=(7.0,5.5),dpi=300)
out = HERE.parents[1] / "figures" / "figureS17"


def panel(letter, top, height, title, note, rise):
    ax = fig.add_axes([36/W,1-(top+height)/H,459/W,height/H],label=letter)
    for s,x,fs,align,col in ((letter,-32,11,"left",ink),(title,-17,9.8,"left",ink),
                              (note,459,8.6,"right",muted)):
        offset = ScaledTranslation(x/72,rise/72,fig.dpi_scale_trans)
        ax.text(0,1,s,ha=align,va="center",transform=ax.transAxes+offset,fontsize=fs,
                color=col,weight="normal" if s==note else "bold")
    return ax


a = panel("a",33,132,"Adapted beads: 30 condition means","Each cluster ≥5% of the box",24)
a.set(xlim=(5,10),xticks=range(5,11),ylim=(20,97),yticks=[20,40,60,80],
      xlabel="One-site partners per peptide",ylabel="Post-contact connectivity (%)")
a.text(1,.03+1,f"Pearson’s r = {corr:.2f}",ha="right",va="bottom",
       transform=a.transAxes,weight="bold",fontsize=9.4)
offsets = {"WFD":((6,-1),(5,-4)), "KWW":((6,0),(6,-5)),
           "KFF":((6,0),(7,2)), "FFK":((6,0),(-5,2))}
keys = {}
arms = ("unmodified","aromatic term")
for (_,seq,n,term),xy in main.items():
    group = arms.index(term) if seq in offsets and n!=200 and term in arms else 2
    col = (ink,green,grey)[group]
    point, = a.plot(*xy,marker="o",ms=(5.3,4.5,4.3)[group],mec=col if group==1 else "white",
                    mew=1 if group==1 else .5,mfc="white" if group==1 else col,
                    ls="none",zorder=3 if group<2 else 2)
    keys[group] = point
    if group < 2:
        dx,dy = offsets[seq][group]
        a.annotate(seq,xy,xytext=(dx,dy),textcoords="offset points",
                   color=col,ha="left" if dx>0 else "right",va="center",weight="bold")
a.legend([keys[i] for i in range(3)],["Terms retained","Aromatic term removed","Other 22 conditions"],
         ncol=3,loc="lower left",bbox_to_anchor=(0,1.03),frameon=False,columnspacing=2.1,
         borderpad=0,borderaxespad=0,handlelength=1,handletextpad=.4)


def compared(tag,top,title,note,labels):
    h = 33 + len(labels)*16
    ax = panel(tag,top,h,title,note,12)
    ax.set(xlim=(0,459),ylim=(h,0))
    ax.axis("off")

    def lab(x,y,s,c=ink,weight="normal",size=8.5,align="center"):
        ax.text(x,y,s,ha=align,va="center",color=c,weight=weight,fontsize=size)
    lab(-16,19,"Sequence" if tag=="b" else "Bead set",muted,align="left")
    for i,group in enumerate(labels):
        y = 36 + i*16
        lab(-16,y,group if tag=="b" else group.capitalize(),weight="bold",align="left")
    for j,(metric,base,zero,mult,digits,scale) in enumerate((
        ("One-site partners per peptide",52,208,15,2,(-3,0,2)),
        ("Post-contact connectivity (%)",274,402,1.33,1,(-10,0,40)))):
        lab(base+81,5,metric,weight="bold",size=8.9)
        lab(base,19,"Retained",ink)
        lab(base+44,19,"Removed",green)
        lab(base+85,19,"Δ" if j==0 else "Δ (pp)",muted)
        ax.plot([zero+mult*scale[0],zero+mult*scale[-1]],[27,27],lw=.5,color=grey)
        for tick in scale:
            x = zero+mult*tick
            lab(x,19,str(tick).replace("-","−"),muted,size=8)
            ax.plot([x,x],[25.5,27],lw=.5,color=grey)
        ax.plot([zero,zero],[27,h-5],lw=.65,color=grey)
        for i,group in enumerate(labels):
            y = 36+i*16
            u,v,d = pairs[group][:,j]
            # Cancel floating-point noise at exact half steps before display only.
            shown = Decimal(str(round(float(d),10)))
            lab(base,y,f"{u:.{digits}f}")
            lab(base+44,y,f"{v:.{digits}f}",green)
            lab(base+85,y,f"{shown:+.{digits}f}".replace("-","−"),weight="bold")
            ax.plot([zero,zero+mult*d],[y,y],lw=5,color=muted,solid_capstyle="butt")
    return ax


b = compared("b",218,"Separated aromatic residues: both terms removed",
             "Six conditions from a  ·  ≥5% per cluster",["WDF","WKW","FKF"])
c = compared("c",318,"WFD: aromatic term removed",
             "≥6 peptides per cluster  ·  Neither comparison enters r",["adapted","original"])
fig.text(20/W,8/H,"Δ = removed − retained; bars show the change from zero.   pp = percentage points.",
         fontsize=8.3,ha="left",va="center",color=muted)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,axes=[a,b,c],panel_ids=list("abc"),
    # Only the scatter panel requires room for a horizontal axis and its title.
    column_groups=[["a","b"],["b","c"]],json_out=str(HERE/"alignment.json"),
    tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True,strict=True)
fig.savefig(out.with_suffix(".pdf"), metadata={"CreationDate":None})
fig.savefig(out.with_suffix(".svg"), metadata={"Date":None})
fig.savefig(out.with_suffix(".png"), dpi=600)
plt.close(fig)
