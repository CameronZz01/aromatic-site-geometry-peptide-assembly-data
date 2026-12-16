"""Figure S7: partner two-ring use from the same six paired starts on two denominators."""
from collections import defaultdict
import csv
import hashlib
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import transforms
from scipy.stats import t
from audit_panel_alignment import require_matplotlib_panel_alignment

ROOT = Path(__file__).resolve().parents[1]
STEM = "figureS7_denominators"
COUNTS = ROOT / "tables" / "figure3_arm_counts.tsv"
PREVIOUS = ROOT / "tables" / "v0223_new_numbers.tsv"
STARTS = ("A1", "A2", "A3", "B1", "B2", "B3")
ARMS = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}
CONFIG = {"AA-C": ("#0072ad", "o"), "AA-F": ("#b34e11", "s")}
CLASSES = ("single", "strict_X", "strict_Y", "disjoint", "three", "four")
T = 24 * 8 * 2891


def read_counts():
    assert hashlib.sha256(COUNTS.read_bytes()).hexdigest() == "8681ed06567f29f182a2f32e3d19d264d150520cbd73f4e4247dd593ea3df4b1"
    readings = defaultdict(dict)
    with COUNTS.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pair, cfg, s, arm = (row[k] for k in ("pair","config","start","arm"))
            assert pair in ARMS and cfg in CONFIG and arm in ARMS[pair] and s in STARTS
            c = {k:int(row[k]) for k in CLASSES}
            d = sum(c.values())
            assert all(x >= 0 for x in c.values()) and 0 < d <= T
            y = sum(c[k] for k in ("strict_Y","disjoint","three","four"))
            assert arm not in readings[pair, cfg, s]
            readings[pair, cfg, s][arm] = (y / d, y / T)
    assert sum(map(len,readings.values())) == 48 and len(readings) == 24
    return readings


def summary(x):
    m = mean(x)
    h = t.ppf(.975, len(x)-1)*stdev(x)/sqrt(len(x))
    return m, m-h, m+h


def render():
    source = read_counts()
    with PREVIOUS.open() as f:
        check = {(r["block"],r["column"]):r["value"] for r in csv.DictReader(f,delimiter="\t") if r["row"] == "Partner total"}
    groups = [(pair,cfg) for pair in ARMS for cfg in CONFIG]
    plt.rcParams.update({
        "font.family":"sans-serif", "font.sans-serif":["DejaVu Sans","Arial"],
        "font.size":8, "xtick.labelsize":7.5, "ytick.labelsize":8,
        "axes.spines.top":False,"axes.spines.left":False,"axes.spines.right":False,
        "axes.linewidth":.6, "axes.edgecolor":"#546778", "text.color":"#203347",
        "axes.labelcolor":"#203347","xtick.color":"#203347","ytick.color":"#203347",
        "xtick.major.size":2.5, "ytick.major.size":0, "svg.fonttype":"none",
        "pdf.fonttype":42, "svg.hashsalt":"S7-denom-224"
    })
    fig, axes = plt.subplots(1,2,figsize=(178/25.4,55/25.4),sharey=True)
    fig.subplots_adjust(left=.21, right=.977, bottom=.23, top=.83, wspace=.20)
    ypos=(3.45,2.62,1.36,.53)
    for idx,(ax,ltr,title,block,lim,ticks) in enumerate(zip(
        axes,"ab",("Among contacting unlike pairs","Among all possible unlike pairs"),
        ("A share","A occupancy"),((-15,15),(-3,3)),((-15,-10,-5,0,5,10,15),(-3,-2,-1,0,1,2,3)))):
        for offset,word,weight in ((0,ltr,"bold"),(12,title,"semibold")):
            ax.text(0,1,word,transform=ax.transAxes+transforms.ScaledTranslation(offset/72,6.5/72,fig.dpi_scale_trans),
                    va="bottom",ha="left",fontsize=9 if not offset else 8,fontweight=weight)
        ax.set(xlim=lim,ylim=(0,3.92),xticks=ticks,xlabel="Change (percentage points)")
        ax.axvline(0,color="#6e7882",ls=(0,(2.6,2.6)),lw=.7,zorder=0)
        ax.axhline(2,color="#dde4eb",lw=.65,zorder=0)
        ax.set_yticks(ypos, [f"{pair}   {cfg}" for pair,cfg in groups])
        for y,(pair,cfg) in zip(ypos,groups):
            n,f = ARMS[pair]
            vals=[100*(source[pair,cfg,s][n][idx]-source[pair,cfg,s][f][idx]) for s in STARTS]
            m,lo,hi=summary(vals)
            txt=f"{m:+.2f} [{lo:.2f}, {hi:.2f}]".replace("-","−")
            assert check[block,f"{pair}, {cfg}"]==txt
            assert lim[0] < min(min(vals),lo) and max(max(vals),hi) < lim[1]
            col,mk=CONFIG[cfg]
            for j,val in enumerate(vals):
                ax.plot(val,y-.15+(j-2.5)*.042,marker=mk,ms=2.9,mfc="white",mec=col,mew=.65,ls="none")
            ax.errorbar(m,y+.10,xerr=[[m-lo],[hi-m]],fmt=mk,ms=4.8,color=col,
                        ecolor=col,capsize=2.3,lw=1.15,mew=.9)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig,json_out=ROOT/"review"/(STEM+".alignment.json"),
                                       require_panel_labels=True,strict=True)
    out=ROOT/"figures"/STEM
    fig.savefig(out.with_suffix(".pdf"),metadata={"CreationDate":None})
    fig.savefig(out.with_suffix(".svg"),metadata={"Date":None})
    fig.savefig(out.with_suffix(".png"),dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    render()
