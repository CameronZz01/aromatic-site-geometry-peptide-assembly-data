"""Draw Figure S3 from s3.values.csv."""
import csv
import hashlib
import json
from math import isclose, sqrt
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from PIL import Image
import audit_panel_alignment as audit

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1]/"figures"
WINDOWS = [("main", "Primary", "Primary window, 10–299 ns"),
           ("main_shift300", "Shifted", "Later window, 310–599 ns")]
GROUPS = [(c, a) for c in ("AA-C", "AA-F") for a in ("near", "far")]
ARMS = {"near": "Near", "far": "Separated"}
METHODS = {"six_parent_mean": "All distances", "layer_mean": "Target range",
           "registered": "Weighted bins"}
INK, RULE = "#203347", "#c5d1db"
COLOURS = {"AA-C": "#0072ad", "AA-F": "#b34e11"}


def draw(rows):
    mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "font.size": 8, "text.color": INK, "xtick.color": INK, "axes.labelcolor": INK,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "s3-rmse",
                         "figure.facecolor": "white", "savefig.facecolor": "white"})
    fig, axes = plt.subplots(1, 2, figsize=(178/25.4, 79/25.4), dpi=600)
    fig.subplots_adjust(left=0.252, right=0.966, bottom=0.145, top=0.894, wspace=0.125)
    def offset(transform, x, y=0):
        return transform + ScaledTranslation(x/72, y/72, fig.dpi_scale_trans)
    for k, ax in enumerate(axes):
        ax.set(xlim=(0, 16), ylim=(14.25, -0.7), yticks=[], xticks=range(0,17,4))
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set(color="#889bad", linewidth=0.55)
        ax.tick_params(axis="x", length=2.5, width=0.55, labelsize=7.5)
        for x, title, size in [(0, "ab"[k], 10)]:
            ax.text(0,1,title,transform=offset(ax.transAxes,x,7),va="bottom",weight="bold",fontsize=size)
        for i,(conf,arm) in enumerate(GROUPS):
            middle = i*3.85+1
            colour = COLOURS[conf]
            if not k:
                for dy, s in [(-0.5,conf), (0.5,ARMS[arm])]:
                    ax.text(0,middle+dy,s,transform=offset(ax.transData,-122),va="center",
                            color=colour,weight="bold" if dy<0 else "normal")
            if i:
                ax.axhline(middle-1.925, xmin=-0.72 if not k else 0, xmax=1,
                           clip_on=False, color=RULE, linewidth=0.5)
            for j, method in enumerate(METHODS.values()):
                y = middle+j-1
                if not k:
                    ax.text(0,y,method,transform=offset(ax.transData,-72),va="center")
                value = rows[12*k+3*i+j][5]
                ax.barh(y,value,height=0.53,color=colour,linewidth=0)
    fig.text(0.609,0.025,"RMSE of Δ′ (percentage points)",ha="center",va="bottom",fontsize=8.4)
    fig.canvas.draw()
    audit.require_matplotlib_panel_alignment(fig, json_out=HERE/"s3.alignment.json",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True)
    fig.savefig(OUT/"figureS3.pdf", metadata={"CreationDate":None})
    fig.savefig(OUT/"figureS3.svg", metadata={"Date":None})
    fig.savefig(OUT/"figureS3.png", dpi=600)
    plt.close(fig)



with (HERE/"s3.values.csv").open() as stream:
    rows = list(csv.reader(stream))[1:]
assert len(rows)==24
for i,row in enumerate(rows):
    assert row[0]==WINDOWS[i//12][1] and row[1]==GROUPS[(i//3)%4][0] and row[2]==ARMS[GROUPS[(i//3)%4][1]] and row[3]==list(METHODS)[i%3]
    row[5]=float(row[5])
draw(rows)
