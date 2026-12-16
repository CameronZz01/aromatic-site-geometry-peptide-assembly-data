"""Compose the supplementary molecular plate from the two authenticated PyMOL panels."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

h=Path(__file__).resolve().parent;m=json.loads((h/"SELECTION_RESULT.json").read_text())
fig=plt.figure(figsize=(7.1,3.85),layout=None)
title=["One WKW site engaged","Both WKW sites engaged"]
for col,key in enumerate(("strict","three")):
    off=.045+.50*col;r=m["panels"][key]
    fig.text(off,.96,chr(97+col),fontweight="bold",fontsize=13)
    fig.text(off+.045,.96,title[col],fontsize=11,fontweight="bold")
    if r is None:fig.text(off,.50,"No example in the selected frame",fontsize=9);continue
    fig.text(off+.045,.902,f'KWW #{r["X_peptide"]}  /  WKW #{r["Y_peptide"]}',fontsize=8.7,color="#494950")
    ax=fig.add_axes([off-.01,.315,.46,.58]);ax.imshow(plt.imread(h/(key+".png")));ax.axis("off")
    # Registered 2x2 contact key; axes explicitly identify site numbers, not residue type alone.
    t=fig.add_axes([off+.17,.085,.23,.193]);t.set_xlim(0,2);t.set_ylim(2,0);t.set_aspect("equal")
    for i in range(2):
        for j in range(2):
            hit=r["mask"] & (1<<(2*i+j))
            t.add_patch(Rectangle((j,i),1,1,facecolor="#414650" if hit else "#ffffff",edgecolor="#aeb1b6",lw=.75))
            if hit:t.text(j+.5,i+.5,"+",color="white",ha="center",va="center",fontsize=11,fontweight="bold")
    t.set_xticks([.5,1.5],["W1","W3"],fontsize=8,color="#106452")
    t.set_yticks([.5,1.5],["W2","W3"],fontsize=8,color="#674399")
    t.tick_params(axis="both",length=0,pad=3)
    for s in t.spines.values():s.set_visible(False)
    t.set_xlabel("WKW",fontsize=8,color="#106452",labelpad=1)
    t.set_ylabel("KWW",fontsize=8,color="#674399",labelpad=3)
out=h.parent/"figure_S18_kw_pair_layouts"
for ext in (".png",".pdf"):
    fig.savefig(out.with_suffix(ext),dpi=320,facecolor="white")
plt.close(fig)
