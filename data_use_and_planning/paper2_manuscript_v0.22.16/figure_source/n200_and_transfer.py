"""Render the N200 intervention matrix and split the existing Figure 5 by rows.

Run with --project-root /path/to/project when building outside the project.
No trajectories are read. The WFD input is the signed 11-10 batch summary;
the transfer panels are crops of the v0.18.2 exports, not new estimates.
"""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import RectangleObject

PAPER = Path(__file__).resolve().parent.parent
OUT = PAPER / "figures"
REL = Path("peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ROLE_NORMALIZED_PAIR_20261110")
PINS = {"RESULTS.json":"3cd1608ba7742efb9404888987850c9f7c1981246b5b0adf3f31f8116316f87a",
        "ROOT_ACCEPTANCE.json":"7a5028e24581aec6b0d69eba6ed705b2053563ef1f7e3128747116f478bb6587"}
ORIGINAL = {"svg":"e4abe273e6ffe9723087202856899913bc2203bb0e9896846b11f170ddf61ad1",
            "pdf":"434a1e530556953d3f896280752e426ccd491b535f8f6d67c8b7260204370139",
            "png":"f93d1ff2c8843c41301ed5c2f35f410f29ad9763a40d08489fa282f8c5175c23"}
INK, MUTED, GRID = "#203347", "#526779", "#DDE5EB"

def pinned(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Source digest changed: {path}")
    return data

def data(source):
    acc, result = [json.loads(pinned(source / name, PINS[name])) for name in
                   ("ROOT_ACCEPTANCE.json", "RESULTS.json")]
    assert acc["ROOT_scientific_acceptance"] and acc["source_files_sha256"]["RESULTS.json"] == PINS["RESULTS.json"]
    part, = [p for p in result["parts"] if "earlier WFD term-operation four-cell design" in p["label"]]
    measurements = {}
    for g in part["corner_summaries"]:
        if g["lag_ns"] == 1 and g["window"] == "primary" and g["metric"].startswith("q."):
            vals = g["values"]
            assert len(vals) == 3 and abs(g["mean"] - sum(vals) / 3) < 1e-12
            measurements[g["cell"], g["batch"], g["metric"][2:]] = 100 * g["mean"]
    rows = {}
    for c in ("X|X","X|Y","Y|X","Y|Y"):
        for b in ("A","B"):
            q = {k:measurements[c,b,k] for k in ("ROW2","COL2","E3","E4","SAME","CROSS","E1")}
            assert abs(sum(q.values()) - 100) < 1e-8
            # The archived role-normalized table transposes the heterogeneous
            # Y|X contact masks to X-as-row. Convert back to designated target.
            target, partner = (q["COL2"],q["ROW2"]) if c == "Y|X" else (q["ROW2"],q["COL2"])
            rows[c,b] = (target, partner, q["E3"]+q["E4"])
    return rows

def draw(source):
    rows = data(source)
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":8.5,
                         "svg.fonttype":"none", "pdf.fonttype":42, "svg.hashsalt":"n200-quad",
                         "axes.labelcolor":INK, "text.color":INK, "xtick.color":MUTED,
                         "ytick.color":INK, "axes.edgecolor":GRID})
    fig, axs = plt.subplots(2,2,figsize=(7,2.58),sharey=True,sharex=True)
    fig.subplots_adjust(left=.242, right=.985, top=.856, bottom=.172, wspace=.13, hspace=.46)
    titles = ["Neither changed", "199 partners changed", "One target changed", "Both changed"]
    for ax,c,title in zip(axs.flat,("X|X","X|Y","Y|X","Y|Y"),titles):
        ax.set(xlim=(-.8,30.9),ylim=(-.46,2.47),xticks=[0,10,20,30],yticks=[2,1,0],
               yticklabels=["Target two-to-one","Partner two-to-one","Three or four edges"])
        ax.set_title(title, fontweight="bold", pad=2.1, loc="left",fontsize=8.7)
        ax.tick_params(axis="both",length=0,pad=3,labelsize=8)
        ax.set_axisbelow(True)
        ax.grid(axis="x",color=GRID,linewidth=.65)
        ax.spines[["top","left","right"]].set_visible(False)
        for b, off, shape, color, fill in (("A",.12,"o",INK,INK),("B",-.12,"^",INK,"white")):
            ax.scatter(rows[c,b], [2+off,1+off,off],s=17,marker=shape,facecolor=fill,
                       edgecolor=color,linewidth=.8,zorder=4)
    fig.legend(handles=[Line2D([],[],marker=m,ms=4.6,ls="none",color=INK,mfc=fc,
                              label=f"Batch {b}") for m,b,fc in (("o","A",INK),("^","B","white"))],
               loc="upper right",bbox_to_anchor=(.995,1.023),frameon=False,ncol=2,fontsize=8,
               columnspacing=.9,handlelength=1.1,handletextpad=.25)
    fig.text(.242,.93,"WFD  ·  200 peptides",fontsize=9.5,weight="bold",ha="left")
    fig.text(.60,.004,"Target–partner contact records (%)",ha="center",va="bottom",fontsize=8.5)
    for ext in ("pdf","png","svg"):
        fig.savefig(OUT / f"figure6_n200.{ext}", dpi=400,facecolor="white")
    plt.close(fig)
    for k,row in rows.items():
        print(*k,*(f"{v:.2f}" for v in row))

def split():
    for ext, sha in ORIGINAL.items():
        pinned(OUT / f"figure5_transfer.{ext}", sha)
    svg = "http://www.w3.org/2000/svg"
    ET.register_namespace("",svg); ET.register_namespace("xlink","http://www.w3.org/1999/xlink")
    for name,top,bottom,remove in (("figure5_rules",0,159,("axes_3","axes_4")),
                                   ("figureS_transfer_rmse",168,338.4,("axes_1","axes_2"))):
        h = bottom-top
        tree = ET.parse(OUT / "figure5_transfer.svg")
        root = tree.getroot()
        assert root.get("viewBox") == "0 0 504 338.4"
        root.set("viewBox",f"0 {top} 504 {h:g}"); root.set("height",f"{h:g}pt")
        parent = root.find(f"{{{svg}}}g[@id='figure_1']")
        for ax in remove:
            parent.remove(parent.find(f"{{{svg}}}g[@id='{ax}']"))
        tree.write(OUT / f"{name}.svg", encoding="utf-8", xml_declaration=True)
        with Image.open(OUT / "figure5_transfer.png") as im:
            assert im.size == (2800,1880)
            im.crop((0,round(top/338.4*im.height),im.width,round(bottom/338.4*im.height))).save(OUT / f"{name}.png",dpi=(400,400))
        page = PdfReader(OUT / "figure5_transfer.pdf").pages[0]
        box=RectangleObject((0,338.4-bottom,504,338.4-top))
        page.cropbox=box; page.mediabox=box
        writer=PdfWriter(); writer.add_page(page); writer.write(OUT / f"{name}.pdf")

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--project-root",type=Path)
    args = p.parse_args()
    root = args.project_root or next((path for path in PAPER.parents if (path/REL).is_dir()),None)
    if root is None: p.error("Pass --project-root with the signed project data.")
    draw(root / REL); split()
