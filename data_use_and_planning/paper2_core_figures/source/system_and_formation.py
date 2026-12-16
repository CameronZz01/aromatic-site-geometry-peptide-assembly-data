#!/usr/bin/env python3
"""Chemistry and matched-frame plates for Paper 2. No trajectory decoding.

The chemistry plate states a common tripeptide backbone and explicit residue
side groups. The 32 markers in its box are counts, not Cartesian coordinates.
The CG plate uses all A, H and OFF arms at 150.5 ns for the available matched
start-2 time-series frames, fixing IDs/times by inventory before inspecting any
image. Those scenes are already present and independently graph-validated.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np

from formation import load_curves

ROOT = Path(__file__).resolve().parents[1]
D2 = ROOT.parents[1] / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
OLD = D2 / "PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs"
CI = D2 / "CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs"
MORPHO = D2 / "MORPHOLOGY_RENDER_20261112"
PYMOL = Path("/Applications/PyMOL.app/Contents/MacOS/PyMOL")

TIME_PS = 150500
ARMS = ("A", "H", "OFF")
RUNS = {seq: [f"{prefix}{arm}" for arm in ARMS]
        for seq, prefix in (("KWW", "KWW_slo2_"), ("WFD", "WFD_r2_"))}
SCENE_DIGESTS = {
    "KWW_slo2_A":   ("74b047d1674628c5bde6fc76126b5bafdf4f1cf6bf2d3b5ca963caac2d500ef5",
                     "9b1315d1b6f37ca7d5233c5c1cac4526877baf2d5e28ba00e1671dd4123c3b0f"),
    "KWW_slo2_H":   ("64a3ab0dbc87325be91b283715bb38b36ea768a1bc4f5ee5ad8a8ee1a820fd33",
                     "6b4c40595eb5e64a8d6ef21478dfd67bd91a85edf523858d87ac78e43c353d79"),
    "KWW_slo2_OFF": ("63c7f68e53c23fcaf86e84ccbe8cd35d7b882c1926fb90ba7d9d54dce66feb3b",
                     "eb1c7c8a2a82a9ee93b71c8e121bde795c59d190d49d2ce597c30626e030d3a7"),
    "WFD_r2_A":     ("897759a6a1202c3d41149c6a5365cd0df10d4625d5f32f872905a034f4622274",
                     "f11f772b44c48e182554f621d4205a51fdf44a8cdc6c88857120d8715d944767"),
    "WFD_r2_H":     ("0484d3913b3dbe1a361124efe3d9b301f13443764b106153412b2bb7d3f55123",
                     "4916c47b9fa9017e97369692fa01b89a4462dba4033d48589b56fb428f1b4f70"),
    "WFD_r2_OFF":   ("e1b191b000b3061db85969b603345ffe3a845898e5ec436a8487dd6b181c3a6f",
                     "dada43a21b2932f4f8a32fba85e8b23a6085f67a278558d1932ba6639b0f2cd7"),
}

INK, MUTED = "#212b36", "#4d5a68"
WFD_COLOR, WDF_COLOR = "#8952a1", "#00785e"
SITE, SITE_BG = "#23567d", "#e8f2fa"
NEUTRAL_BG = "#f0f1f3"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path, section):
    active = False
    for line in path.read_text().splitlines():
        line = line.split(";", 1)[0].strip()
        if match := re.fullmatch(r"\[\s*([\w-]+)\s*\]", line):
            active = match.group(1) == section
        elif active and line and not line.startswith("#"):
            yield line.split()


def validate_chemistry():
    group_charges = []
    res = {"TRP": "W", "PHE": "F", "LYS": "K", "ASP": "D"}
    sides = {"W": 0, "F": 0, "K": 1, "D": -1}
    for seq in ("KWW", "WKW", "WFD", "WDF"):
        for config in ("C", "F"):
            top = (OLD / f"hetaa__K24W08__AA_{config}__N32__HIGH__A__p3"
                   if seq in {"KWW", "WKW"} else
                   CI / f"ciaa__X24Y08__AA_{config}__NEAR__A__p1")
            rows = list(records(top / f"peptide_{seq}.itp", "atoms"))
            by_pos = [[r for r in rows if int(r[2]) == i] for i in range(1, 4)]
            assert len(rows) == sum(map(len, by_pos))
            assert "".join(res[items[0][3][-3:]] for items in by_pos) == seq
            charges = [sum(float(r[6]) for r in items) for items in by_pos]
            assert np.allclose(charges, [sides[a] + t for a,t in zip(seq, (1,0,-1))],
                               atol=1e-4)
            assert {"CA", "C", "N"} <= {r[4] for r in by_pos[0]}
            last_atoms = {r[4] for r in by_pos[2]}
            assert {"OT1", "OT2"} <= last_atoms or "OXT" in last_atoms
            group_charges.append((seq, config, charges))
            if seq in {"WFD", "WDF"}:
                comps = dict((key, int(n)) for key,n in records(top / "topol.top", "molecules"))
                assert comps["Protein_WFD"] == 24 and comps["Protein_WDF"] == 8
                by_arm = [top, top.with_name(top.name.replace("__NEAR__", "__FAR__"))]
                for arm in by_arm:
                    groups = re.findall(r"^pull-group\d+-name\s*=\s*(\w+)$",
                                        (arm / "production.mdp").read_text(), re.M)
                    assert set(groups) == {f"WFD{i:02d}_{r}" for i in range(1,25) for r in "TP"}
                    assert len(groups) == 48
    return group_charges


def render_bond(ax, p, q, color=INK, double=False):
    ax.plot((p[0],q[0]),(p[1],q[1]),color=color,lw=1.1,solid_capstyle="round")
    if double:
        raise ValueError("Use draw_ring's inner double lines for aromatics.")


def draw_ring(ax, coords, doubles, color):
    center = np.mean(coords, axis=0)
    for i in range(len(coords)):
        p, q = np.asarray(coords[i]), np.asarray(coords[(i + 1) % len(coords)])
        render_bond(ax, p, q, color)
        if i in doubles:
            p_in = .82 * p + .18 * center
            q_in = .82 * q + .18 * center
            render_bond(ax, .78*p_in+.22*q_in, .78*q_in+.22*p_in, color)


def draw_phenyl(ax, x, y):
    r = .31
    points = [(x+r*math.cos(i*math.pi/3), y+r*math.sin(i*math.pi/3)) for i in range(6)]
    draw_ring(ax, points, (0,2,4), SITE)
    q = points[3]
    render_bond(ax, q, (q[0]-.24, q[1]), SITE)
    ax.text(q[0]-.25,q[1],"–CH₂",ha="right",va="center",fontsize=7.3,color=SITE)


def draw_indole(ax, x, y):
    # Indol-3-ylmethyl. Shared bond is between 3a and 7a; side group is
    # linked to C3 (not N1). Single and double lines encode connectivity only.
    p5 = [(x-.12,y+.19),(x-.40,y+.28),(x-.56,y+.04),
          (x-.40,y-.20),(x-.12,y-.16)]
    p6 = [p5[0],(x+.14,y+.34),(x+.40,y+.19),(x+.40,y-.16),(x+.14,y-.31),p5[4]]
    draw_ring(ax, p5, (1,), SITE)
    draw_ring(ax, p6, (0,2,4), SITE)
    c3 = p5[1]
    render_bond(ax,c3,(c3[0]-.19,c3[1]+.09),SITE)
    ax.text(c3[0]-.205,c3[1]+.09,"–CH₂",ha="right",va="center",fontsize=7.3,color=SITE)
    nx,ny = p5[3]
    ax.text(nx,ny,"NH",ha="center",va="center",fontsize=7.3,color=SITE,zorder=5,
            bbox={"facecolor":"white","edgecolor":"none","pad":.10})


def setup_style():
    plt.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"P2_system_fixed",
                         "font.family":"DejaVu Sans","font.size":9,
                         "font.weight":"normal","text.color":INK,
                         "figure.facecolor":"white","savefig.facecolor":"white"})


def save(fig, stem, description):
    fig.savefig(ROOT / "build" / f"{stem}.svg",
                metadata={"Description":description,"Date":"2026-11-25"})
    fig.savefig(ROOT / "build" / f"{stem}.png", dpi=260,
                metadata={"Description":description})
    plt.close(fig)


def chemistry():
    records_checked = validate_chemistry()
    fig = plt.figure(figsize=(8.7,5.1))
    a = fig.add_axes([.045,.115,.545,.77], xlim=(0,5.7),ylim=(0,4.8))
    b = fig.add_axes([.614,.115,.344,.77], xlim=(0,4),ylim=(0,4.8))
    for ax in (a,b):
        ax.axis("off")
    fig.text(.045,.975,"Sequence chemistry and WFD-only perturbation",fontsize=14,
             weight="bold",va="top")
    a.text(0,4.64,"a   Four tripeptides and their aromatic sites",fontsize=10.3,weight="bold")
    a.text(0,4.16,"⁺H₃N–CH(R₁)–C(=O)–NH–CH(R₂)–C(=O)–NH–CH(R₃)–COO⁻",
           fontsize=8.7,va="center")
    for x, i in zip((2,3.15,4.3),(1,2,3)):
        a.text(x,3.74,f"Position {i}",ha="center",fontsize=8.3,color=MUTED)
    for row,(seq,lab,col) in enumerate((("KWW","KWW",INK),("WKW","WKW",INK),
                                        ("WFD","WFD",WFD_COLOR),("WDF","WDF",WDF_COLOR))):
        y=3.38-.42*row
        a.text(.07,y,lab,va="center",weight="bold",color=col)
        for c,x in zip(seq,(2,3.15,4.3)):
            aromatic = c in "WF"
            a.add_patch(Rectangle((x-.29,y-.143),.58,.286,facecolor=SITE_BG if aromatic else NEUTRAL_BG,
                                  edgecolor=SITE if aromatic else "#aeb7c0",lw=.72))
            a.text(x,y,c,ha="center",va="center",color=SITE if aromatic else INK,
                   weight="bold" if aromatic else "normal")
    a.text(0,1.62,"R groups; blue denotes the two aromatic sites on each peptide.",fontsize=7.7,color=MUTED)
    draw_indole(a,1.52,.98)
    draw_phenyl(a,4.25,.98)
    a.text(1.34,.46,"W   Tryptophan",ha="center",fontsize=7.9,color=SITE,weight="bold")
    a.text(4.15,.46,"F   Phenylalanine",ha="center",fontsize=7.9,color=SITE,weight="bold")
    a.text(0,.01,"K  Lysine    –(CH₂)₄–NH₃⁺",fontsize=7.9)
    a.text(3.0,.01,"D  Aspartate    –CH₂–COO⁻",fontsize=7.9)
    b.text(0,4.64,"b   32-peptide all-atom box",fontsize=10.3,weight="bold")
    b.text(0,4.16,"24 WFD + 8 WDF in water and ions",fontsize=8.9)
    b.add_patch(Rectangle((.04,1.89),3.82,1.94,lw=.85,edgecolor="#6f7b88",
                          facecolor="#f8fafc"))
    for j in range(4):
        for i in range(8):
            xy = (.34+i*.43,3.57-j*.45)
            if j < 3:
                b.add_patch(Circle(xy,.104,fc=WFD_COLOR,ec=INK,lw=.4))
            else:
                b.add_patch(Rectangle((xy[0]-.091,xy[1]-.091),.182,.182,
                                      fc=WDF_COLOR,ec=INK,lw=.4))
    b.text(0,1.66,"Markers count molecules; spacing is schematic.",fontsize=7.25,color=MUTED)
    b.text(0,1.30,"24 WFD: bias each W₁–F₂ ring-center distance",fontsize=8,weight="bold",color=WFD_COLOR)
    b.text(.07,.95,"Near: 0.60 nm upper wall",fontsize=8)
    b.text(.07,.65,"Separated: 0.70–0.95 nm flat-bottom interval",fontsize=8)
    b.text(.07,.35,"Unrestrained: neither wall",fontsize=8)
    b.text(0,.015,"8 WDF: no added ring-distance bias",fontsize=8.3,color=WDF_COLOR,weight="bold")
    fig.text(.045,.035,"Residue connectivity and simulated ionic groups shown; stereochemistry and 3D positions are not encoded.",
             fontsize=7.5,color=MUTED)
    save(fig,"06_study_design",
         "Shared uncapped backbone, explicit side groups and numbered aromatic positions. "
         "Eight production ITPs checked for sequence/protonation and 24 WFD + 8 WDF "
         "topologies and restraints checked locally; no raw trajectory/data process.")
    print("Chemistry verified:", records_checked, flush=True)


def matched_scenes():
    index=ROOT/"build"
    manifest_path=MORPHO/"MANIFEST.json"
    assert sha(manifest_path)=="d385bb42c03834a1fab6c2cefd2603ac82a0a3552dfe0d272ce552b7bbbbce85"
    with manifest_path.open() as f:
        manifest=json.load(f)
    renderer=MORPHO/"scripts/render_scene.py"
    assert sha(renderer)==manifest["files_sha256"]["scripts/render_scene.py"]
    validation_path=MORPHO/"VALIDATION.json"
    assert sha(validation_path)==manifest["files_sha256"]["VALIDATION.json"]
    with validation_path.open() as f:
        validation=json.load(f)
    assert validation["summary"]["frames_not_equal"]==0
    t, series, _, _=load_curves()
    ind=int(np.where(t==TIME_PS/1000)[0].item())
    jobs, verified=[],[]
    for seq, runs in RUNS.items():
        for arm, run in zip(ARMS,runs):
            prefix=MORPHO/"scenes"/f"{run}_t{TIME_PS:07d}"
            pdb, meta=prefix.with_suffix(".pdb"),prefix.with_suffix(".json")
            assert (sha(pdb),sha(meta))==SCENE_DIGESTS[run]
            data=json.loads(meta.read_text())
            assert data["run"]==run and data["time_ns"]==TIME_PS/1000 and data["molecules"]==600
            match=[line for line in validation["frames"]
                   if line["run"]==run and line["time_ps"]==TIME_PS]
            assert len(match)==1 and match[0]["equal"] and match[0]["site_masks_equal"]
            qa = match[0]
            assert qa["links_registered"]==qa["links_mine"]==data["links"]
            lcc=float(series[seq][arm][1,ind])
            assert lcc==data["largest_component"]==qa["lcc_registered"]==qa["lcc_mine"]
            count=data["six_largest_sizes"][0]
            assert abs(600*lcc-count)<1e-9
            jobs.append((run,str(pdb)))
            verified.append({"run":run,"arm":arm,"time_ns":TIME_PS/1000,"n_largest":count,
                             "lcc":lcc,"scene":str(pdb.relative_to(D2))})
    assert PYMOL.is_file(), "PyMOL launcher unavailable"
    with tempfile.TemporaryDirectory(prefix="paper2-cg-scenes-") as temp:
        temp=Path(temp)
        joblist=temp/"jobs.json"
        all_jobs=[{"pdb":pdb, "png":str(temp/f"{run}.png"),"size":950,
                   "view":"iso","style":"components"} for run,pdb in jobs]
        joblist.write_text(json.dumps(all_jobs))
        run=subprocess.run([str(PYMOL),"-cq",str(renderer),"--",str(joblist)],
                           capture_output=True,text=True,timeout=240,check=True,cwd=str(MORPHO))
        assert all(Path(job["png"]).is_file() for job in all_jobs), run.stdout[-2000:]
        fig, aa=plt.subplots(2,3,figsize=(8.6,5.9))
        fig.subplots_adjust(left=.10,right=.985,top=.830,bottom=.113,hspace=.24,wspace=.055)
        fig.text(.07,.973,"Component renderings at a matched time and start",fontsize=14,weight="bold",va="top")
        fig.text(.07,.914,"600 peptides; 150.5 ns; initialization 2 in each sequence and arm",fontsize=9,color=MUTED)
        labels={"A":"A: both terms retained","H":"H: aromatic term off","OFF":"OFF: both terms off"}
        for i,(ax,job,data) in enumerate(zip(aa.ravel(),all_jobs,verified)):
            ax.imshow(plt.imread(job["png"]))
            ax.set_axis_off()
            label=f'{data["n_largest"]}/600 in largest component'
            ax.text(.5,-.03,label,ha="center",va="top",transform=ax.transAxes,fontsize=8.2)
            if i<3:
                ax.set_title(labels[data["arm"]],fontsize=8.7,weight="bold",pad=3)
            if i%3==0:
                seq=data["run"].split("_")[0]
                ax.text(-.08,.5,seq,rotation=90,ha="right",va="center",
                        transform=ax.transAxes,fontsize=11,weight="bold")
        fig.text(.070,.049,"Blue: largest component. Other colors: other components. All images wrapped into the periodic box.",
                 fontsize=7.75,color=MUTED)
        fig.text(.070,.023,"Each panel is one frame, not a morphology estimate. Use the trajectories for time-course comparisons.",
                 fontsize=7.75,color=MUTED)
        save(fig,"07_matched_formation_frames",
             "Existing CG scenes, selected by prespecified inventory rule matched 150.5 ns/start 2, "
             "all A, H, OFF arms. Root-accepted arrays and six deposited scene-validation rows "
             "agree exactly for the reported largest-component sizes. Box image projection PBC-wrapped. "
             "Raster PyMOL panels, vector labels and layout.")
    print("Matched CG snapshots:",json.dumps(verified,ensure_ascii=False),flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--only",choices=("system","frames"))
    opt=cli.parse_args()
    setup_style()
    if opt.only != "frames":
        chemistry()
    if opt.only != "system":
        matched_scenes()
