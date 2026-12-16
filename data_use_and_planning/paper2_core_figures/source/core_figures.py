"""Paper 2 figure proofs from accepted saved outputs and fixed technical snapshots."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2] / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
BUILD = HERE.parent / "build"
CI = BASE / "CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124"
GEO = BASE / "GEOMETRIC_OPPORTUNITY_20261124"
CONFIGS = ("AA-C", "AA-F")
ARMS = ("separated", "unbiased", "near")
COL = {"AA-C":"#0072B2", "AA-F":"#D55E00"}
INK, GRAY, GRID = "#203347", "#566879", "#dde5eb"
GREEN, PURPLE = "#007F68", "#875D9A"
plt.rcParams.update({
    "svg.fonttype": "none", "svg.hashsalt": "paper2-core-figures", "font.family": "DejaVu Sans",
    "font.size": 8.3, "axes.titlesize": 9, "axes.labelsize": 8.3, "text.color": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": GRAY,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.75,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})


def load(p):
    return json.loads(p.read_bytes())


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def bound(base, file, digest):
    p = base / file
    if sha(p) != digest:
        raise ValueError(f"source binding changed: {file}")
    return load(p)


def figure(title, scope, h=3.1):
    f = plt.figure(figsize=(7.35, h))
    f.text(0.035, .985, title, weight="bold", fontsize=12, va="top")
    f.text(0.035, .892 if h < 3.7 else .925, scope, fontsize=8, va="top", color=GRAY)
    return f


def panel(ax, label, title):
    ax.set_title(f"({label})  {title}", loc="left", fontweight="bold", pad=7)


def save(fid, name):
    BUILD.mkdir(exist_ok=True)
    for ext in ("svg", "png"):
        opts = {"metadata": {"Date": None}} if ext == "svg" else {"dpi": 205}
        fid.savefig(BUILD/f"{name}.{ext}", **opts)
    plt.close(fid)


def mean_trace(ax, series, color, positions):
    for row in np.array(series).T:
        ax.plot(positions, row, "o-", color=GRAY, lw=.7, alpha=.51, ms=3, zorder=2)
    avg = np.mean(series, axis=1)
    ax.plot(positions, avg, "D-", color=color, lw=1.75, ms=5, zorder=3)
    return avg


def intervention(res, values):
    main = res["primary"]
    starts = res["start_order"]
    assert starts == ["A p1","A p2","A p3","B p1","B p2","B p3"]
    assert len(values["runs"]) == 24
    f = figure("Changing the WFD component shifts contact direction in both models",
               "32 peptides: 24 WFD + 8 WDF  |  WDF unrestrained  |  Primary window: 10–299 ns", 3.95)
    gs = f.add_gridspec(2, 3, left=.115, right=.975, top=.805, bottom=.29,
                        wspace=.51, hspace=.0, height_ratios=[1, .01])
    payload = {}
    for i, conf in enumerate(CONFIGS):
        ax = f.add_subplot(gs[0,i])
        series = [main["reference"]["values"][conf]]
        for key in ("far","near"):
            rows = {f'{r["batch"]} p{r["packing"]}':r for r in values["runs"]
                    if (r["configuration"],r["arm"])==(conf,key)}
            assert set(rows)==set(starts)
            for name in starts:
                assert rows[name]["parent_run_id"].endswith(name.replace(" ","__"))
            series.append([rows[name]["windows"]["main"]["delta_prime"] for name in starts])
        t = main["question1"][conf]
        assert np.allclose(np.subtract(series[2],series[1]),t["tau"],atol=1e-14)
        assert max(t["tau"])<0
        ordered = [series[j] for j in (1,0,2)]
        for x, row in enumerate(ordered):
            offset = np.linspace(-.105,.105,len(starts))
            ax.scatter(x+offset,row,s=14,facecolor="white",edgecolor=GRAY,linewidth=.82,zorder=3)
            ax.plot(x+.19,np.mean(row),marker="D",ms=5,color=COL[conf],ls="none",zorder=4)
        ax.axhline(0, color=GRAY, lw=.8, ls="--")
        ax.set(ylim=(-.176,.208), xlim=(-.19,2.30), xticks=[0,1,2],
               xticklabels=["Separated","Unbiased","Near"])
        ax.tick_params(axis="x", labelsize=7)
        ax.grid(axis="y", color=GRID, lw=.55)
        panel(ax,"ab"[i],conf)
        if i == 0:
            ax.set_ylabel("Strict-dual share difference\n(WDF minus WFD)")
        else:
            ax.tick_params(labelleft=False)
        ax.text(.5,-.29,f'Near − separated: {t["mean"]:+.3f}\n95% CI [{t["lo"]:+.3f}, {t["hi"]:+.3f}]',
                ha="center",va="top",transform=ax.transAxes,fontsize=7.6)
        payload[conf] = {"start_order":starts, "unbiased":series[0], "separated":series[1], "near":series[2],
                         "tau":t["tau"], "tau_mean":t["mean"], "tau_interval":[t["lo"],t["hi"]]}
    ax = f.add_subplot(gs[0,2])
    gap = [main["question2"]["far"]["G_arm"],main["reference"]["G_U"],main["question2"]["near"]["G_arm"]]
    for x,g in enumerate(gap):
        v=g["value"]
        ax.errorbar(x,v,yerr=[[v-g["lo"]],[g["hi"]-v]], color=GREEN if x==2 else GRAY,
                    capsize=3, marker="D", ms=4.3, lw=1.2)
    ax.axhline(0, color=GRAY, lw=.8, ls="--")
    ax.set(ylim=(-.038,.206),xlim=(-.30,2.34),xticks=[0,1,2],xticklabels=["Separated","Unbiased","Near"])
    ax.tick_params(axis="x",labelsize=7)
    ax.grid(axis="y",color=GRID,lw=.55)
    panel(ax,"c","Model difference")
    ax.set_ylabel("AA-F minus AA-C")
    ax.text(.5,-.29,"Near: gap reduction supported.\nSeparated: geometries not matched.",
            ha="center",va="top",transform=ax.transAxes,fontsize=7.0)
    payload["between_models"]={arm:{k:g[k] for k in ("value","lo","hi")} for arm,g in zip(ARMS,gap)}
    f.text(.035,.027,"Open points: six starts in the same left-to-right order in each group. Diamonds: equal-start means.\n"
           "Bars in (c): 95% intervals. Unbiased is a reference distribution, not an intermediate imposed distance.",
           color=GRAY,fontsize=7,linespacing=1.28)
    save(f,"01_intervention")
    return payload


def joint_layout(pers, den):
    starts = ("A__p1","A__p2","A__p3","B__p1","B__p2","B__p3")
    windows = ("main","main_shift300")
    both = ("SAME","CROSS","E3","E4")
    f = figure("The contact pool and its layout composition can change together",
               "24 WFD + 8 WDF  |  Same six paired starts per configuration in both windows", 7.5)
    gs = f.add_gridspec(3, 4, left=.122,right=.974,top=.858,bottom=.134,
                        wspace=.49,hspace=.82,height_ratios=[1,.93,.86])
    layout, saved = {}, {}
    for i,(config,window) in enumerate((c,w) for c in CONFIGS for w in windows):
        members = {}
        for arm in ("FAR","NEAR"):
            members[arm] = [pers["runs"][f'ciaa__X24Y08__{config.replace("-","_")}__{arm}__{s}']["windows"][window]
                            for s in starts]
        groups = [members[key] for key in ("FAR","NEAR")]
        saved[config,window] = groups
        q_m = [[100*sum(r["q"]["X>Y"][k] for k in both) for r in grp] for grp in groups]
        ax = f.add_subplot(gs[0,i])
        avg = mean_trace(ax,q_m,COL[config],[0,1])
        for x, v in enumerate(avg):
            a = ax.annotate(f"{v:.1f}%", (x,v), xytext=(5,5),textcoords="offset points",fontsize=7.4,
                            color=COL[config],weight="bold")
            a.set_path_effects([patheffects.withStroke(linewidth=1.9,foreground="white")])
        ax.set(xlim=(-.16,1.39), ylim=(3,32), xticks=[0,1],xticklabels=["Separated","Near"], yticks=[5,15,25])
        ax.tick_params(axis="x",labelsize=7)
        ax.grid(axis="y",color=GRID,lw=.55)
        panel(ax,"abcd"[i],f"{config} · {'primary' if window=='main' else 'shifted'}")
        if i==0:
            ax.set_ylabel("Both use two sites\namong contacts (%)")
        else:
            ax.tick_params(labelleft=False)
        layout[config+"|"+window]={"start_order":starts,"q_both_pct":q_m}
    yroles = {"WDF total":("PARTNER2",*both),"Both two-site":both,"One edge":("E1",)}
    summary = {}
    for i,config in enumerate(CONFIGS):
        groups = saved[config,"main"]
        ff,fn = [np.array([r["opportunity"]["X>Y"]["contact_frequency"] for r in grp]) for grp in groups]
        split = {}
        paired = {}
        for name,codes in yroles.items():
            qf,qn = [np.array([sum(r["q"]["X>Y"][c] for c in codes) for r in grp]) for grp in groups]
            ft = (fn-ff)*(qn+qf)/2
            ct = (qn-qf)*(fn+ff)/2
            total = fn*qn-ff*qf
            assert np.allclose(ft+ct,total,atol=1e-14)
            split[name] = [float(np.mean(x))*100 for x in (ft,ct,total)]
            paired[name] = [list(100*x) for x in (ft,ct,total)]
        old = next(r["summary"] for r in den["contrasts"] if (r["configuration"],r["window"])==(config,"main"))
        assert abs(split["WDF total"][2]/100-old["p_sY"]["mean"])<1e-12
        assert abs(split["Both two-site"][2]/100-old["p_M"]["mean"])<1e-12
        ax = f.add_subplot(gs[1,2*i:2*i+2])
        panel(ax,"ef"[i],f"{config} · Frequency and composition")
        for y,(name,(fr,co,tot)) in enumerate(split.items()):
            ax.barh(y-.18,fr,.28,color=GRAY,label="Frequency term" if y==0 else None)
            ax.barh(y+.15,co,.28,color=GREEN,hatch="//",label="Composition term" if y==0 else None)
            ax.plot(tot,y,marker="D",markerfacecolor="white",markeredgecolor=INK,ms=5.3,ls="none",
                    label="Total" if y==0 else None,zorder=3)
        ax.axvline(0,color=INK,lw=.65)
        ax.set(yticks=range(3),yticklabels=list(yroles) if i==0 else [""]*3,ylim=(2.48,-.49),xlim=(-1.52,2.12),
               xticks=[-1,0,1,2],xlabel="Near − separated (percentage points)")
        ax.tick_params(axis="y",labelsize=7.4,pad=2)
        ax.grid(axis="x",color=GRID,lw=.55,zorder=0)
        if not i:
            ax.legend(loc="upper left",bbox_to_anchor=(.0,-.41),ncol=3,frameon=False,fontsize=7.15,
                      columnspacing=1.05,handletextpad=.45,borderaxespad=0)
        ax = f.add_subplot(gs[2,2*i:2*i+2])
        panel(ax,"gh"[i],f"{config} · Contact frequency by pair type")
        rates = {}
        lab = ["WFD–WFD","WFD–WDF","WDF–WDF"]
        for k,(name,typ) in enumerate(zip(lab,("X>X","X>Y","Y>Y"))):
            vals = [100*np.mean([r["opportunity"][typ]["contact_frequency"] for r in grp]) for grp in groups]
            rates[name] = vals
            ax.bar(k-.17,vals[0],.29,color="white",edgecolor=GRAY,hatch="//",lw=1,
                   label="Separated" if k==0 else None)
            ax.bar(k+.17,vals[1],.29,color=GREEN,label="Near" if k==0 else None)
        ax.set(ylim=(0,20),yticks=[0,5,10,15,20],xticks=range(3),xticklabels=lab)
        if not i:
            ax.set_ylabel("Contacts per opportunity (%)")
            ax.legend(loc="upper left",bbox_to_anchor=(.0,-.23),ncol=2,frameon=False,fontsize=7.1,
                      borderaxespad=0)
        ax.grid(axis="y",color=GRID,lw=.55)
        summary[config]={"split_pp_order_frequency_composition_total":split,
                         "paired_split_pp_order_frequency_composition_total":paired,
                         "frequency_pct_order_separated_near":rates}
    f.text(.035,.025,"(e–h) Primary window. Each total is per possible pair–time opportunity. The product terms are descriptive, not causal.",
           fontsize=7,color=GRAY)
    save(f,"02_joint_layout")
    return {"layout":layout,"primary_opportunity":summary}


def snapshot(arm, masks, readable, source_hashes, ax):
    rid = f"ciaa__X24Y08__AA_F__{arm}__A__p1"
    rel = f"coordinates/{rid}/COORDINATE_MANIFEST.json"
    decl = bound(GEO/"adequacy",rel,source_hashes[rel])
    assert decl["source_run_id"] == rid and decl["status"] == "TECHNICAL_ONLY"
    assert decl["checks"]["replay"]["status"]=="PASS"
    fp = GEO/"adequacy"/Path(rel).parent/decl["arrays_file"]
    assert sha(fp)==decl["arrays_sha256"]
    with np.load(fp,allow_pickle=False) as a:
        species = a["species"]
        ti = a["time_ps"]
        assert len(ti)==12 and np.all(ti[:-1]<ti[1:])
        facts = np.argwhere(np.isin(a["original_contact_masks"],masks) &
                            (species=="WFD")[None,:,None] & (species=="WDF")[None,None,:] &
                            ((ti>=10000)&(ti<=299000))[:,None,None])
        assert len(facts)
        frame,i,j = map(int,facts[0])
        mask = int(a["original_contact_masks"][frame,i,j])
        box = a["box_nm"][frame]
        com = a["peptide_com_nm"][frame,[i,j]].copy()
        shift = np.zeros((2,3))
        shift[1] = -box*np.rint((com[1]-com[0])/box)
        com += shift
        pos = a["whole_heavy_nm"][frame,[i,j]]+shift[:,None,:]
        b = a["site_beads_nm"][frame,[i,j]]+shift[:,None,:]
        slot = a["site_bead_slot"][[i,j]]
        rc = a["ring_centers_nm"][frame,[i,j]]+shift[:,None,:]
        center = np.mean(com,axis=0)
        u = com[1]-com[0]
        u /= np.linalg.norm(u)
        d = pos.reshape(-1,3)-center
        orth = d-np.outer(d@u,u)
        _,_,vectors = np.linalg.svd(orth,full_matrices=False)
        v = vectors[0]
        if v[np.argmax(np.abs(v))]<0:
            v=-v
        R = np.column_stack([u,v])
        project = lambda x: (x-center)@R
        x = project(pos)
        names = (("W1","F2"),("W1","F3"))
        pcs=(PURPLE,GREEN)
        for m in range(2):
            ax.scatter(*x[m].T,s=7,alpha=.27,c=pcs[m],linewidths=0)
            bp=project(b[m])
            ax.scatter(*bp.T,s=29,facecolors=pcs[m],edgecolors="white",linewidths=.35,zorder=3)
            for h,(lx,ly) in enumerate(project(rc[m])):
                ax.annotate(names[m][h],(lx,ly),xytext=(-13 if m==0 else 4,7),textcoords="offset points",
                            fontsize=7.2,weight="bold",color=pcs[m],zorder=5)
        edges=[]
        for l in range(2):
            for r in range(2):
                bm=bool(mask & (1<<(2*l+r)))
                li,ri=np.flatnonzero(slot[0]==l),np.flatnonzero(slot[1]==r)
                diff=b[0,li][:,None,:]-b[1,ri][None,:,:]
                diff_mic=diff-box*np.rint(diff/box)
                ds=np.linalg.norm(diff_mic,axis=-1)
                ia,ib=np.unravel_index(np.argmin(ds),ds.shape)
                dist=float(ds[ia,ib])
                assert (dist<=.60)==bm
                if bm:
                    p,q=b[0,li[ia]],b[1,ri[ib]]
                    shown=bool(np.linalg.norm((p-q)-diff_mic[ia,ib])<1e-6)
                    if shown:
                        ax.plot(*project(np.stack([p,q])).T,"--",lw=1.3,alpha=.85,color=GRAY,zorder=2)
                    edges.append({"WFD_site":names[0][l],"WDF_site":names[1][r],"distance_nm":dist,
                                  "drawn_under_common_image":shown})
        ax.set_title(f"{'(a) Separated' if arm=='FAR' else '(b) Near'} · {readable}",loc="left",weight="bold",pad=6)
        ax.set_aspect("equal",adjustable="box")
        ax.axhline(0,color=GRID,lw=.5,zorder=0)
        ax.axvline(0,color=GRID,lw=.5,zorder=0)
        ax.text(.01,-.185,f"{ti[frame]/1000:g} ns · WFD {i+1} / WDF {j+1} · {len(edges)} site edges",
                transform=ax.transAxes,fontsize=7.6,color=GRAY,va="top")
        return {"run_id":rid,"time_ns":float(ti[frame]/1000),"pair_1_based":[i+1,j+1],
                "mask_decimal":mask,"visible_edges":edges,"x_span":float(np.abs(x[:,:,0]).max()),
                "y_span":float(np.abs(x[:,:,1]).max())}


def molecular_examples():
    manifest=load(GEO/"adequacy/COORDINATE_SOURCES.json")
    hashes = {s["path"]:s["sha256"] for s in manifest["source_manifests"]}
    f = figure("Two MD snapshots illustrate the counted contact layouts",
               "AA-F · 24 WFD + 8 WDF · A/p1 · illustrations selected by existing layout masks",3.9)
    ax,bx = f.subplots(1,2)
    f.subplots_adjust(left=.105,right=.97,top=.81,bottom=.235,wspace=.22)
    ex = {"FAR":snapshot("FAR",(3,12),"WDF strict dual",hashes,ax),
          "NEAR":snapshot("NEAR",(7,11,13,14),"both use two sites",hashes,bx)}
    xmax=max(x["x_span"] for x in ex.values())+.23
    ymax=max(x["y_span"] for x in ex.values())+.22
    for a in (ax,bx):
        a.set(xlim=(-xmax,xmax),ylim=(-ymax,ymax),xlabel="Projected coordinate (nm)")
    ax.set_ylabel("Projected coordinate (nm)")
    f.text(.035,.084,"WFD",color=PURPLE,fontsize=8,weight="bold")
    f.text(.108,.084,"WDF",color=GREEN,fontsize=8,weight="bold")
    f.text(.181,.084,"Faint points: heavy atoms. Solid dots: mapped aromatic beads. Dashed: nearest mapped pair for a recorded edge.",fontsize=7.3,color=GRAY)
    f.text(.035,.036,"The panels show different pairs, not a transition. Edges are defined in 3D. Distances in this projection are illustrative.",
           fontsize=7.3,color=GRAY)
    save(f,"00_molecular_examples")
    return ex


def main():
    binding = load(CI/"ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json")["result_sha256"]
    d = {key:bound(CI,f"direction/{key}.json",binding[f"direction/{key}.json"]) for key in ("RESULTS","VALUES","PER_RUN")}
    stage = load(GEO/"ROOT_STAGE_ACCEPTANCE.json")
    den = bound(GEO,"RUN_DENOMINATOR/DENOMINATORS.json",stage["sha256"]["RUN_DENOMINATOR/DENOMINATORS.json"])
    report = {
        "source_sha256":{k:binding[f"direction/{k}.json"] for k in d},
        "denominator_sha256":stage["sha256"]["RUN_DENOMINATOR/DENOMINATORS.json"],
        "intervention":intervention(d["RESULTS"],d["VALUES"]),
        "layout":joint_layout(d["PER_RUN"],den),
        "examples":molecular_examples(),
        "scope":"Plot transcriptions and illustrative projections of saved coordinate snapshots. The product split is post hoc. No original trajectory decoded or new MD run.",
    }
    (BUILD/"CORE_FIGURE_DATA.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
