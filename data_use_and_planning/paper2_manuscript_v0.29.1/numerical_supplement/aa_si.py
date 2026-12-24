"""Supporting Information S53. Build from portable numerical source data."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, stdev

SOURCE = Path(__file__).resolve().parent / "source" / "aa29"
WINDOWS = {"main": "10–299", "shift": "310–599"}
SYSTEMS = ("WFD/WDF", "KWW/WKW")
MODELS = ("AA-C", "AA-F")
CUTS = ("atom_0.40", "atom_0.45", "atom_0.50", "atom_0.55")
PRIMARY = CUTS[1]
MAPPED = "map_0.60"


def read(name):
    with (SOURCE / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(name, fields, n):
    rows = read(name)
    by = {tuple(r[k] for k in fields.split()): r for r in rows}
    assert len(by) == len(rows) == n
    return by


def table(caption, labels, rows):
    def line(row):
        assert len(row) == len(labels)
        return "| " + " | ".join(row) + " |"
    return "**Table " + caption + "\n\n" + "\n".join(
        [line(labels), line(["---"] + ["---:"] * (len(labels) - 1))] +
        [line(row) for row in rows])


def ci(m, l, h, n=2):
    return f"{float(m):+.{n}f} [{float(l):.{n}f}, {float(h):.{n}f}]".replace("-", "−")


def reclassification():
    # Class order: none, single edge, X alone, Y alone, joint.
    classes = (0, 1, 1, 3, 1, 2, 4, 4, 1, 4, 2, 4, 3, 4, 4, 4)
    matrices = defaultdict(Counter)
    for r in read("layout_matrix"):
        i = int(r["mapped_mask"])
        group = matrices[r["window"], r["criterion"]]
        for j in range(16):
            group[classes[i], classes[j]] += int(r[f"atomic_{j}"])
    result = []
    for w, label in WINDOWS.items():
        for c in CUTS:
            mat = matrices[w, c]
            assert sum(mat.values()) == 48 * 555072
            original = sum(n for (i, j), n in mat.items() if i > 0)
            mult = sum(n for (i, j), n in mat.items() if i >= 2)
            changed = mult - sum(mat[i, i] for i in (2, 3, 4))
            lost = sum(mat[i, 0] for i in range(1, 5))
            gained = sum(mat[0, j] for j in range(1, 5))
            if w == "main":
                assert (original, mult) == (2950423, 1301609)
                if c == PRIMARY:
                    assert (changed, lost, gained) == (435736, 363882, 102)
            result.append([label, c[-4:], f"{original:,}", f"{lost:,}", f"{gained:,}",
                           f"{mult:,}", f"{changed:,}", f"{100*changed/mult:.2f}"])
    return result


def render():
    s = index("summary_responses", "window criterion system config metric", 1000)
    z = index("cross_model_welch", "window criterion system metric", 120)
    p = index("paired_start_diffs", "window criterion system config start_id", 240)
    t1, t2, t3 = [], [], []
    for w, label in WINDOWS.items():
        for c in CUTS + (MAPPED,):
            positives = Counter()
            for system in SYSTEMS:
                joint = []
                for model in MODELS:
                    key = w, c, system, model
                    def estimate(metric, n=2):
                        line = s[key + (metric,)]
                        return ci(line["mean"], line["ci95_lo"], line["ci95_hi"], n)
                    starts = [v for k, v in p.items() if k[:4] == key]
                    assert len(starts) == 6
                    all_d = [float(r["d_X2_all_pct"]) - float(r["d_Y2_all_pct"]) for r in starts]
                    positives["possible"] += sum(x > 0 for x in all_d)
                    for metric in ("X_minus_Y_cont_pp", "SX_minus_SY_mol", "h1_shared_plus_other_pct"):
                        positives[metric] += int(s[key + (metric,)]["n_pos"])
                    if system == SYSTEMS[0]:
                        d = s[key + ("h1_disjoint_pct",)]
                        assert (float(d["ci95_lo"]) <= 0 <= float(d["ci95_hi"])) == (c == CUTS[0])
                    if c == PRIMARY:
                        cols = [system[:3], model, label]
                        t1.append(cols + [estimate("h1_shared_plus_other_pct"),
                                          estimate("h1_single_shared_pct"), estimate("U")])
                        m = mean(all_d)
                        radius = 2.570581835636305 * stdev(all_d) / 6**0.5
                        t2.append(cols + [estimate("X_minus_Y_cont_pp"), ci(m, m-radius, m+radius),
                                          estimate("SX_minus_SY_mol", 3)])
                        joint.append(estimate("M_cont_pct"))
                r = z[w, c, system, "M_cont_pct"]
                assert float(r["ci95_hi"]) > 0
                assert (float(r["ci95_lo"]) <= 0) == (w == "shift" and system == SYSTEMS[0])
                if c == PRIMARY:
                    t3.append([system, label] + joint +
                              [ci(r["aaf_minus_aac"], r["ci95_lo"], r["ci95_hi"])])
            assert positives["h1_shared_plus_other_pct"] == 24
            assert positives["possible"] == positives["X_minus_Y_cont_pp"] == (
                23 if c == MAPPED and w == "shift" else 24)
            assert positives["SX_minus_SY_mol"] == (12 if w == "main" and c in CUTS[2:] else 11)

    chunks = [
        "## S53. Aromatic contacts measured directly between ring atoms",
        "Bringing the two aromatic rings closer increased the fraction of peptide–frames in which both rings contacted the same partner while the peptide also contacted another neighbor. This response persisted when we defined contacts directly from ring atoms, even though many individual contacts changed class (Figure S27).",
        "### Contact definitions and paired comparisons",
        "We reanalyzed the 48 atomistic trajectories in Figure 7 (28.8 μs). We specified the atom selections, cutoffs, windows, and comparisons after examining the mapped contacts but before calculating the ring-atom responses. In each mixture, X denotes the 24 restrained peptides and Y the eight unrestrained peptides. Changes are near minus separated for WFD/WDF and short minus middle for KWW/WKW, with X listed first. For the single-peptide analysis we used WFD as the primary comparison and KWW as a descriptive extension.",
        "We reconstructed each peptide relative to its first atom in the orthorhombic periodic box. Two sites on different peptides were in contact if the minimum image distance between any two ring heavy atoms was at most 0.45 nm. We used CG, CD1, CD2, NE1, CE2, CE3, CZ2, CZ3, and CH2 for Trp and CG, CD1, CD2, CE1, CE2, and CZ for Phe, excluding CB in both cases. This definition measures proximity irrespective of ring orientation. We also evaluated 0.40, 0.50, and 0.55 nm and retained the 0.60 nm mapped-bead definition (Table S2a) for comparisons across resolutions.",
        "Each run contributed 2,891 frames at 0.1 ns intervals in each of two windows (10–299 and 310–599 ns). We computed each measure within a run and subtracted the two settings at the same start. Tables S115–S117 give mean changes at 0.45 nm with individual two-sided 95% paired *t* intervals across six starts per mixture and model (5 degrees of freedom). For the difference between models, we used a two-sample Welch interval on the two independent sets of six changes. Intervals are unadjusted for multiple comparisons. Both windows and all definitions reuse the same runs.",
        "### Partner coexistence on one peptide",
        "For each X peptide we counted aromatic partners among all 31 other peptides. The two site lists had lengths N₁ and N₂, with I partners in common and U = N₁ + N₂ − I distinct partners. Each of the 69,384 X peptide–frames per run and window fell into one of five states: no partner, only one site used, both sites used with disjoint lists, one shared partner alone, or a shared partner plus at least one other partner. The last state includes peptides with several shared partners.",
        table("S115. Changes in partner coexistence and coordination.** The first two responses are changes in the percentage of all X peptide–frames (percentage points, pp). ΔU is the change in the mean number of distinct partners per X peptide, including zeros.",
              ["X", "Model", "Window (ns)", "Shared + other (pp)", "Sole shared (pp)", "ΔU"], t1),
        "The shared-plus-other state increased at all six starts in every mixture and model under all five definitions in both windows. For KWW in AA-C the primary-window interval for ΔU included zero. Here the fraction with a shared partner and other neighbors rose by 31.90 pp, while the fractions with disjoint lists and with only one site used fell by 18.37 and 13.83 pp, respectively. These changes describe populations, not transitions between states.",
        "### Two sides of an unlike contact",
        "Each X–Y pair counted once per frame. We counted C_X when both X sites contacted Y and C_Y when both Y sites contacted X. Joint use (M) cancels when both counts have a common denominator. D counts contacting unlike pair–frames and T counts all 555,072 possible unlike pair–frames per window. For partners per peptide, we divided C_X by 24 × 2,891 and C_Y by 8 × 2,891.",
        table("S116. Difference between the changes on X and Y.** Contact gives ΔX₂ − ΔY₂ using D. Possible gives the change in (C_X − C_Y)/T (both in pp). Per peptide gives the change in the difference in shared unlike partners per molecule (X minus Y; Table S83).",
              ["X", "Model", "Window (ns)", "Contact (pp)", "Possible (pp)", "Per peptide"], t2),
        "Both pair denominators favored X at 24 of 24 starts for each ring-atom cutoff in each window. With mapped beads, 24 of 24 favored X in the primary window and 23 of 24 in the later window. Per peptide, the corresponding primary-window counts were 11 of 24 at 0.40 and 0.45 nm and with mapped beads, and 12 of 24 at 0.50 and 0.55 nm. All five gave 11 of 24 in the later window.",
        table("S117. Joint two-site use among contacting unlike pairs.** Changes in M (pp) and their direct between-model contrast (AA-F minus AA-C, Welch interval).",
              ["Mixture", "Window (ns)", "ΔM, AA-C", "ΔM, AA-F", "Difference"], t3),
        "Under all five definitions, the response of joint use was more positive in AA-F than in AA-C in the primary window for both mixtures. In the later window the interval for the model difference included zero for WFD/WDF but remained positive for KWW/WKW.",
        "### Which contacts changed class?",
        "For each unlike pair we encoded the four possible site contacts in sequence order (X₁Y₁, X₁Y₂, X₂Y₁, X₂Y₂) with weights 1, 2, 4, and 8. The sum identifies one of 16 layouts. We grouped these into no contact, a single edge (E1), two sites used only by X, two sites used only by Y, and joint use (M). M includes two disjoint edges, three edges, or four edges. Reclassification compares two definitions applied to the same frame.",
        table("S118. Reclassification of unlike pair–frames relative to 0.60 nm mapped beads.** Counts pool 48 runs within a window. Lost and gained are contacts unique to the mapped and ring-atom definitions, respectively. Among mapped contacts with at least two edges (Multi), Changed counts those assigned to another class, including no contact. The last column divides Changed by Multi.",
              ["Window (ns)", "Cutoff (nm)", "Mapped", "Lost", "Gained", "Multi", "Changed", "Changed (%)"],
              reclassification()),
        "At 0.45 nm, 12.33% of all mapped contacts in the primary window lost every edge, whereas 33.48% of mapped contacts with multiple edges changed class. For example, the three-edge contact in Figure 7b retained all three edges at 0.45 nm. At 0.40 nm the 0.445 nm edge fell outside the cutoff, leaving only KWW using both sites.",
        "![Changes in partner states and two-site use across contact definitions, with reclassification of mapped contacts](figures/figureS27.png)",
        "**Figure S27. Cutoff sensitivity in two observation windows and contact reclassification in the primary window.** (a–d) Points and bars show mean changes and individual 95% paired *t* intervals across six starts per mixture and model. Filled and open symbols denote 10–299 and 310–599 ns, respectively. Changes are near minus separated for WFD/WDF and short minus middle for KWW/WKW. Shading marks the 0.45 nm ring-atom cutoff. (a,b) Changes in the percentage of X peptide–frames with a shared partner plus another neighbor (a) or with two nonempty, disjoint partner lists (b). Only at 0.40 nm did the WFD/WDF intervals in b include zero in both models and both windows. (c,d) Difference between sides and joint two-site use among contacting unlike pairs. (e,f) Each row gives the distribution (%) of ring-atom classes for a single mapped class across 48 runs. Zero denotes an exact zero. At 0.45 nm, 102 previously uncounted pair–frames contributed to the E1 column in the mapped no-contact row (less than 0.05%).",
        "### Numerical checks",
        "We verified the mapped WFD state counts against the original analysis and checked that each reclassification matrix reproduced both sets of layout counts. For the AA-F near run of WFD/WDF starting from A/p1, an independent calculation without distance prefiltering reproduced the five state counts, the total distinct partner count, and the 16 unlike-pair layout counts at all four atomic cutoffs over all 2,891 primary-window frames. Separate checks of 12 frames tested distance symmetry and cutoff nesting. The numerical supplement includes run-level counts, paired differences, intervals, and the full 16-by-16 matrices."
    ]
    return "\n\n".join(chunks)


if __name__ == "__main__":
    print(render())
