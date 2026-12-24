"""Generate SI Section S54 from portable, pre-rounding exports. No MD reader required."""

import csv
import json
from collections import Counter
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
from statistics import mean


DATA = Path(__file__).resolve().parent / "source" / "aux29"


def records(name):
    with (DATA / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def num(x, places=2, signed=False):
    v = D(x).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)
    return format(v, "+f" if signed else "f").replace("-", "−")


def table(n, title, note, headers, rows):
    def line(values):
        assert len(values) == len(headers) <= 8
        return "| " + " | ".join(map(str, values)) + " |"

    return "\n".join([f"**Table S{n}. {title}** {note}", "", line(headers),
                      line(["---"] * 2 + ["---:"] * (len(headers) - 2)),
                      *map(line, rows)])


def chain():
    data = records("chain.tsv")
    assert len(data) == 56
    keys = {(r["model"], r["one_three"], r["adjacent"], r["peptides"]) for r in data}
    assert len(keys) == 56 and len({k[1:] for k in keys}) == 28
    assert {r["length"] for r in data} == {"4", "5", "7"}
    assert {r["peptides"] for r in data} == {"600", "1200"}
    # Counts test the direction of a contrast, not separation of replicate ranges.
    totals = {("M3", "main"): (28, 28, 17), ("M3", "late"): (28, 28, 15),
              ("M2", "main"): (12, 20, 9), ("M2", "late"): (10, 18, 12)}
    rows = []
    for model, label in [("M3", "Adapted M3"), ("M2", "M2.1")]:
        for family, count in [("All", 28), ("KFF", 16), ("KWW", 8), ("WFD", 4)]:
            group = [r for r in data if r["model"] == model and family in ("All", r["family"])]
            assert len(group) == count
            row = [label, family]
            for win in ("main", "late"):
                signs = []
                for r in group:
                    d, o, u = [D(r[k]) for k in (f"d_{win}_nm", f"O_{win}_pp", f"U_{win}")]
                    assert all(x.is_finite() and x != 0 for x in (d, o, u))
                    signs.append((d < 0, d * o < 0, o * u > 0))
                n = tuple(map(sum, zip(*signs)))
                if family == "All":
                    assert n == totals[model, win]
                row.extend(f"{a}/{count}" for a in n[1:])
            rows.append(row)
    return [
        "### Aromatic spacing and coordination in longer peptides",
        "In adapted Martini 3, the isomer with the closer aromatic sites shared a larger fraction of its partners in all 28 comparisons. In the primary window this isomer also had more distinct partners in all 16 KFF comparisons, none of the eight KWW comparisons, and one of four WFD comparisons.",
        table(119, "Isomer rankings in four-, five-, and seven-residue peptides.",
              "For each window we counted how often the isomer with closer sites had a higher sharing fraction (O) and how often the isomer with higher O had more distinct partners (U). Denominators count isomer comparisons. M3 and M2.1 denote Martini 3 and 2.1.",
              ["Model", "Core", "Closer, higher O (primary)", "Higher O and U (primary)",
               "Closer, higher O (late)", "Higher O and U (late)"], rows),
        "We compared unrounded six-run means for each isomer pair and box size (Figure 8, columns 7–34; Tables S23 and S24). O averages the shared fraction among peptides with partners; U includes zeros. The 528 longer-chain runs in Table S22 contribute to both windows (primary, 0.5–299.5 ns; late, 300.5–599.5 ns). Some contrasts share an isomer. The counts describe rankings, including differences close to zero, rather than independent tests.",
    ]


def springs():
    data = records("springs.tsv")
    assert len(data) == 24
    by_run = {}
    for r in data:
        seq = r["sequence"]
        assert r["w_resids"] == {"SKWWS": "3,4", "SWKWS": "2,4"}[seq]
        n1, n2, i, u = (int(r[k]) for k in ("n1_sum", "n2_sum", "i_sum", "u_sum"))
        assert n1 + n2 - i == u and 0 <= i <= min(n1, n2)
        by_run[r["window"], seq, r["start"], r["arm"]] = [
            *(D(x) / 180000 for x in (n1, n2, n1 + n2, i, u)),
            D(r["B_nm"]), D(r["d_nm"]), D(r["O_pct"])]
    labels = ["N₁", "N₂", "L", "I", "U", "B (nm)", "d (nm)", "O (%)"]
    rows = []
    for seq in ("SKWWS", "SWKWS"):
        for j, label in enumerate(labels):
            signed_response = []
            for win in ("primary", "companion"):
                a, b = [[by_run[win, seq, str(k), arm][j] for k in range(1, 4)]
                        for arm in ("A", "SPRING0")]
                diff = [y - x for x, y in zip(a, b)]
                signed_response.extend(diff)
                if win == "primary":
                    digits = 2 if j == 7 else 3
                    rows.append([seq, label, num(mean(a), digits), num(mean(b), digits),
                                 *[num(f(diff), digits, True) for f in (mean, min, max)]])
            assert min(signed_response) > 0 or max(signed_response) < 0
    return [
        "### How the two Trp sites divide their partners",
        "Turning off the five backbone springs increased the number of partners at each Trp site in both pentapeptides. The two lists overlapped more in SKWWS and less in SWKWS. In SWKWS the decline in overlap added to the increase in distinct partners even as the backbone span shortened.",
        table(120, "Within-sequence effects of removing backbone springs in Martini 2.1.",
              "On and Off are means with the original and zero spring constants, respectively. Δ is the mean of three paired differences (Off minus On); Min and Max are their extremes. Differences in O are in percentage points. Values are rounded after subtraction.",
              ["Sequence", "Measure", "On", "Off", "Δ", "Min", "Max"], rows),
        "N₁ and N₂ count partners of the first and second Trp in sequence order. Their sum L counts each of the I shared partners twice; U = L − I counts each partner once. Counts include all 180,000 peptide–frames per run (600 peptides, 300 frames, 50.5–349.5 ns). B is the distance between the two Trp backbone beads and d the separation of their aromatic sites. Both are mean distances, unlike the mean squares in Table S30.",
        "The 12 runs are separate from Table S22. Starts were matched across spring settings within each sequence (see Table S4c for between-sequence comparisons). Every change in Table S120 retained its sign in all three starts in the earlier window (0.5–299.5 ns), which shares 250 of 300 frames with the primary window.",
    ]


def concentrations():
    runs = records("concentration.tsv")
    assert len(runs) == len({r["run_id"] for r in runs}) == 120
    assert Counter(r["source_type"] for r in runs) == {
        "measured_xtc_header": 108, "verified_basic_site_json": 12}
    springs_c = {r["run_id"]: D(r["peptide_mM"]) for r in records("springs.tsv")
                 if r["window"] == "primary"}
    sets = {
        "cg_collective_term_operation": "Torsions",
        "cg_wfd_orientation_strength_k25_k5": "Intermediate k",
        "cg_wfd_original_Q5_TC5": "Q5/TC5",
        "cg_wfd_mixed_Q4_TC5": "Q4/TC5",
        "cg_wfd_mixed_Q5_SC4": "Q5/SC4",
        "cg_wfd_distance_orientation_24": "Distance × k",
        "cg_m21_pentapeptide_springs": "Springs",
    }
    groups = {}
    for r in runs:
        assert r["window_ns"] == "50.5-349.5" and r["n_frames"] == "300"
        n = int(r["n_peptides"])
        seq, c = r["sequence"], D(r["conc_mM"])
        assert c.is_finite() and c > 0
        assert (int(r["na_count"]), int(r["cl_count"])) == (
            (723 + n, 723) if seq in ("WDF", "WFD") else (723, 723 + n))
        if r["source_type"] == "verified_basic_site_json":
            assert r["dataset"] == "cg_m21_pentapeptide_springs"
            assert abs(springs_c[r["run_id"]] - c) < D("1e-10")
        groups.setdefault((r["dataset"], n, seq), []).append(c)
    assert len(groups) == 14
    rows = []
    for key, label in sets.items():
        for k, n, seq in sorted(groups):
            if k == key:
                values = groups[k, n, seq]
                rows.append([label, seq, f"{n:,}", len(values), *map(num, (mean(values), min(values), max(values)))])
    assert sum(r[3] for r in rows) == 120
    return [
        "### Peptide concentrations in the coarse-grained intervention runs",
        table(121, "Peptide concentrations during production (mM).",
              "Mean, Min, and Max summarize 120 run means over 50.5–349.5 ns. Torsions, intermediate k, and distance × k used adapted Martini 3; the other WFD rows identify the terminal/ring bead assignments. The spring runs used Martini 2.1. Table S22 reports the separate chain-context series.",
              ["Series", "Peptide", "Per box", "Runs", "Mean", "Min", "Max"], rows),
        "For 108 runs we calculated the peptide concentration in each of 300 frames at 1 ns intervals from the instantaneous box volume, then averaged over frames. For the 12 spring runs we averaged the six archived 50-frame block means of the same quantity. The 600- and 1,200-peptide systems differ in concentration and counterion number as well as box population.",
        "The formulations used 723 NaCl pairs plus one counterion per peptide (Na⁺ for WFD and WDF, Cl⁻ for the other sequences). Ion counts came from individual topology or coordinate files for the 24 distance × k and 12 mixed-bead runs, reference topologies for the other 72 Martini 3 runs, and the archived composition for the 12 spring runs.",
    ]


def examples():
    metadata = json.loads((DATA / "examples.json").read_text(encoding="utf-8"))
    ext, comp = (metadata["wfd_examples"][k] for k in ("extended", "compact"))
    assert [(r["mol_1based"], r["time_ps"]) for r in (ext, comp)] == [(8, 245000), (11, 255000)]
    assert "hetaa__" in ext["source"] and "NEAR" in comp["source"]
    p = metadata["access"]
    assert p["arm"] == "s1_k5_N" and p["mol_1based"] == 134 and p["time_ps"] == 200500
    assert (p["n_trials"], p["n_self_open"], p["n_neighbor_blocked"], p["n_all_open"]) == (384, 66, 63, 3)
    t = metadata["triad"]
    assert t["time_ps"] == 160000 and t["run_id"] == "AA_F__A__p1__short"
    for pair, expected in [("KWW5_WKW29", (2, 2)), ("KWW5_WKW25", (3, 2))]:
        values = t["full_matrices_nm"][pair].values()
        assert tuple(sum(v <= c for v in values) for c in (0.45, 0.40)) == expected
    return [
        "### Selection of molecular illustrations",
        "**WFD conformations (Figure 1a).** We selected two AA-F conformations from WFD/WDF mixtures (batch A, packing 1) by mapped separation and torsion angle (Table S2a). The extended example is WFD 8 at 245 ns in the unrestrained mixture; the compact example is WFD 11 at 255 ns in the near arm. These examples illustrate geometry, not the relative populations of the two conformations.",
        "**Probe paths (Figure 4a).** We selected WFD 134 at 200.5 ns in packing 1 (target separation 0.80 nm, k = 5 kJ/mol) to show both blocked and open paths. Of 384 rigid-probe trials, 66 cleared the frozen target alone and three of these cleared all 600 peptides (Section S50). Only the local shell is drawn, with foreground neighbors omitted for visibility. The inset shows a probe from the library; its arrow and target bead are schematic.",
        "**Two simultaneous interfaces (Figure 7b).** We used the same frame and molecules as in Section S18 (AA-F, short arm, batch A, packing 1, 160 ns). Figure S2 marks the mapped contacts. Figure 7b joins the nearest ring heavy atoms for each contacting site pair, using minimum-image distances from KWW 5 to WKW 29 and WKW 25. The 0.445 nm edge to WKW 25 is present at 0.45 nm and absent at 0.40 nm.",
    ]


def render():
    return "\n\n".join(["## S54. Chain context, simulation conditions, and molecular illustrations",
                        *chain(), *springs(), *concentrations(), *examples()])


if __name__ == "__main__":
    print(render())
