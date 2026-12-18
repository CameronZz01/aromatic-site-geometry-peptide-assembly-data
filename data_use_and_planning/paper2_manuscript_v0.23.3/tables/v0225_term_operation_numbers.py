#!/usr/bin/env python3
"""v0.22.5: every number newly printed about the term-by-term removal of the
two designated orientation dihedrals, computed from the accepted result files
at full precision and rounded once.

Run without arguments to (re)write
    tables/v0225_term_operation_tables.md   (Table 5, Tables S46-S49 as markdown)
    tables/v0225_term_operation_numbers.tsv (long table, full precision)
Run with --check to verify that the generated tables and the listed prose
numbers are present verbatim in manuscript.md / supporting_information.md.

No trajectory is read. No new analysis is defined: all inputs are window means
already accepted (50.5-349.5 ns for the 600- and 1,200-peptide boxes,
0.5-299.5 ns for the 32-peptide boxes).
"""
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parent.parent
DER = ROOT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"

SRC = {
    "kww_site": DER / "SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/G4_H_HPRIME/CURRENT_ACCEPTANCE_20261017/SCIENCE_CAPTURE/output/FOUR_ARM_TABLES.json",
    "kww_graph": DER / "SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/G4_H_HPRIME/CURRENT_ACCEPTANCE_20261017/GRAPH_SCIENCE_CAPTURE/output/FOUR_ARM_GRAPH_R_TABLES.json",
    "wfd_four": DER / "G6_SINGLE_TERM6_20261024/COLLECTED/FOUR_ARM_RESULTS.json",
    "g6_aoff": DER / "G6_AOFF_PREPARATION_20261022/COLLECTED/RESULTS.json",
    "g1": DER / "G1_HIGH_AOFF_R_READ_20261018/GRAPH_PREPARATION_20261019/G1_LAYER_INTEGRATION_RESULTS.json",
    "n32_kww": DER / "SMALLBOX_CG32_20261017/SCIENCE_READ_20261018/POOLED_AND_BIGBOX.json",
    "n32_wfd": DER / "PARATERA_CLUSTER_20261023/E3_G6_CG_N32_LOW36/COLLECTED/E3_TABLES.json",
}
ARMS = ("A", "H", "HPRIME", "OFF")


def load(k):
    return json.loads(SRC[k].read_text())


def mean(v):
    return sum(v) / len(v)


def collect():
    """Return {peptide: {arm: {q: [three start values]}}} for q in d, O, LCC."""
    out = {}
    # ---- KWW four arms, WKW two arms (600 peptides)
    t = load("kww_site")["windows"]["primary"]
    kww = {a: {} for a in ARMS}
    for q in ("d", "O"):
        rows = sorted((r for r in t["member_rows"] if r["quantity"] == q), key=lambda r: r["common_start"])
        assert [r["common_start"] for r in rows] == ["slo1", "slo2", "slo3"], rows
        for a in ARMS:
            kww[a][q] = [r["endpoints"][a] for r in rows]
    wkw = {"A": {}, "OFF": {}}
    for g in t["group_rows"]:
        if g["quantity"] in ("d", "O"):
            wkw["A"][g["quantity"]] = list(g["WKW_A_reference"]["values"])
            wkw["OFF"][g["quantity"]] = list(g["WKW_OFF_reference"]["values"])
    g = load("kww_graph")
    rows = sorted((r for r in g["member_rows"] if r["metric"] == "largest_component_fraction"
                   and r["window"] == "primary" and r["block"] is None), key=lambda r: r["common_id"])
    assert len(rows) == 3
    for a in ARMS:
        kww[a]["LCC"] = [r[a] for r in rows]
    for r in g["fixed_and_matched_reference_rows"]:
        if r["metric"] == "largest_component_fraction" and r["window"] == "primary" and r["block"] is None:
            if r["reference"] == "fixed_WKW_A":
                wkw["A"]["LCC"] = list(r["reference_values"])
            if r["reference"] == "matched_WKW_OFF":
                wkw["OFF"]["LCC"] = list(r["reference_values"])
    out["KWW"], out["WKW"] = kww, wkw
    # ---- WFD four arms (600 peptides)
    t = load("wfd_four")["tables"]["primary"]
    wfd = {a: {} for a in ARMS}
    for q, key in (("d", "d_nm"), ("O", "O"), ("LCC", "LCC"), ("nF", "nF")):
        for a in ARMS:
            wfd[a][q] = list(t[key]["WFD_members"][a]["values"])
    out["WFD"] = wfd
    # ---- WDF two arms; WFD A/OFF cross-check from the same collector
    runs = {r["run_id"]: r["windows"]["primary"] for r in load("g6_aoff")["runs"]}
    wdf = {"A": {}, "OFF": {}}
    for a in ("A", "OFF"):
        ids = [f"WDF_r{i}_{a}" for i in (1, 2, 3)]
        wdf[a]["d"] = [runs[i]["basic"]["distance_mean_nm"] for i in ids]
        wdf[a]["O"] = [runs[i]["basic"]["O_mean_covered_peptides"] for i in ids]
        wdf[a]["LCC"] = [runs[i]["graph"]["largest_component_fraction_mean"] for i in ids]
        chk = [f"WFD_r{i}_{a}" for i in (1, 2, 3)]
        for q, f in (("d", lambda w: w["basic"]["distance_mean_nm"]),
                     ("O", lambda w: w["basic"]["O_mean_covered_peptides"]),
                     ("LCC", lambda w: w["graph"]["largest_component_fraction_mean"])):
            for x, y in zip(wfd[a][q], [f(runs[i]) for i in chk]):
                assert abs(x - y) < 1e-12, (a, q, x, y)
    out["WDF"] = wdf
    # ---- KFF family, largest component with both retained / both removed (1,200 peptides)
    cells = load("g1")["cells"]
    for s in ("KFF", "FFK", "FKF"):
        out[s] = {a: {"LCC": [cells[f"{s}_saz{i}_{a}"]["windows"]["primary"]["metrics"]["LCC_fraction"]
                              for i in (1, 2, 3)]} for a in ("A", "OFF")}
    return out


def n32():
    """1,3 isomer minus adjacent isomer, 32-peptide boxes, batches A and B."""
    res = {}
    k = load("n32_kww")
    for r in k["pooled_contrasts"]:
        if r["window"] == "primary" and r["quantity"] in ("O", "d"):
            pb = r["per_batch_C"]
            vals = [x if isinstance(x, (int, float)) else x.get("C", x.get("difference")) for x in pb]
            res[("KWW/WKW", r["configuration"], r["quantity"])] = vals  # already WKW minus KWW
    w = load("n32_wfd")
    for r in w["C_WFD_minus_WDF"]:
        if r["window"] == "primary" and r["quantity"] in ("O", "d"):
            res.setdefault(("WFD/WDF", r["configuration"], r["quantity"]), {})[r["batch"]] = -r["difference"]
    for key in list(res):
        if isinstance(res[key], dict):
            res[key] = [res[key]["A"], res[key]["B"]]
    return res


ARM_LABEL = {
    "KWW": {"A": "none", "H": "Trp–Trp", "HPRIME": "Lys–Trp", "OFF": "both"},
    "WFD": {"A": "none", "H": "Trp–Phe", "HPRIME": "Phe–Asp", "OFF": "both"},
    "WKW": {"A": "none", "OFF": "both"},
    "WDF": {"A": "none", "OFF": "both"},
}


def f3(x):
    return f"{x:.3f}".replace("-", "−")


def pct(x, nd=1):
    return f"{100 * x:.{nd}f}".replace("-", "−")


def sgn(x, nd=3):
    return (f"{x:+.{nd}f}").replace("-", "−")


def table5(D):
    L = ["| Peptide | Dihedral removed | *d* (nm) | Shared (%) | Largest component |", "|---|---|---:|---:|---:|"]
    for p in ("KWW", "WKW", "WFD", "WDF"):
        for a in ARMS:
            if a not in D[p]:
                continue
            L.append(f"| {p} | {ARM_LABEL[p][a]} | {f3(mean(D[p][a]['d']))} | {pct(mean(D[p][a]['O']))} | {mean(D[p][a]['LCC']):.2f} |")
    return "\n".join(L)


def table_starts(D, pair):
    L = ["| Peptide | Dihedral removed | *d* (nm), starts 1 / 2 / 3 | Mean | Shared (%), starts 1 / 2 / 3 | Mean | Largest component, starts 1 / 2 / 3 | Mean |",
         "|---|---|---|---:|---|---:|---|---:|"]
    for p in pair:
        for a in ARMS:
            if a not in D[p]:
                continue
            c = D[p][a]
            L.append("| {} | {} | {} | {} | {} | {} | {} | {} |".format(
                p, ARM_LABEL[p][a],
                " / ".join(f3(x) for x in c["d"]), f3(mean(c["d"])),
                " / ".join(pct(x, 2) for x in c["O"]), pct(mean(c["O"]), 2),
                " / ".join(f3(x) for x in c["LCC"]), f3(mean(c["LCC"]))))
    return "\n".join(L)


def contrasts(D):
    """Arithmetic accounting of each isomer contrast (1,3 minus adjacent), means of three starts."""
    rows = {}
    for adj, iso in (("KWW", "WKW"), ("WFD", "WDF")):
        for q in ("d", "O"):
            m = lambda p, a: mean(D[p][a][q])
            d_adj = m(adj, "OFF") - m(adj, "A")
            d_iso = m(iso, "OFF") - m(iso, "A")
            rows[(adj, iso, q)] = {
                "d_adj": d_adj, "d_iso": d_iso, "d_contrast": d_iso - d_adj,
                "share_adj": -d_adj / (d_iso - d_adj),
                "c_retained": m(iso, "A") - m(adj, "A"),
                "c_arom_only": m(iso, "A") - m(adj, "H"),
                "c_both": m(iso, "OFF") - m(adj, "OFF"),
                "h_only": m(adj, "H") - m(adj, "A"),
                "hp_only": m(adj, "HPRIME") - m(adj, "A"),
            }
    return rows


def table_contrast(C):
    L = ["| Pair and quantity | Adjacent isomer, both removed − none | 1,3 isomer, both removed − none | Change in contrast | Share from adjacent isomer | Contrast, none removed | Contrast, aromatic–aromatic dihedral removed in adjacent isomer only | Contrast, both removed in both isomers |",
         "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for (adj, iso, q), r in C.items():
        if q == "d":
            fmt = lambda x: sgn(x, 3)
            name = f"{iso} − {adj}, *d* (nm)"
        else:
            fmt = lambda x: sgn(100 * x, 2)
            name = f"{iso} − {adj}, shared (points)"
        L.append(f"| {name} | {fmt(r['d_adj'])} | {fmt(r['d_iso'])} | {fmt(r['d_contrast'])} | {100 * r['share_adj']:.1f}% | {fmt(r['c_retained'])} | {fmt(r['c_arom_only'])} | {fmt(r['c_both'])} |")
    return "\n".join(L)


CONF = (("M2", "Martini 2.1"), ("M3-A", "Adapted Martini 3, none removed"), ("M3-OFF", "Adapted Martini 3, both removed"))


def table_n32(N):
    L = ["| Contrast (1,3 isomer minus adjacent isomer) | " + " | ".join(n for _, n in CONF) + " |", "|---|---:|---:|---:|"]
    for pair, lab in (("KWW/WKW", "WKW − KWW"), ("WFD/WDF", "WDF − WFD")):
        for q, qn, f in (("d", "*d* (nm)", lambda x: sgn(x, 3)), ("O", "shared (points)", lambda x: sgn(100 * x, 2))):
            L.append(f"| {lab}, {qn} | " + " | ".join(" / ".join(f(x) for x in N[(pair, c, q)]) for c, _ in CONF) + " |")
    return "\n".join(L)


def prose(D, C, N):
    """Numbers printed in running text: (file, exact string)."""
    m = lambda p, a, q: mean(D[p][a][q])
    P = []
    ms, si = "manuscript.md", "supporting_information.md"
    # main text, term paragraph
    P += [(ms, f"from {f3(m('KWW','A','d'))} to {f3(m('KWW','H','d'))} nm"),
          (ms, f"from {pct(m('KWW','A','O'))}% to {pct(m('KWW','H','O'))}%"),
          (ms, f"left the separation at {f3(m('KWW','HPRIME','d'))} nm"),
          (ms, f"shared-neighbour fraction of {pct(m('KWW','HPRIME','O'))}%"),
          (ms, f"were {f3(m('KWW','OFF','d'))} nm and {pct(m('KWW','OFF','O'))}%"),
          (ms, f"from {f3(m('WFD','A','d'))} to {f3(m('WFD','H','d'))} nm"),
          (ms, f"from {pct(m('WFD','A','O'))}% to {pct(m('WFD','H','O'))}%"),
          (ms, f"by {sgn(C[('WFD','WDF','d')]['hp_only'])} nm and {sgn(100*C[('WFD','WDF','O')]['hp_only'],1)} points"),
          (ms, f"by {abs(m('WFD','HPRIME','nF')-m('WFD','A','nF')):.2f} per peptide")]
    kd = [h - a for h, a in zip(D["KWW"]["HPRIME"]["d"], D["KWW"]["A"]["d"])]
    P += [(ms, f"by no more than {max(abs(x) for x in kd):.3f} nm at any start")]
    # isomer paragraph
    P += [(ms, f"increased by {C[('KWW','WKW','d')]['d_iso']:.3f} nm in WKW and {C[('WFD','WDF','d')]['d_iso']:.3f} nm in WDF"),
          (ms, f"fell by {abs(100*C[('KWW','WKW','O')]['d_iso']):.1f} and {abs(100*C[('WFD','WDF','O')]['d_iso']):.1f} points"),
          (ms, f"{min(100*r['share_adj'] for r in C.values()):.0f}–{max(100*r['share_adj'] for r in C.values()):.0f}%"),
          (ms, f"larger separation by {abs(C[('KWW','WKW','d')]['c_arom_only']):.3f} nm and the smaller shared fraction by {100*C[('KWW','WKW','O')]['c_arom_only']:.1f} points"),
          (ms, f"closer by {C[('KWW','WKW','d')]['c_both']:.3f} nm and shared {abs(100*C[('KWW','WKW','O')]['c_both']):.1f} points more"),
          (ms, f"{abs(C[('WFD','WDF','d')]['c_arom_only']):.3f} nm and {100*C[('WFD','WDF','O')]['c_arom_only']:.1f} points, then {C[('WFD','WDF','d')]['c_both']:.3f} nm and {abs(100*C[('WFD','WDF','O')]['c_both']):.1f} points")]
    # connectivity
    def dl(p, a):
        return [x - y for x, y in zip(D[p][a]["LCC"], D[p]["A"]["LCC"])]
    kh, wh = dl("KWW", "H"), dl("WFD", "H")
    P += [(ms, f"fell by {min(abs(x) for x in kh):.2f}–{max(abs(x) for x in kh):.2f} and {min(abs(x) for x in wh):.2f}–{max(abs(x) for x in wh):.2f}")]
    khp, whp = dl("KWW", "HPRIME"), dl("WFD", "HPRIME")
    P += [(ms, "KWW " + ", ".join(sgn(x, 2) for x in khp[:2]) + " and " + sgn(khp[2], 2)),
          (ms, "WFD " + ", ".join(sgn(x, 2) for x in whp[:2]) + " and " + sgn(whp[2], 2))]
    rises = [x for p in ("WKW", "WDF", "FKF") for x in dl(p, "OFF")]
    falls = [x for p in ("KWW", "WFD", "KFF", "FFK") for x in dl(p, "OFF")]
    assert all(x > 0 for x in rises) and all(x < 0 for x in falls), (rises, falls)
    P += [(ms, f"smallest rise was {min(rises):.3f}"),
          (si, "KFF the corresponding changes were " + ", ".join(sgn(x) for x in dl("KFF", "OFF")[:2]) + " and " + sgn(dl("KFF", "OFF")[2]))]
    # 32-peptide sentence: Martini 2.1 against both-removed
    dd = max(abs(a - b) for pair in ("KWW/WKW", "WFD/WDF") for a, b in zip(N[(pair, "M2", "d")], N[(pair, "M3-OFF", "d")]))
    do = max(abs(a - b) for pair in ("KWW/WKW", "WFD/WDF") for a, b in zip(N[(pair, "M2", "O")], N[(pair, "M3-OFF", "O")]))
    assert dd < 0.03 and 100 * do < 1.0, (dd, do)
    for pair in ("KWW/WKW", "WFD/WDF"):
        for q in ("d", "O"):
            for a, b in zip(N[(pair, "M2", q)], N[(pair, "M3-OFF", q)]):
                assert a * b > 0, (pair, q, a, b)
    P += [(ms, f"by at most {dd:.3f} nm and {100 * do:.2f} points")]
    P += [(si, f"differ by at most {dd:.3f} nm and {100 * do:.2f} points in any batch")]
    ratio = min(abs(a / b) for pair in ("KWW/WKW", "WFD/WDF") for q in ("d", "O")
                for c in ("M2", "M3-OFF") for a, b in zip(N[(pair, "M3-A", q)], N[(pair, c, q)]))
    assert 6.0 <= ratio < 7.0, ratio
    P += [(si, "is at least six times larger in magnitude")]

    # ---- Supporting Information, Section S24 and Table S45
    def eff(p, a, q):
        return [x - y for x, y in zip(D[p][a][q], D[p]["A"][q])]

    def rng(v, f):
        lo, hi = (min(v), max(v))
        if lo * hi > 0:
            lo, hi = sorted(v, key=abs)[0], sorted(v, key=abs)[-1]
        return f"{f(lo)} to {f(hi)}"

    fd = lambda x: sgn(x, 3)
    fo = lambda x: sgn(100 * x, 1)
    for a in ("H", "HPRIME"):
        P += [(si, "changed *d* by {} nm (KWW) and {} nm (WFD) and the shared fraction by {} and {} points".format(
            rng(eff("KWW", a, "d"), fd), rng(eff("WFD", a, "d"), fd), rng(eff("KWW", a, "O"), fo), rng(eff("WFD", a, "O"), fo)))]
    inter = lambda p, q: (m(p, "OFF", q) - m(p, "A", q)) - (m(p, "H", q) - m(p, "A", q)) - (m(p, "HPRIME", q) - m(p, "A", q))
    P += [(si, f"was {fd(inter('KWW','d'))} nm and {fo(inter('KWW','O'))} points for KWW and {fd(inter('WFD','d'))} nm and {fo(inter('WFD','O'))} points for WFD")]
    t = load("wfd_four")["tables"]["primary"]
    isite = {a: t["I_site"]["WFD_members"][a]["mean"] for a in ARMS}
    nf = {a: m("WFD", a, "nF") for a in ARMS}
    P += [(si, f"by {sgn(nf['HPRIME']-nf['A'],2)} per peptide (from {nf['A']:.2f} to {nf['HPRIME']:.2f})"),
          (si, f"shared by both sites by {sgn(isite['HPRIME']-isite['A'],2)}"),
          (si, f"changed them by {sgn(nf['H']-nf['A'],2)} and {sgn(isite['H']-isite['A'],2)}")]
    for p_, a in (("KWW", "H"), ("WFD", "H"), ("KWW", "OFF"), ("WFD", "OFF")):
        assert all(x < 0 for x in dl(p_, a)), (p_, a)
    assert sum(x > 0 for x in khp) == 2 and sum(x > 0 for x in whp) == 1
    P += [(si, f"+{m('KWW','HPRIME','d')-m('KWW','A','d'):.3f} nm (KWW) and {fd(m('WFD','HPRIME','d')-m('WFD','A','d'))} nm (WFD) and the shared fraction by {fo(m('KWW','HPRIME','O')-m('KWW','A','O'))} and {fo(m('WFD','HPRIME','O')-m('WFD','A','O'))} points"),
          (si, f"supplies {min(100*r['share_adj'] for r in C.values()):.1f}–{max(100*r['share_adj'] for r in C.values()):.1f}% of the change")]
    # ---- phases of the designated dihedrals, read from the topologies used
    itp = {
        "KWW": DER / "G4LOW_AOFF_PREP_20261004/package/itp/KWW_A.itp",
        "WKW": DER / "G4LOW_AOFF_PREP_20261004/package/itp/WKW_A.itp",
        "WFD": DER / "G6_AOFF_PREPARATION_20261022/itp/WFD_A.itp",
        "WDF": DER / "G6_AOFF_PREPARATION_20261022/itp/WDF_A.itp",
    }
    ph = {}
    for k, f in itp.items():
        rows = [l.split() for l in f.read_text().splitlines() if l.rstrip().endswith("; SC-BB-BB-SC")]
        assert len(rows) == 2 and all(r[4] == "1" and r[6] == "75" and r[7] == "1" for r in rows), (k, rows)
        ph[k] = [float(r[5]) for r in rows]
    allph = [x for v in ph.values() for x in v]
    P += [(si, "the phases are {} (K1–W2) and {} (W2–W3) for KWW, {} (W1–K2) and {} (K2–W3) for WKW, {} (W1–F2) and {} (F2–D3) for WFD, and {} (W1–D2) and {} (D2–F3) for WDF".format(
              *[f"{x:.1f}°" for k in ("KWW", "WKW", "WFD", "WDF") for x in ph[k]])),
          (si, f"at {sgn(min(allph)-180,1)}° to {sgn(max(allph)-180,1)}°")]
    return P


def tsv(D, C, N):
    L = ["block\tpeptide_or_pair\tarm_or_config\tquantity\tstart_or_batch\tvalue"]
    for p in D:
        for a in D[p]:
            for q, v in D[p][a].items():
                for i, x in enumerate(v, 1):
                    L.append(f"levels\t{p}\t{a}\t{q}\t{i}\t{x!r}")
                L.append(f"levels\t{p}\t{a}\t{q}\tmean\t{mean(v)!r}")
    for (adj, iso, q), r in C.items():
        for k, x in r.items():
            L.append(f"contrast\t{iso}-{adj}\t{k}\t{q}\tmean\t{x!r}")
    for (pair, c, q), v in N.items():
        for b, x in zip("AB", v):
            L.append(f"n32\t{pair}\t{c}\t{q}\t{b}\t{x!r}")
    return "\n".join(L) + "\n"


def main():
    D = collect()
    N = n32()
    C = contrasts(D)
    blocks = {
        "TABLE5": table5(D),
        "TABLE_S46": table_starts(D, ("KWW", "WKW")),
        "TABLE_S47": table_starts(D, ("WFD", "WDF")),
        "TABLE_S48": table_contrast(C),
        "TABLE_S49": table_n32(N),
    }
    P = prose(D, C, N)
    if "--check" in sys.argv:
        ms = (PKG / "manuscript.md").read_text()
        si = (PKG / "supporting_information.md").read_text()
        bad = 0
        for name, txt in blocks.items():
            target = ms if name == "TABLE5" else si
            ok = txt in target
            bad += not ok
            print(("ok   " if ok else "FAIL ") + name)
        for f, s in P:
            target = ms if f == "manuscript.md" else si
            ok = s in target
            bad += not ok
            print(("ok   " if ok else "FAIL ") + f + " :: " + s)
        print(f"checked {len(blocks)} tables and {len(P)} prose strings; failures: {bad}")
        sys.exit(1 if bad else 0)
    (HERE / "v0225_term_operation_tables.md").write_text(
        "\n\n".join(f"<!-- {k} -->\n{v}" for k, v in blocks.items()) + "\n")
    (HERE / "v0225_term_operation_numbers.tsv").write_text(tsv(D, C, N))
    for k, v in blocks.items():
        print(f"== {k}\n{v}\n")
    print("== prose strings")
    for f, s in P:
        print(f"{f} :: {s}")


if __name__ == "__main__":
    main()
