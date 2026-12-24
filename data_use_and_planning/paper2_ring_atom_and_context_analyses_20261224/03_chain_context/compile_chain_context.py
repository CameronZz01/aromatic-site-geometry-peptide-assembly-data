#!/usr/bin/env python3
"""Stage 1.4a: Compile 28 longer-chain CG isomer contrasts (and full 34-contrast reference) across M3 and M2.

Reads verified source/fig48/isomers.tsv (already cross-verified against SI Tables S23 and S24)
and outputs full-precision tables and direction summaries across main (0.5-299.5 ns) and late (300.5-599.5 ns) windows.
"""
import csv
from pathlib import Path

ENG = Path(__file__).resolve().parents[1]
SRC = ENG.parent / "paper2_manuscript_v0.29.1/source/fig48/isomers.tsv"
OUT = Path(__file__).resolve().parent


def main():
    rows = list(csv.DictReader(SRC.open(), delimiter="\t"))
    assert len(rows) == 68
    long_rows = [r for r in rows if int(r["length"]) >= 4]
    assert len(long_rows) == 56  # 28 per model

    out_rows = []
    for r in long_rows:
        d_m, o_m, u_m = float(r["d_main"]), float(r["O_main"]) * 100.0, float(r["U_main"])
        d_l, o_l, u_l = float(r["d_late"]), float(r["O_late"]) * 100.0, float(r["U_late"])
        # Note: O_main, d_main, U_main are (1,3 isomer) minus (adjacent isomer).
        # "Higher-O isomer also has higher U" <=> O * U > 0
        higher_o_higher_u_main = (o_m * u_m) > 0
        higher_o_higher_u_late = (o_l * u_l) > 0
        # "Closer isomer also has higher U" <=> d * U < 0
        closer_higher_u_main = (d_m * u_m) < 0
        closer_higher_u_late = (d_l * u_l) < 0
        out_rows.append(dict(
            model=r["model"],
            length=int(r["length"]),
            context=r["context"],
            family=r["family"],
            one_three=r["one_three"],
            adjacent=r["adjacent"],
            peptides=int(r["peptides"]),
            d_main_nm=d_m,
            d_main_sep=r["d_main_sep"],
            O_main_pp=o_m,
            O_main_sep=r["O_main_sep"],
            U_main=u_m,
            U_main_sep=r["U_main_sep"],
            closer_main=r["closer_main"],
            shares_more_main=r["shares_more_main"],
            closer_shares_more_main=(r["closer_shares_more_main"] == "True"),
            closer_minus_farther_O_main_pp=float(r["closer_minus_farther_main_pp"]),
            higher_O_higher_U_main=higher_o_higher_u_main,
            closer_higher_U_main=closer_higher_u_main,
            d_late_nm=d_l,
            d_late_sep=r["d_late_sep"],
            O_late_pp=o_l,
            O_late_sep=r["O_late_sep"],
            U_late=u_l,
            U_late_sep=r["U_late_sep"],
            closer_late=r["closer_late"],
            shares_more_late=r["shares_more_late"],
            closer_shares_more_late=(r["closer_shares_more_late"] == "True"),
            closer_minus_farther_O_late_pp=float(r["closer_minus_farther_late_pp"]),
            higher_O_higher_U_late=higher_o_higher_u_late,
            closer_higher_U_late=closer_higher_u_late,
        ))

    with (OUT / "long_peptides_28.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    # Compute direction summaries by model, window, family, and length
    summary_lines = [
        "# Stage 1.4a: 28 Longer-Chain Isomer Contrasts (Length 4, 5, 7) Across Adapted Martini 3 and Martini 2.1",
        "",
        "Source: `source/fig48/isomers.tsv` (cross-verified against SI Tables S23 and S24; 6-run means per sequence, `1,3` minus `adjacent`).",
        "Windows: `main` = 0.5–299.5 ns; `late` = 300.5–599.5 ns (1-ns grid, 300 frames each).",
        "",
        "## 1. Overall Direction Table (28 Longer-Chain Contrasts per Model)",
        "",
        "| Model | Window | Closer = 1,3 | Closer shares more (`Δd·ΔO < 0`) | Higher-O also higher-U (`ΔO·ΔU > 0`) | Closer also higher-U (`Δd·ΔU < 0`) | Exceptions to closer-shares-more |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    dir_rows = []
    for model in ("M3", "M2"):
        sub = [r for r in out_rows if r["model"] == model]
        assert len(sub) == 28
        for w in ("main", "late"):
            n_13 = sum(r[f"closer_{w}"] == "1,3" for r in sub)
            n_csm = sum(r[f"closer_shares_more_{w}"] for r in sub)
            n_hohu = sum(r[f"higher_O_higher_U_{w}"] for r in sub)
            n_chu = sum(r[f"closer_higher_U_{w}"] for r in sub)
            exc = [f"{r['one_three']}−{r['adjacent']}({r['peptides']})" for r in sub if not r[f"closer_shares_more_{w}"]]
            exc_str = "None" if not exc else f"{len(exc)}: " + ", ".join(exc)
            summary_lines.append(
                f"| {model} | {w} | {n_13}/28 | {n_csm}/28 | {n_hohu}/28 | {n_chu}/28 | {exc_str} |"
            )
            dir_rows.append(dict(
                model=model, window=w, scope="long_28", n_total=28,
                closer_is_13=n_13, closer_shares_more=n_csm,
                higher_O_higher_U=n_hohu, closer_higher_U=n_chu,
            ))

    # Breakdown by (model, family, length)
    summary_lines += [
        "",
        "## 2. Breakdown by Model, Family, and Chain Length (Main / Late)",
        "",
        "| Model | Family | Length | N | Closer=1,3 (main/late) | Closer shares more (main/late) | Higher-O higher-U (main/late) | Δd range main (nm) | ΔO range main (pp) | ΔU range main |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for model in ("M3", "M2"):
        for fam in ("KFF", "KWW", "WFD"):
            for length in (4, 5, 7):
                sub = [r for r in out_rows if r["model"] == model and r["family"] == fam and r["length"] == length]
                if not sub:
                    continue
                n = len(sub)
                c13_m = sum(r["closer_main"] == "1,3" for r in sub)
                c13_l = sum(r["closer_late"] == "1,3" for r in sub)
                csm_m = sum(r["closer_shares_more_main"] for r in sub)
                csm_l = sum(r["closer_shares_more_late"] for r in sub)
                hu_m = sum(r["higher_O_higher_U_main"] for r in sub)
                hu_l = sum(r["higher_O_higher_U_late"] for r in sub)
                ds = [r["d_main_nm"] for r in sub]
                os_ = [r["O_main_pp"] for r in sub]
                us = [r["U_main"] for r in sub]
                summary_lines.append(
                    f"| {model} | {fam} | {length} | {n} | {c13_m}/{n} / {c13_l}/{n} | "
                    f"{csm_m}/{n} / {csm_l}/{n} | {hu_m}/{n} / {hu_l}/{n} | "
                    f"{min(ds):+.3f}..{max(ds):+.3f} | {min(os_):+.2f}..{max(os_):+.2f} | {min(us):+.3f}..{max(us):+.3f} |"
                )

    # Model-flip summary between M3 and M2 on the 28 longer-chain contrasts
    by_pair_m3 = {(r["one_three"], r["adjacent"], r["peptides"]): r for r in out_rows if r["model"] == "M3"}
    by_pair_m2 = {(r["one_three"], r["adjacent"], r["peptides"]): r for r in out_rows if r["model"] == "M2"}
    assert set(by_pair_m3) == set(by_pair_m2)
    flip_d_m = sum(by_pair_m3[k]["closer_main"] != by_pair_m2[k]["closer_main"] for k in by_pair_m3)
    flip_o_m = sum(by_pair_m3[k]["shares_more_main"] != by_pair_m2[k]["shares_more_main"] for k in by_pair_m3)
    flip_u_m = sum((by_pair_m3[k]["U_main"] * by_pair_m2[k]["U_main"]) < 0 for k in by_pair_m3)
    flip_d_l = sum(by_pair_m3[k]["closer_late"] != by_pair_m2[k]["closer_late"] for k in by_pair_m3)
    flip_o_l = sum(by_pair_m3[k]["shares_more_late"] != by_pair_m2[k]["shares_more_late"] for k in by_pair_m3)
    flip_u_l = sum((by_pair_m3[k]["U_late"] * by_pair_m2[k]["U_late"]) < 0 for k in by_pair_m3)

    summary_lines += [
        "",
        "## 3. Cross-Model Sign Reversals (M3 vs M2 Across the 28 Longer-Chain Contrasts)",
        "",
        f"- **Main window (0.5–299.5 ns)**: spacing order flips in **{flip_d_m}/28**, sharing order flips in **{flip_o_m}/28**, distinct-partner order `ΔU` flips in **{flip_u_m}/28**.",
        f"- **Late window (300.5–599.5 ns)**: spacing order flips in **{flip_d_l}/28**, sharing order flips in **{flip_o_l}/28**, distinct-partner order `ΔU` flips in **{flip_u_l}/28**.",
        "- Note on the two late-window M2 KWW heptapeptide flips: `SSWKWSS − SSKWWSS` (600) and `SSWKWSS − SSWWKSS` (600) shift from tiny negative `Δd` in main (`−0.006`, `−0.007` nm, overlapping batches `oo`/`−o`) to tiny positive `Δd` in late (`+0.011`, `+0.007` nm, overlapping `o+`/`oo`), while `ΔO` remains positive (`+2.48`, `+4.13` pp). Thus M2 closer-shares-more moves from `20/28` (main) to `18/28` (late).",
        "- Across all 28 longer-chain contrasts in adapted M3, the 1,3 isomer is closer and shares more in **28/28** (both windows), yet **distinct partners `U` decouples by sequence family**: higher-O isomer has *more* distinct partners in all 16 KFF-family contrasts (main: 16/16; late: 15/16) and *fewer* distinct partners in all 8 KWW-family contrasts (0/8 both windows) and 3/4 (main) or 4/4 (late) WFD-family contrasts!",
    ]

    with (OUT / "direction_summary.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dir_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(dir_rows)

    (OUT / "SUMMARY.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    print("Stage 1.4a DONE:")
    print("\n".join(summary_lines[:20]))


if __name__ == "__main__":
    main()
