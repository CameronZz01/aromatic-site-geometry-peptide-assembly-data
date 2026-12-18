#!/usr/bin/env python3
"""Table S4a of v0.22.9: layout classes and two-site totals in the 200-peptide target experiments.

No trajectory is read. Input: the signed integer layout counts of the role-normalized
diagnosis (ROLE_NORMALIZED_PAIR_20261110/RESULTS.json, pinned) and its accepted post hoc
table DERIVED_SUMS.tsv, against which X2 is compared value by value.

A record is one designated target and one of its 199 neighbours (the partner) at one of the
299 earlier endpoints of the primary 1-ns analysis (0.5-298.5 ns) with at least one edge.
Run-level fractions use the records of that run as denominator; a batch value is the equal
mean of its three runs. "Per sampled time" divides a count by 299 instead. The late window
of the same runs (also 299 endpoints) is read only for one sentence of the held-back text.

    python3 -I -B tables/v0229_n200_site_use.py            write the tables and the long TSV
    python3 -I -B tables/v0229_n200_site_use.py --check    compare every printed number in the
                                                           manuscript and SI with the counts
    python3 -I -B tables/v0229_n200_site_use.py --check-pending FILE [FILE ...]
                                                           the same for the text held back until
                                                           the expert line has ruled on it
"""
import csv
import hashlib
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE.parent
REL = "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ROLE_NORMALIZED_PAIR_20261110"
SRC = next(p / REL for p in PAPER.parents if (p / REL).is_dir())
PINS = {"RESULTS.json": "3cd1608ba7742efb9404888987850c9f7c1981246b5b0adf3f31f8116316f87a",
        "DERIVED_SUMS.tsv": "aa9ecfea544685f6d85f394b8564d4d2449145c0e49b956905adea19ad512453"}
N_TIMES = 299
ARMS = {"X|X": "Neither", "Y|X": "Target only", "X|Y": "Neighbours only", "Y|Y": "Both"}
SIGNED_COLUMN = {"X|X": "XX", "Y|X": "XY_in_X_medium", "X|Y": "XY_in_Y_medium", "Y|Y": "YY"}
BOXES = {"A": ("A1", "A2", "A3"), "B": ("B1", "B2", "B3")}
SHARES = ("T21", "P12", "DIS", "E34", "M", "X2", "Y2")
# the v0.22.8 table (four of the columns printed again here): a regression against the text it replaces
OLD_S4A = {
    ("WFD", "Neither"): "2.2 / 4.5 | 2.4 / 3.1 | 2.2 / 1.6 | 16.0 / 6.9",
    ("WFD", "Target only"): "28.2 / 28.7 | 1.8 / 1.2 | 4.0 / 2.7 | 5.3 / 3.5",
    ("WFD", "Neighbours only"): "4.3 / 3.7 | 23.6 / 24.6 | 7.9 / 7.6 | 10.6 / 10.1",
    ("WFD", "Both"): "14.7 / 15.1 | 15.2 / 15.2 | 18.4 / 18.9 | 19.2 / 19.6",
    ("KWW", "Neither"): "5.1 / 4.7 | 4.0 / 4.8 | 2.3 / 2.1 | 8.4 / 8.4",
    ("KWW", "Target only"): "25.8 / 28.6 | 3.2 / 1.8 | 4.0 / 4.2 | 5.8 / 5.6",
    ("KWW", "Neighbours only"): "3.9 / 4.6 | 24.5 / 24.5 | 8.1 / 9.6 | 10.5 / 12.3",
    ("KWW", "Both"): "15.8 / 15.6 | 16.1 / 14.9 | 21.3 / 20.6 | 22.1 / 21.4",
}


def pinned(name):
    raw = (SRC / name).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PINS[name], name
    return raw


def load(window="primary"):
    res = json.loads(pinned("RESULTS.json"))
    signed = {(r["part"], r["batch"]): r for r in
              csv.DictReader(pinned("DERIVED_SUMS.tsv").decode().splitlines(), delimiter="\t")
              if r["quantity"] == "target_view_shared_share" and r["window"] == window}
    run = {}
    for seq, key in (("WFD", "earlier WFD term-operation four-cell design"), ("KWW", "earlier KWW term-operation four-cell design")):
        part, = [p for p in res["parts"] if key in p["label"]]
        rows = {(r["cell"], r["block"]): r for r in part["runs"] if r["window"] == window and r["lag_ns"] == 1}
        assert len(rows) == 24
        for cell, arm in ARMS.items():
            for batch, boxes in BOXES.items():
                for box in boxes:
                    r = rows[cell, box]
                    n = {k: r["n." + k] for k in ("E1", "COL2", "ROW2", "SAME", "CROSS", "E3", "E4")}
                    rec = sum(n.values())
                    assert rec == r["M"] and abs(rec / N_TIMES - r["pairs_per_time"]) < 1e-12
                    own, other = ("COL2", "ROW2") if cell == "Y|X" else ("ROW2", "COL2")   # in Y|X the target is the column
                    dis, e34 = n["SAME"] + n["CROSS"], n["E3"] + n["E4"]
                    count = dict(T21=n[own], P12=n[other], DIS=dis, E34=e34, M=dis + e34,
                                 X2=n[own] + dis + e34, Y2=n[other] + dis + e34)
                    run[seq, arm, box] = dict(records=rec, REC=rec / N_TIMES,
                                              **{k: v / rec for k, v in count.items()},
                                              **{k + "_t": v / N_TIMES for k, v in count.items()})
                got = sum(run[seq, arm, box]["X2"] for box in boxes) / 3
                assert abs(got - float(signed[part["label"], batch][SIGNED_COLUMN[cell]])) < 1e-12
    return run


RUN = load()
LATE = load("late")


def mean(seq, arm, batch, key, run=RUN):
    return sum(run[seq, arm, box][key] for box in BOXES[batch]) / 3


def pct(seq, arm, key, digits=1):
    return " / ".join(f"{100 * mean(seq, arm, b, key):.{digits}f}" for b in "AB")


def per_time(seq, arm, key, digits=2):
    return " / ".join(f"{mean(seq, arm, b, key):.{digits}f}" for b in "AB")


def tables():
    one = ["| Peptide | Terms switched off on | Target: 2 sites; partner: 1 (%) | Target: 1 site; partner: 2 (%) | "
           "Both: 2 sites each, two disjoint edges (%) | Both: 2 sites each, 3 or 4 edges (%) |", "|---|---|---:|---:|---:|---:|"]
    two = ["| Peptide | Terms switched off on | Both: 2 sites each, all joint layouts, M (%) | Target uses 2 sites, X₂ (%) | "
           "Partner uses 2 sites, Y₂ (%) | Contact records per sampled time |", "|---|---|---:|---:|---:|---:|"]
    for seq in ("WFD", "KWW"):
        for arm in ARMS.values():
            old = " | ".join(pct(seq, arm, k) for k in ("T21", "P12", "E34", "M"))
            assert old == OLD_S4A[seq, arm], (seq, arm, old)
            one.append(f"| {seq} | {arm} | " + " | ".join(pct(seq, arm, k) for k in ("T21", "P12", "DIS", "E34")) + " |")
            two.append(f"| {seq} | {arm} | " + " | ".join(pct(seq, arm, k) for k in ("M", "X2", "Y2")) + f" | {per_time(seq, arm, 'REC')} |")
    return "\n".join(one), "\n".join(two)


def delta(seq, hi, lo, key, scale=100.0, run=RUN):
    """Batch-mean difference hi - lo for batches A and B."""
    return [scale * (mean(seq, hi, b, key, run) - mean(seq, lo, b, key, run)) for b in "AB"]


def by_box(seq, hi, lo, key, scale=100.0, run=RUN):
    return {box: scale * (run[seq, hi, box][key] - run[seq, lo, box][key]) for b in "AB" for box in BOXES[b]}


TARGET_EFFECT = {"unmodified": ("Target only", "Neither"), "modified": ("Both", "Neighbours only")}
HELD_BACK_MARKER = "We fixed the setting of the neighbours"
PENDING_MAIN = 8      # the first eight strings of pending_facts() belong to the article, the rest to the SI
REPLACED_BY_HELD_BACK = ("from 2.2% to 4.0%", "from 1.6% to 2.7%", "from 16.0% to 5.3% and from 6.9% to 3.5%")


def signed(values, digits):
    return " / ".join(f"{v:+.{digits}f}".replace("-", "−") for v in values)


def pending_table():
    rows = ["| Peptide | Neighbours | Δ two disjoint edges | Δ 3 or 4 edges | ΔM | ΔX₂ | ΔY₂ | ΔM per sampled time | M rose in |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for seq in ("WFD", "KWW"):
        for state, (hi, lo) in TARGET_EFFECT.items():
            box = by_box(seq, hi, lo, "M")
            rows.append(f"| {seq} | {state} | " + " | ".join(signed(delta(seq, hi, lo, k), 1) for k in ("DIS", "E34", "M", "X2", "Y2"))
                        + f" | {signed(delta(seq, hi, lo, 'M_t', 1.0), 2)} | {sum(v > 0 for v in box.values())} of 6 starts |")
    return "\n".join(rows)


def facts():
    """Every number printed in running text, as the exact string that must occur in the named file."""
    m, si = [], []
    w = lambda arm, key: pct("WFD", arm, key)
    k = lambda arm, key: pct("KWW", arm, key)
    # main text (Layer 1): unchanged numbers of the two paragraphs, kept under check
    for arm, key in (("Target only", "T21"), ("Neighbours only", "P12")):
        a, b = (100 * mean("WFD", arm, x, key) for x in "AB")
        assert round(min(a, b)) != round(max(a, b))
    m += ["28–29%", "24–25%", "18.4% and 18.9%", "2.2% and 1.6%", "from 2.2% to 4.0%", "from 1.6% to 2.7%",
          "from 16.0% to 5.3% and from 6.9% to 3.5%"]
    assert [f"{100 * mean('WFD', 'Target only', b, 'T21'):.0f}" for b in "AB"] == ["28", "29"]
    assert [f"{100 * mean('WFD', 'Neighbours only', b, 'P12'):.0f}" for b in "AB"] == ["24", "25"]
    assert w("Both", "E34") == "18.4 / 18.9" and w("Neither", "E34") == "2.2 / 1.6" and w("Target only", "E34") == "4.0 / 2.7"
    assert w("Neither", "M") == "16.0 / 6.9" and w("Target only", "M") == "5.3 / 3.5"
    # SI, paragraph on totals
    x_t = [100 * mean(s, "Target only", b, "X2") for s in ("WFD", "KWW") for b in "AB"]
    x_b = [100 * mean(s, "Both", b, "X2") for s in ("WFD", "KWW") for b in "AB"]
    gap = [b - t for t, b in zip(x_t, x_b)]
    assert all(g > 0 for g in gap)
    si.append(f"{min(x_t):.1f}–{max(x_t):.1f}% of its contact records")
    si.append(f"{min(x_b):.1f}–{max(x_b):.1f}% when they were also modified")
    si.append(f"by {min(gap):.1f}–{max(gap):.1f} points")
    d_t = [100 * mean(s, "Target only", b, "T21") for s in ("WFD", "KWW") for b in "AB"]
    d_b = [100 * mean(s, "Both", b, "T21") for s in ("WFD", "KWW") for b in "AB"]
    si.append(f"fell from {min(d_t):.1f}–{max(d_t):.1f}% to {min(d_b):.1f}–{max(d_b):.1f}%")
    kww_a = sorted(100 * RUN["KWW", "Target only", box]["X2"] for box in BOXES["A"]), sorted(100 * RUN["KWW", "Both", box]["X2"] for box in BOXES["A"])
    assert kww_a[0][-1] < kww_a[1][0]
    separated = [(s, b) for s in ("WFD", "KWW") for b in "AB"
                 if max(RUN[s, "Target only", box]["X2"] for box in BOXES[b]) < min(RUN[s, "Both", box]["X2"] for box in BOXES[b])]
    assert separated == [("KWW", "A")]
    si.append(f"{kww_a[0][0]:.1f}–{kww_a[0][-1]:.1f}% against {kww_a[1][0]:.1f}–{kww_a[1][-1]:.1f}%")
    si.append(f"from {k('Target only', 'X2')}% to {k('Both', 'X2')}%")
    si.append(f"from {per_time('KWW', 'Target only', 'X2_t')} to {per_time('KWW', 'Both', 'X2_t')} per sampled time")
    si.append(f"{per_time('KWW', 'Target only', 'REC')} against {per_time('KWW', 'Both', 'REC')}")
    for seq in ("WFD", "KWW"):
        si.append(f"{seq} {pct(seq, 'Neither', 'Y2')}% to {pct(seq, 'Target only', 'Y2')}%")
        assert all(d < 0 for d in delta(seq, "Target only", "Neither", "Y2"))
    # SI, sentences kept from v0.22.8
    si += [f"WFD {w('Neither', 'E34')}% to {w('Target only', 'E34')}%", f"KWW {k('Neither', 'E34')}% to {k('Target only', 'E34')}%",
           f"WFD {w('Neither', 'M')}% to {w('Target only', 'M')}%", f"KWW {k('Neither', 'M')}% to {k('Target only', 'M')}%",
           f"WFD {w('Neither', 'DIS')}% to {w('Target only', 'DIS')}%", f"KWW {k('Neither', 'DIS')}% to {k('Target only', 'DIS')}%"]
    for seq in ("WFD", "KWW"):
        for b in "AB":
            assert mean(seq, "Target only", b, "E34") > mean(seq, "Neither", b, "E34")
            assert mean(seq, "Target only", b, "M") < mean(seq, "Neither", b, "M")
            assert max(mean(seq, a, b, "E34") for a in ARMS.values()) == mean(seq, "Both", b, "E34")
    # Table S45
    order = ("Neither", "Target only", "Neighbours only", "Both")
    for key in ("T21", "P12", "E34"):
        si.append(", ".join(pct("WFD", arm, key).replace(" / ", "/") for arm in order) + "%")
    return m, si


def span(values, digits=1):
    size = [abs(v) for v in values]
    return f"{min(size):.{digits}f}–{max(size):.{digits}f}"


def pending_facts():
    """Strings of the held-back text: PENDING_MAIN for the article, then those of the SI block.

    Ranges span the four batch means (WFD and KWW, batches A and B) of the target response
    at one setting of the neighbours; "per start" ranges span the twelve matched starts."""
    u, m = "unmodified", "modified"
    seqs = ("WFD", "KWW")
    scales = {"DIS": 100.0, "E34": 100.0, "M": 100.0, "X2": 100.0, "DIS_t": 1.0, "E34_t": 1.0, "M_t": 1.0}
    bm = {k: {s: [v for q in seqs for v in delta(q, *TARGET_EFFECT[s], k, sc)] for s in (u, m)} for k, sc in scales.items()}
    st = {k: {s: {(q, box): v for q in seqs for box, v in by_box(q, *TARGET_EFFECT[s], k).items()} for s in (u, m)}
          for k in ("DIS", "E34", "M")}
    # signs of the eight batch means, as a share of contact records and per sampled time
    assert all(v < 0 for k in ("DIS", "DIS_t") for s in (u, m) for v in bm[k][s])
    assert all(v > 0 for k in ("E34", "E34_t", "X2") for s in (u, m) for v in bm[k][s])
    assert all(v < 0 for k in ("M", "M_t") for v in bm[k][u]) and all(v > 0 for k in ("M", "M_t") for v in bm[k][m])
    out = [f"by {span(bm['X2'][u] + bm['X2'][m])} points",
           f"fell by {span(bm['M'][u])} points",
           f"rose by {span(bm['M'][m])} points",
           f"by {span(bm['DIS'][u])} points against {span(bm['DIS'][m])}",
           f"by {span(bm['E34'][u])} points against {span(bm['E34'][m])}",
           f"−{min(-v for v in bm['M_t'][u]):.2f} to −{max(-v for v in bm['M_t'][u]):.2f} against "
           f"+{min(bm['M_t'][m]):.2f} to +{max(bm['M_t'][m]):.2f}"]
    rose = {(q, s): sum(v > 0 for (qq, _), v in st["M"][s].items() if qq == q) for q in seqs for s in (u, m)}
    assert rose == {("WFD", u): 0, ("WFD", m): 6, ("KWW", u): 1, ("KWW", m): 6}
    assert all(v != 0 for s in (u, m) for v in st["M"][s].values())
    out += ["fell in all six WFD starts and in five of six KWW starts", "rose in all twelve"]
    assert len(out) == PENDING_MAIN
    # SI block
    odd = {k: v for k, v in st["M"][u].items() if v > 0}
    assert list(odd) == [("KWW", "A3")]
    out.append(f"+{odd['KWW', 'A3']:.2f} points")
    assert all(v < 0 for s in (u, m) for v in st["DIS"][s].values())                      # 24 of 24
    down = {(s, *k): v for s in (u, m) for k, v in st["E34"][s].items() if v <= 0}        # 2 of 24
    assert list(down) == [(u, "KWW", "A1"), (u, "KWW", "B1")]
    out.append(f"−{-down[u, 'KWW', 'A1']:.2f} and −{-down[u, 'KWW', 'B1']:.2f} points")
    e_u, e_m = list(st["E34"][u].values()), list(st["E34"][m].values())
    assert max(e_u) < min(e_m) and min(e_u) < 0
    out.append(f"+{min(e_m):.1f} to +{max(e_m):.1f} points per start with modified neighbours against "
               f"−{-min(e_u):.1f} to +{max(e_u):.1f}")
    for q in seqs:                                    # the fall of the two-disjoint class, batch mean by batch mean
        assert all(a < b < 0 for a, b in zip(delta(q, *TARGET_EFFECT[u], "DIS"), delta(q, *TARGET_EFFECT[m], "DIS")))
    assert max(st["DIS"][u].values()) > min(st["DIS"][m].values())                       # start-level ranges overlap
    base_m = [100 * mean(q, "Neighbours only", b, "DIS") for q in seqs for b in "AB"]
    base_u = [100 * mean(q, "Neither", b, "DIS") for q in seqs for b in "AB"]
    assert max(base_m) < min(base_u) and max(base_u) == base_u[0] and min(bm["DIS"][u]) == bm["DIS"][u][0]
    out.append(f"{span(base_m)}% of contact records against {span(base_u)}%")
    out.append(f"largest starting share ({base_u[0]:.1f}%)")
    second = [st["M"][m][k] - st["M"][u][k] for k in st["M"][u]]
    assert len(second) == 12 and all(v > 0 for v in second)
    # late window of the same trajectories: signs only
    late = {k: {s: [v for q in seqs for v in delta(q, *TARGET_EFFECT[s], k, 100.0, LATE)] for s in (u, m)} for k in ("DIS", "E34", "M")}
    assert all(v < 0 for s in (u, m) for v in late["DIS"][s])
    assert all(v < 0 for v in late["M"][u]) and all(v > 0 for v in late["M"][m])
    fell = [(s, i, v) for s in (u, m) for i, v in enumerate(late["E34"][s]) if v <= 0]
    assert len(fell) == 1 and fell[0][:2] == (u, 1)                                       # WFD, batch B, neighbours unmodified
    out.append(f"WFD batch B with unmodified neighbours, −{-fell[0][2]:.2f} points")
    return out


def write():
    one, two = tables()
    (HERE / "v0229_n200_site_use_tables.md").write_text(
        "Table S4a, layout classes\n\n" + one + "\n\nTable S4a, totals\n\n" + two
        + "\n\nHeld back (target response at each neighbour setting; primary window, batches A / B, percentage points)\n\n"
        + pending_table() + "\n")
    keys = ["records", "REC", *SHARES, *(s + "_t" for s in SHARES)]
    with (HERE / "v0229_n200_site_use.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sequence", "terms_off_on", "box", *keys])
        for (seq, arm, box), v in RUN.items():
            w.writerow([seq, arm, box, v["records"], *(f"{v[k]:.9f}" for k in keys[1:])])
    print(one, two, pending_table(), sep="\n\n")


def check(paths=None):
    one, two = tables()
    if paths is None:
        m_text, si_text = (PAPER / "manuscript.md").read_text(), (PAPER / "supporting_information.md").read_text()
        assert si_text.count(one) == 1 and si_text.count(two) == 1, "Table S4a differs from the counts"
        m, si = facts()
        held_back = HELD_BACK_MARKER in m_text
        if held_back:        # a later version in which the held-back paragraph has replaced the one it supersedes
            m = [item for item in m if item not in REPLACED_BY_HELD_BACK] + pending_facts()[:PENDING_MAIN]
            si = si + pending_facts()[PENDING_MAIN:]
            assert si_text.count(pending_table()) == 1, "the target-response table differs from the counts"
        for text, wanted, name in ((m_text, m, "manuscript.md"), (si_text, si, "supporting_information.md")):
            for item in wanted:
                assert item in text, f"{name}: {item!r} not found"
        print(f"Table S4a: 16 rows in two blocks match; {len(m)} main-text and {len(si)} SI statements match"
              + ("; target-response table of 4 rows matches" if held_back else ""))
    else:
        text = "\n".join(pathlib.Path(p).read_text() for p in paths)
        wanted = pending_facts()
        for item in wanted:
            assert item in text, f"{item!r} not found"
        assert pending_table() in text, "the held-back table differs from the counts"
        print(f"held-back text: table of 4 rows and {len(wanted)} statements match")


if __name__ == "__main__":
    if "--check" in sys.argv:
        # v0.22.10 replaced the article paragraph whose numbers check() expects; the check of this version, which
        # still covers Table S4a and every statement kept from v0.22.9, is in v02210_target_response.py
        sys.path.insert(0, str(HERE))
        import v02210_target_response
        v02210_target_response.check()
    elif "--check-pending" in sys.argv:
        check(sys.argv[sys.argv.index("--check-pending") + 1:])
    else:
        write()
