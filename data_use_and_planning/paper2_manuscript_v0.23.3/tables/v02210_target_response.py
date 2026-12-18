#!/usr/bin/env python3
"""v0.22.10: how the layout classes of the 200-peptide experiments respond to modifying the target at
each setting of its 199 neighbours, and how the two responses differ at matched starts (post hoc).

No trajectory is read. Inputs: the signed integer layout counts behind Table S4a (loaded and pinned by
v0229_n200_site_use.py) and, for Table S53 only, three accepted tables of the earlier four-cell reads
(pinned below).

What is counted. A record is the designated target and one of its 199 neighbours (the partner) with at
least one edge at one of 299 sampled times of a window. A share is a class count divided by the records
of that run, in percent; "per sampled time" divides the count by 299 instead. A batch value is the equal
mean of its three runs. The four arms of a start share its initial coordinates.

    response      = arm with the target modified - arm with the target unmodified, at one setting of the
                    neighbours (unmodified: Target only - Neither; modified: Both - Neighbours only)
    separated     = the three run values of one arm all lie above, or all below, those of the other
                    (the three matched-start differences then share one sign); a description of three
                    runs per arm, not an interval estimate. The article reserves "resolved" for a paired
                    95% interval that excludes zero; where both are quoted they are named separately.
    difference of responses = response with modified neighbours - response with unmodified neighbours,
                    start by start; separated when the three responses at one setting all lie above, or
                    all below, those at the other

    python3 -I -B tables/v02210_target_response.py                 write the tables and the long TSV
    python3 -I -B tables/v02210_target_response.py --check         compare the article and the SI with the counts
    python3 -I -B tables/v02210_target_response.py --cross-check   compare with the separately written audit tables
"""
import csv
import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v0229_n200_site_use as base          # noqa: E402  (pins and loads the signed counts; Table S4a)

PAPER = HERE.parent
SEQS = ("WFD", "KWW")
BATCHES = ("A", "B")
STARTS = [box for b in BATCHES for box in base.BOXES[b]]
SETTINGS = {"unmodified": ("Target only", "Neither"), "modified": ("Both", "Neighbours only")}
RUNS = {"primary": base.RUN, "late": base.LATE}
EXCLUSIVE = ("T21", "P12", "DIS", "E34")
NAMES = {"T21": "Target: 2 sites; partner: 1", "DIS": "Both: two disjoint edges", "E34": "Both: 3 or 4 edges",
         "M": "All joint layouts, M", "X2": "Target uses 2 sites, X₂"}
T975_DF5 = 2.5705818366147395
DERIVED = next(p / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived" for p in PAPER.parents
               if (p / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived").is_dir())
KWW_READ = "THREE_NODE_NEXT_STAGE_20261025/G4_N200_FOURCELL/BJ4_EXECUTION_20261028/UNIFORM_RESET25_20261103"
EARLIER = {   # accepted tables of the earlier reads, pinned
    KWW_READ + "/READ_20261104/INTEGRATION/PAIRED_RESPONSE_SUMMARY.tsv":
        "03eecb79dbf1db34cf5a2f17895a2701718f41db8eabece7bed93218b85b8f83",
    "BJ5_ORIGINAL_AAF4_20261029/WFD_EXECUTION_20261101/NUMERICAL_RECHECK_20261101/ATOMCOUNT_RECOVERY_20261101/"
    "SCIENCE_B12_20261103/TARGET_MEMBER_RUNS.tsv":
        "32d8695247579e5a1606d9e39b61dee0c304636de5506ba4e6f2cabed0289e0e",
    KWW_READ + "/IDENTITY_OPPORTUNITY_20261105/SUMMARY.tsv":
        "40abd3c752aac290fb67d8356d1138bf362405282ade5bb430731c960722db83",
}


# ---------------------------------------------------------------------------------------------- numbers
def value(seq, arm, box, key, basis="share", window="primary"):
    r = RUNS[window][seq, arm, box]
    if key == "E1":      # one-edge contacts: the remainder of the four exclusive multi-edge classes
        return 100 * (1 - sum(r[k] for k in EXCLUSIVE)) if basis == "share" else r["REC"] - sum(r[k + "_t"] for k in EXCLUSIVE)
    return 100 * r[key] if basis == "share" else r[key + "_t"]


def level(seq, arm, batch, key, basis="share", window="primary"):
    return sum(value(seq, arm, box, key, basis, window) for box in base.BOXES[batch]) / 3


def response(seq, setting, key, basis="share", window="primary"):
    hi, lo = SETTINGS[setting]
    return {box: value(seq, hi, box, key, basis, window) - value(seq, lo, box, key, basis, window) for box in STARTS}


def separated(first, second):
    return min(first) > max(second) or max(first) < min(second)


def describe(seq, hi, lo, key, basis="share", window="primary"):
    """Arm hi minus arm lo, per batch: mean of the three matched-start differences, how many share its sign, separated."""
    out = {}
    for batch in BATCHES:
        h = [value(seq, hi, box, key, basis, window) for box in base.BOXES[batch]]
        low = [value(seq, lo, box, key, basis, window) for box in base.BOXES[batch]]
        d = [x - y for x, y in zip(h, low)]
        mean = sum(d) / 3
        out[batch] = dict(mean=mean, same=sum(v != 0 and (v > 0) == (mean > 0) for v in d), separated=separated(h, low), starts=d)
        assert not out[batch]["separated"] or out[batch]["same"] == 3
    return out


def target_response(seq, setting, key, basis="share", window="primary"):
    return describe(seq, *SETTINGS[setting], key, basis, window)


def difference(seq, key, basis="share", window="primary"):
    """Response with modified neighbours minus response with unmodified neighbours, per batch."""
    u, m = response(seq, "unmodified", key, basis, window), response(seq, "modified", key, basis, window)
    out = {}
    for batch in BATCHES:
        boxes = base.BOXES[batch]
        d = [m[box] - u[box] for box in boxes]
        mean = sum(d) / 3
        out[batch] = dict(mean=mean, same=sum(v != 0 and (v > 0) == (mean > 0) for v in d),
                          separated=separated([m[box] for box in boxes], [u[box] for box in boxes]), starts=d)
    return out


def four(fn, *args, **kw):
    """The four sequence-batch cells of a description, in the order WFD A, WFD B, KWW A, KWW B."""
    return [fn(seq, *args, **kw)[batch] for seq in SEQS for batch in BATCHES]


def t_interval(values):
    assert len(values) == 6
    mean = sum(values) / 6
    half = T975_DF5 * (sum((v - mean) ** 2 for v in values) / 5 / 6) ** 0.5
    return mean, mean - half, mean + half


# ------------------------------------------------------------------------------------------- formatting
def sg(v, digits=1):
    return f"{v:+.{digits}f}".replace("-", "−")


def size(values, digits=1):
    """Range of magnitudes, e.g. 8.5–11.6."""
    mags = [abs(v) for v in values]
    return f"{min(mags):.{digits}f}–{max(mags):.{digits}f}"


def marked(cell, digits):
    return sg(cell["mean"], digits) if cell["separated"] else f"({sg(cell['mean'], digits)})"


def pair(cells, digits):
    return " / ".join(marked(c, digits) for c in cells)


# ----------------------------------------------------------------------------------------------- tables
S50_KEYS = ("T21", "DIS", "E34", "M", "X2")


def table_s50(basis):
    digits = 1 if basis == "share" else 2
    rows = ["| Peptide | Neighbours | " + " | ".join(NAMES[k] for k in S50_KEYS) + " |", "|---|---|" + "---:|" * len(S50_KEYS)]
    for seq in SEQS:
        for setting in SETTINGS:
            cells = [pair([target_response(seq, setting, k, basis)[b] for b in BATCHES], digits) for k in S50_KEYS]
            rows.append(f"| {seq} | {setting.capitalize()} | " + " | ".join(cells) + " |")
    return "\n".join(rows)


S51_ROWS = [(key, window, basis) for key in ("X2", "T21", "M", "DIS", "E34")
            for window in ("primary", "late") for basis in ("share", "per time")]


def table_s51():
    rows = ["| Quantity | Window, unit | WFD A | WFD B | KWW A | KWW B | Positive at | Batches separated |",
            "|---|---|---:|---:|---:|---:|---:|---:|"]
    for key, window, basis in S51_ROWS:
        cells = four(difference, key, basis, window)
        positive = sum(v > 0 for c in cells for v in c["starts"])
        unit = "share" if basis == "share" else "per time"
        rows.append(f"| {NAMES[key]} | {window.capitalize()}, {unit} | " + " | ".join(marked(c, 1 if basis == "share" else 2) for c in cells)
                    + f" | {positive} of 12 | {sum(c['separated'] for c in cells)} of 4 |")
    return "\n".join(rows)


def table_s52():
    rows = ["| Start | Δ*M*, unmodified | Δ*M*, modified | Diff. | Δ target-only, unmodified | "
            "Δ target-only, modified | Diff. | ΔX₂, unmodified | ΔX₂, modified | Diff. |",
            "|---|" + "---:|" * 9]
    for seq in SEQS:
        resp = {k: {s: response(seq, s, k) for s in SETTINGS} for k in ("M", "T21", "X2")}
        for box in STARTS:
            cells = []
            for k in ("M", "T21", "X2"):
                u, m = resp[k]["unmodified"][box], resp[k]["modified"][box]
                cells += [sg(u, 2), sg(m, 2), sg(m - u, 2)]
            rows.append(f"| {seq} {box} | " + " | ".join(cells) + " |")
    return "\n".join(rows)


def earlier():
    """The two earlier readouts, by sequence and by the setting of the side held fixed: six matched-start differences."""
    def pinned(rel):
        raw = (DERIVED / rel).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == EARLIER[rel], rel
        return list(csv.DictReader(raw.decode().splitlines(), delimiter="\t"))
    kww_share, wfd_runs, endpoint = (pinned(rel) for rel in EARLIER)
    share, keep = {}, {}
    numbers = lambda text: [float(v) for v in text.strip("[]").split(",")]
    for r in kww_share:
        if r["group"] == "KWW_ALL6" and r["window"] == "primary" and r["field"] == "O" and r["response"].startswith("target_OFF_minus_A"):
            share["KWW", r["response"].rsplit("_", 1)[1]] = numbers(r["values"])
    runs = {(r["window"], r["target_state"], r["partner_state"], r["common_id"]): float(r["O"]) for r in wfd_runs}
    assert {r["n_frames"] for r in wfd_runs} == {"300"}
    for state in ("A", "OFF"):
        share["WFD", state] = [runs["primary", "OFF", state, f"WFD_{box}"] - runs["primary", "A", state, f"WFD_{box}"] for box in STARTS]
    for r in endpoint:
        if (r["readout"] == "primary/tau10000ps/proportion/shared->shared" and r["response"].startswith("partners_OFF_minus_A")
                and r["group"] in ("KWW_ALL6", "WFD_ALL6")):
            keep[r["group"][:3], r["response"].rsplit("_", 1)[1]] = numbers(r["values"])
    assert set(share) == set(keep) == {(s, st) for s in SEQS for st in ("A", "OFF")} and all(len(v) == 6 for v in [*share.values(), *keep.values()])
    return share, keep


def table_s53():
    share, keep = earlier()
    rows = ["| Peptide | Setting of the side held fixed | Target modified: change in per-frame shared fraction *O* (neighbours fixed) | "
            "Neighbours modified: change in the share of shared partners shared again 10 ns later (target fixed) |", "|---|---|---:|---:|"]
    for seq in SEQS:
        for state, label in (("A", "Unmodified"), ("OFF", "Modified")):
            rows.append(f"| {seq} | {label} | {sg(sum(share[seq, state]) / 6, 3)} | {sg(sum(keep[seq, state]) / 6, 3)} |")
    return "\n".join(rows)


# ------------------------------------------------------------------------------------------------- text
def numbers():
    """Every number of the new text, formatted, with the qualitative statements asserted."""
    n = {}
    u, m = "unmodified", "modified"
    tr = lambda key, setting, **kw: four(target_response, setting, key, **kw)
    mean = lambda cells: [c["mean"] for c in cells]
    starts = lambda cells: [v for c in cells for v in c["starts"]]
    resolved = lambda cells: [c["separated"] for c in cells]

    # X2: rises at either setting
    x2 = tr("X2", u) + tr("X2", m)
    assert all(resolved(x2)) and all(v > 0 for v in starts(x2))
    n["x2"] = size(mean(x2))
    # the class in which only the target uses two sites
    t_u, t_m = tr("T21", u), tr("T21", m)
    assert all(resolved(t_u + t_m)) and all(v > 0 for v in starts(t_u + t_m))
    n["t21_u"], n["t21_m"] = size(mean(t_u)), size(mean(t_m))
    assert all(a["mean"] > b["mean"] for a, b in zip(t_u, tr("X2", u)))          # gained more than X2 itself
    # M at each setting
    m_u, m_m = tr("M", u), tr("M", m)
    assert all(v < 0 for v in mean(m_u)) and resolved(m_u) == [True, True, False, False]
    assert resolved(tr("M", u, basis="per time")) == [True, True, False, False]      # the same per sampled time
    assert all(resolved(m_m)) and all(v > 0 for v in starts(m_m))
    n["m_wfd_a"], n["m_wfd_b"], n["m_kww_a"], n["m_kww_b"] = (sg(v) for v in mean(m_u))
    n["m_m"] = size(mean(m_m))
    assert [c["same"] for c in m_u[2:]] == [2, 3]
    odd = {box: v for box, v in zip(base.BOXES["A"], m_u[2]["starts"]) if v > 0}
    assert list(odd) == ["A3"]
    n["kww_a3"] = sg(odd["A3"], 2)
    mu, lo, hi = t_interval(starts(m_u[2:]))
    assert lo < 0 < hi                                   # KWW: the six-start paired 95% interval contains zero
    n["m_kww_mean"] = sg(mu)
    n["m_kww_t"] = f"{sg(lo)} to {sg(hi)}"
    mu, lo, hi = t_interval(starts(m_u[:2]))
    assert hi < 0                                        # WFD: it lies below zero; the two rules give one verdict per sequence
    n["m_wfd_mean"] = sg(mu)
    n["m_wfd_t"] = f"{sg(lo)} to {sg(hi)}"
    share = [100 * a["mean"] / b["mean"] for a, b in zip(m_m, tr("X2", m))]
    n["m_of_x2"] = f"{min(share):.1f}–{max(share):.1f}"
    # the two joint classes
    d_u, d_m = tr("DIS", u), tr("DIS", m)
    assert all(resolved(d_u + d_m)) and all(v < 0 for v in starts(d_u + d_m))
    n["dis_u"], n["dis_m"] = size(mean(d_u)), size(mean(d_m))
    base_u = [level(s, "Neither", b, "DIS") for s in SEQS for b in BATCHES]
    base_m = [level(s, "Neighbours only", b, "DIS") for s in SEQS for b in BATCHES]
    n["dis_base_u"], n["dis_base_m"] = size(base_u), size(base_m)
    assert base_u[0] == max(base_u) and mean(m_u)[0] == min(mean(m_u))
    n["dis_base_wfd_a"], n["dis_base_rest"] = f"{base_u[0]:.1f}", size(base_u[1:])
    e_u, e_m = tr("E34", u), tr("E34", m)
    assert all(resolved(e_m)) and not any(resolved(e_u)) and all(v > 0 for v in mean(e_u + e_m))
    n["e34_u"], n["e34_m"] = size(mean(e_u)), size(mean(e_m))
    down = [(seq, box, v) for seq, cells in (("WFD", e_u[:2]), ("KWW", e_u[2:])) for c, b in zip(cells, BATCHES)
            for box, v in zip(base.BOXES[b], c["starts"]) if v <= 0]
    assert [d[:2] for d in down] == [("KWW", "A1"), ("KWW", "B1")] and all(v > 0 for v in starts(e_m))
    n["e34_down"] = f"A1, {sg(down[0][2], 2)}; B1, {sg(down[1][2], 2)} points"
    # denominators
    for key in S50_KEYS:
        for setting in (u, m):
            assert all((a > 0) == (b > 0) for a, b in zip(mean(tr(key, setting)), mean(tr(key, setting, basis="per time")))), key
    e_t = target_response("WFD", u, "E34", "per time")["A"]
    assert e_t["separated"] and not e_u[0]["separated"]
    n["e34_wfd_a_share"], n["e34_wfd_a_time"] = sg(e_u[0]["mean"], 2), sg(e_t["mean"], 3)
    quantities = (*S50_KEYS, "P12", "Y2", "E1")
    differ = sum(target_response(s, st, k)[b]["separated"] != target_response(s, st, k, "per time")[b]["separated"]
                 for k in quantities for s in SEQS for st in (u, m) for b in BATCHES)
    n["cells"], n["cells_differ"] = str(len(quantities) * 8), {9: "nine"}[differ]
    # the partner's side
    y_u, y_m = tr("Y2", u), tr("Y2", m)
    assert resolved(y_u) == [True, True, True, False] and resolved(y_m) == [False, False, True, False]
    n["y2_u"] = f"WFD {pair(y_u[:2], 1)}; KWW {pair(y_u[2:], 1)}"
    n["y2_m"] = f"WFD {pair(y_m[:2], 2)}; KWW {pair(y_m[2:], 2)}"
    for cells_y, cells_d in zip(y_u, tr("DIS", u)):      # the fall of Y2 is no larger than that of the two-disjoint class plus P12
        assert cells_d["mean"] < 0 and cells_y["mean"] < 0
    y_t = tr("Y2", m, basis="per time")
    assert resolved(y_t) == [True, False, False, False]
    n["y2_t_wfd_a"] = sg(y_t[0]["mean"], 2)
    p_m = tr("P12", m)
    assert all(resolved(p_m)) and all(v < 0 for v in mean(p_m))
    n["p12_m"] = size(mean(p_m))
    # the difference of responses
    d_m_ = four(difference, "M")
    assert all(resolved(d_m_)) and all(v > 0 for v in starts(d_m_))
    n["did_m"] = size(mean(d_m_))
    n["did_m_starts"] = f"{sg(min(starts(d_m_)))} to {sg(max(starts(d_m_)))}"
    n["did_m_wfd"], n["did_m_kww"] = (" / ".join(sg(c["mean"]) for c in cells) for cells in (d_m_[:2], d_m_[2:]))
    d_t = four(difference, "T21")
    assert all(resolved(d_t)) and all(v < 0 for v in starts(d_t))
    n["did_t_starts"] = f"{sg(min(starts(d_t)))} to {sg(max(starts(d_t)))}"
    for key in ("M", "T21"):
        for window in ("primary", "late"):
            for basis in ("share", "per time"):
                cells = four(difference, key, basis, window)
                assert all(resolved(cells)) and len({v > 0 for v in starts(cells)}) == 1, (key, window, basis)
    d_x = four(difference, "X2")
    assert sum(v > 0 for v in starts(d_x)) == 7 and sum(v < 0 for v in starts(d_x)) == 5
    assert resolved(d_x) == [False, False, True, False]
    n["did_x_kww_a"] = sg(d_x[2]["mean"])
    d_x_t = four(difference, "X2", basis="per time")
    assert resolved(d_x_t) == [True, False, False, False]
    n["did_x_wfd_a_t"] = sg(d_x_t[0]["mean"], 2)
    lev = [level(s, "Both", b, "X2") - level(s, "Target only", b, "X2") for s in SEQS for b in BATCHES]
    assert all(v > 0 for v in lev) and f"{min(lev):.1f}–{max(lev):.1f}" == "0.4–6.4"     # the level contrast of the preceding SI paragraph
    for seq, cells in (("wfd", d_x[:2]), ("kww", d_x[2:])):
        lo, hi = t_interval(starts(cells))[1:]
        n[f"did_x_t_{seq}"] = f"{sg(lo)} to {sg(hi)}"
    n["wfd_b_m"], n["wfd_b_t"], n["wfd_b_x"] = sg(d_m_[1]["mean"], 2), sg(d_t[1]["mean"], 2), sg(d_x[1]["mean"], 2)
    assert abs(d_m_[1]["mean"] + d_t[1]["mean"] - d_x[1]["mean"]) < 1e-9
    # the symmetric reading
    both = [level(s, "Both", b, "M") - level(s, "Neither", b, "M") for s in SEQS for b in BATCHES]
    one = [level(s, "Target only", b, "M") + level(s, "Neighbours only", b, "M") - 2 * level(s, "Neither", b, "M")
           for s in SEQS for b in BATCHES]
    assert all(abs(x - y - c["mean"]) < 1e-9 for x, y, c in zip(both, one, d_m_))
    n["both_wfd"], n["both_kww"] = " / ".join(sg(v) for v in both[:2]), " / ".join(sg(v) for v in both[2:])
    n["one_wfd"], n["one_kww"] = " / ".join(sg(v) for v in one[:2]), " / ".join(sg(v) for v in one[2:])
    nb_mod = four(describe, "Both", "Target only", "M")
    nb_un = four(describe, "Neighbours only", "Neither", "M")
    assert all(resolved(nb_mod)) and resolved(nb_un) == [False, False, False, True]
    n["nb_mod"] = size(mean(nb_mod))
    n["nb_un_wfd"], n["nb_un_kww"] = " / ".join(sg(c["mean"]) for c in nb_un[:2]), " / ".join(sg(c["mean"]) for c in nb_un[2:])
    # ratio scale
    ratio = {s: {box: value(seq, SETTINGS[s][0], box, "M") / value(seq, SETTINGS[s][1], box, "M") for seq in SEQS for box in STARTS}
             for s in (u, m)}
    per_seq = lambda s, seq: [value(seq, SETTINGS[s][0], box, "M") / value(seq, SETTINGS[s][1], box, "M") for box in STARTS]
    for seq in SEQS:
        ru, rm = per_seq(u, seq), per_seq(m, seq)
        assert all(b > a for a, b in zip(ru, rm)) and separated(rm[:3], ru[:3]) and separated(rm[3:], ru[3:])
    all_u = [v for seq in SEQS for v in per_seq(u, seq)]
    all_m = [v for seq in SEQS for v in per_seq(m, seq)]
    n["ratio_u"], n["ratio_m"] = f"{min(all_u):.2f}–{max(all_u):.2f}", f"{min(all_m):.2f}–{max(all_m):.2f}"
    del ratio
    fold = {s: [level(seq, SETTINGS[s][0], b, "E34") / level(seq, SETTINGS[s][1], b, "E34") for seq in SEQS for b in BATCHES] for s in (u, m)}
    n["fold_u"], n["fold_m"] = f"{min(fold[u]):.2f}–{max(fold[u]):.2f}", f"{min(fold[m]):.2f}–{max(fold[m]):.2f}"
    assert max(fold[u]) < min(fold[m])
    sep = 0
    for seq in SEQS:
        for b in BATCHES:
            f = {s: [value(seq, SETTINGS[s][0], box, "E34") / value(seq, SETTINGS[s][1], box, "E34") for box in base.BOXES[b]] for s in (u, m)}
            sep += separated(f[m], f[u])
    assert sep == 2
    n["e34_base_m"] = size([level(s, "Neighbours only", b, "E34") for s in SEQS for b in BATCHES])
    n["e34_base_u"] = size([level(s, "Neither", b, "E34") for s in SEQS for b in BATCHES])
    # late window
    late_u, late_m = tr("M", u, window="late"), tr("M", m, window="late")
    assert resolved(late_u) == [True, True, True, False] and all(resolved(late_m)) and all(v > 0 for v in mean(late_m))
    n["late_u_res"] = ", ".join(sg(c["mean"]) for c in late_u[:3]).replace(", " + sg(late_u[2]["mean"]), " and " + sg(late_u[2]["mean"]))
    n["late_u_kww_b"], n["late_m"] = sg(late_u[3]["mean"]), size(mean(late_m))
    late_d = four(difference, "M", window="late")
    n["late_did_wfd"], n["late_did_kww"] = " / ".join(sg(c["mean"]) for c in late_d[:2]), " / ".join(sg(c["mean"]) for c in late_d[2:])
    # WFD batch A carries the upper ends
    n["m_u_top"], n["m_u_rest"] = f"{-mean(m_u)[0]:.1f}", size(mean(m_u)[1:])
    n["did_top"], n["did_rest"] = f"{mean(d_m_)[0]:.1f}", size(mean(d_m_)[1:])
    assert mean(d_m_)[0] == max(mean(d_m_))
    # the note on the product of two batch means (Table S4a)
    shown_share = round(100 * base.mean("KWW", "Both", "B", "X2"), 1)
    shown_rec = round(base.mean("KWW", "Both", "B", "REC"), 2)
    n["product"] = f"{shown_share:.1f}% × {shown_rec:.2f} = {shown_share * shown_rec / 100:.2f}"
    n["by_run"] = f"{base.mean('KWW', 'Both', 'B', 'X2_t'):.2f}"
    assert n["product"].endswith("3.15") and n["by_run"] == "3.12"
    # the earlier readouts
    share, keep = earlier()
    means_o = [sum(v) / 6 for v in share.values()]
    means_k = [sum(v) / 6 for v in keep.values()]
    assert f"{min(means_o):.3f}–{max(means_o):.3f}" == "0.199–0.231" and f"{min(map(abs, means_k)):.3f}–{max(map(abs, means_k)):.3f}" == "0.036–0.226"
    every_o, every_k = [v for vs in share.values() for v in vs], [v for vs in keep.values() for v in vs]
    assert all(v > 0 for v in every_o) and all(v < 0 for v in every_k)
    n["o_starts"] = f"{sg(min(every_o), 3)} to {sg(max(every_o), 3)}"
    n["keep_starts"] = f"{sg(min(every_k), 3)} to {sg(max(every_k), 3)}"
    n["o_wfd"] = sg(100 * sum(share["WFD", "A"]) / 6, 2)
    x_wfd = sum(response("WFD", u, "X2").values()) / 6
    n["x2_wfd"] = sg(x_wfd, 2)
    worst = keep["WFD", "A"]
    n["keep_wfd_a"], n["keep_wfd_b"] = sg(sum(worst[:3]) / 3, 3), sg(sum(worst[3:]) / 3, 3)
    return n


def main_paragraph():
    n = numbers()
    return (
        "In a post hoc comparison, modifying the target increased the fraction of its contacts in which it used both sites "
        f"(X₂) at either neighbour setting ({n['x2']} percentage points across primary-window batch means). The setting "
        "changed how that gain was distributed. At all 12 matched starts, the target-only class gained less and joint "
        f"use (M) responded more positively with modified neighbours; the difference in the M response was {n['did_m']} "
        "points across the four batch means. The corresponding X₂ difference was positive at seven starts and negative at "
        f"five. With modified neighbours, M rose by {n['m_m']} points as three- or four-edge contacts gained share. With "
        "unmodified neighbours, contacts with two disjoint edges lost share in both sequences. The six-start mean change "
        f"in M was {n['m_wfd_mean']} points for WFD (paired 95% t interval, {n['m_wfd_t']}) and {n['m_kww_mean']} for "
        f"KWW ({n['m_kww_t']}), leaving the net change unresolved in KWW (SI Tables S50–S52). These population changes "
        "do not track individual pairs switching layouts. Modifying all 199 neighbours changes both the contacted partner "
        "and its surroundings.")


def si_totals_note():
    n = numbers()
    return ("The last column is the number of records divided by 299. For each run, the number of neighbours of a class per "
            "sampled time is its count divided by 299; a batch value is the equal-weight mean over its three runs, and the "
            f"product of two displayed batch means need not reproduce it (KWW with both modified, batch B: {n['product']}, "
            f"against {n['by_run']} computed run by run).")


def si_joint_sentences():
    w = lambda arm, key: base.pct("WFD", arm, key)
    k = lambda arm, key: base.pct("KWW", arm, key)
    return (
        "Under the target-only operation the primary-window batch means of the two joint classes moved in opposite directions "
        "in both sequences and both batches. Contacts with two disjoint edges fell "
        f"(WFD {w('Neither', 'DIS')}% to {w('Target only', 'DIS')}%; KWW {k('Neither', 'DIS')}% to {k('Target only', 'DIS')}%), "
        "with the runs of the two arms separated in all four batches. Three- or four-edge contacts rose in the batch means "
        f"(WFD {w('Neither', 'E34')}% to {w('Target only', 'E34')}%; KWW {k('Neither', 'E34')}% to {k('Target only', 'E34')}%), "
        "but as a share of contacts the runs of the two arms overlap in every batch. Their sum *M* fell in the batch means "
        f"(WFD {w('Neither', 'M')}% to {w('Target only', 'M')}%; KWW {k('Neither', 'M')}% to {k('Target only', 'M')}%); the runs "
        "are separated in both WFD batches and in neither KWW batch (Table S50). Which of the two is called the multi-site "
        "endpoint therefore changes the sign of the batch-mean response to this operation.")


def si_y2_sentence():
    return ("The unmodified side also responded: with only the target modified, the batch means of Y₂ fell below their values "
            f"with neither modified (WFD {base.pct('WFD', 'Neither', 'Y2')}% to {base.pct('WFD', 'Target only', 'Y2')}%; "
            f"KWW {base.pct('KWW', 'Neither', 'Y2')}% to {base.pct('KWW', 'Target only', 'Y2')}%; the runs of the two arms are "
            "separated in three of the four batches, not in KWW batch B).")


def si_figure_note():
    return ("For WFD, shown in panel a, the target-only arm’s batch means of the third row lie above those with neither modified and the batch means "
            "of the fourth lie below. For the fourth row the runs of the two arms are separated in both batches; for the third "
            "they overlap (Table S50).")


def si_block():
    n = numbers()
    return "\n\n".join([
        "**Response to modifying the target at each setting of its neighbours (post hoc).** The four arms of a start share "
        "its initial coordinates. The response of a class to modifying the target can therefore be read at each setting of "
        "the 199 neighbours, as the arm with the target modified minus the arm with the target unmodified: Target only minus "
        "Neither with unmodified neighbours, and Both minus Neighbours only with modified neighbours. Table S50 gives, for "
        "each batch, the mean of the three matched-start differences. As above, the runs of two arms are called separated "
        "when the three run values of one arm all lie above, or all below, those of the other; the three matched differences "
        "then share one sign. This describes three runs per arm and is not an interval estimate. For each sequence the "
        "paired 95% t interval uses its six start-level differences (two batches, 5 degrees of freedom). The comparison was made after the "
        "totals of Table S4a had been seen and is not a prespecified endpoint.",

        "**Table S50. Response of each layout class to modifying the target, at each setting of its neighbours.** Primary "
        "window; batches A / B; percentage points of the contact records of a run. Parentheses mark batch differences for "
        "which the runs of the two arms overlap. Before rounding, Δ*M* = Δ(two disjoint edges) + Δ(three or four edges), "
        "and ΔX₂ = Δ(target: 2 sites; partner: 1) + Δ*M*. The total columns overlap the component columns.",

        table_s50("share"),

        "**The same responses per sampled time.** Neighbours of each class per sampled time (count divided by 299, averaged "
        "over the three runs of a batch).",

        table_s50("per time"),

        f"X₂ rose in all 24 within-setting contrasts (12 matched starts, each evaluated at both neighbour settings). "
        f"The eight sequence–batch–setting means rose by {n['x2']} points, with separated arm ranges in each. With unmodified "
        f"neighbours the class in which only the target uses two sites gained {n['t21_u']} points, more than X₂ itself, and "
        f"*M* fell in all four batch means. The runs were separated in the two WFD batches ({n['m_wfd_a']} and "
        f"{n['m_wfd_b']} points) and in neither KWW batch. In KWW batch A two starts fell and one rose (A3, {n['kww_a3']} "
        f"points; mean {n['m_kww_a']}); in batch B all three fell (mean {n['m_kww_b']}), but the runs of the two arms "
        f"overlap. The six-start paired 95% interval of the change in *M* gives the same verdict: {n['m_wfd_t']} points for "
        f"WFD and {n['m_kww_t']} for KWW. An interval that contains zero is not evidence that *M* was unchanged in KWW. With "
        f"modified neighbours the same class gained {n['t21_m']} points and *M* {n['m_m']} points, with separated runs in "
        f"all four batches for each. At that setting *M* is {n['m_of_x2']}% of the gain in X₂. This is the arithmetic share of a net "
        "change in shares of contacts, not the fraction of new two-site contacts that became joint.",

        "In the batch means the two joint classes changed in opposite directions at both settings. Contacts with two "
        f"disjoint edges lost share in all 24 within-setting contrasts, with separated arm ranges for all eight "
        f"sequence–batch–setting means: by {n['dis_u']} points "
        f"with unmodified neighbours, from starting shares of {n['dis_base_u']}%, and by {n['dis_m']} points with modified "
        f"neighbours, from {n['dis_base_m']}%. Three- or four-edge contacts gained {n['e34_m']} points with modified "
        f"neighbours (runs separated in all four batches) and {n['e34_u']} points with unmodified neighbours, where the runs "
        f"overlap in every batch as a share of contacts and two KWW starts fell ({n['e34_down']}). WFD batch A had the "
        f"largest starting share of contacts with two disjoint edges ({n['dis_base_wfd_a']}%, against {n['dis_base_rest']}% "
        "in the other three batches) and the largest fall of *M*; it should not be read as typical of the four batches.",

        "Per sampled time, every batch mean of Table S50 keeps its sign, but whether the runs are separated can change. "
        "For the gain of three- or four-edge contacts in WFD batch A with unmodified neighbours the runs overlap as a share "
        f"({n['e34_wfd_a_share']} points) and are separated per sampled time ({n['e34_wfd_a_time']} neighbours). Among the "
        f"{n['cells']} combinations of eight quantities (the five of Table S50, the class in which only the partner uses two "
        "sites, the partner’s total Y₂ and one-edge contacts), two sequences, two settings and two batches, the verdict "
        f"differs between the two denominators in {n['cells_differ']}. Each statement here holds for its own denominator.",

        f"The partner’s two-site share (Y₂) declined in the four batch means with unmodified neighbours "
        f"({n['y2_u']} points; parentheses denote overlapping ranges). With modified neighbours, the partner-only class "
        f"lost {n['p12_m']} points while *M* rose. Y₂ showed no consistent response: only KWW batch A separated by share "
        f"({n['y2_m']} points), whereas only WFD batch A separated per sampled time ({n['y2_t_wfd_a']} neighbours).",

        "**Table S51. Difference between the two responses at matched starts.** For each start, the response to modifying "
        "the target with modified neighbours minus the response with unmodified neighbours (Both − Neighbours only − Target "
        "only + Neither). Batch means, in percentage points of contact records (share) or in neighbours per sampled time. "
        "Parentheses mark batches in which the three responses at one setting do not all lie above, or all below, those at "
        "the other. The late window (300.5–598.5 ns) belongs to the same trajectories and is not an independent replication.",

        table_s51(),

        f"In the primary window the response of *M* was more positive with modified neighbours at all 12 starts "
        f"({n['did_m_starts']} points; batch means {n['did_m_wfd']} for WFD and {n['did_m_kww']} for KWW), and the gain of the "
        f"class in which only the target uses two sites was smaller at all 12 ({n['did_t_starts']}). Both hold in the late "
        "window and per sampled time, with separated responses in all four batches in each case. Their sum, the difference "
        "in the response of X₂, was positive at seven starts and negative at five. Its responses were separated in one batch "
        f"as a share (KWW A, {n['did_x_kww_a']} points) and in another per sampled time (WFD A, {n['did_x_wfd_a_t']} "
        f"neighbours); the six-start paired 95% intervals are {n['did_x_t_wfd']} points for WFD and {n['did_x_t_kww']} for "
        f"KWW. WFD batch B shows the arithmetic: {n['wfd_b_m']} points for *M* and {n['wfd_b_t']} for the target-only class "
        f"leave {n['wfd_b_x']} for X₂. The composition of the target’s gain thus differed between the settings more "
        "consistently than its size; the data do not show that the size was the same. This difference of responses is not "
        "the contrast of the preceding paragraph on totals, which compares the levels of X₂ in the two arms with the target "
        "modified.",

        "The difference of responses is symmetric under exchange of the target and neighbour operations; nonadditivity in "
        "percentage points is not a test of cooperativity. The ratio of *M* shares (target modified / unmodified) was also "
        "larger with modified neighbours at all 12 starts, with separated ranges in all four batches. For three- or four-edge "
        f"contacts alone, however, only two batches separated on the ratio scale (batch-mean ratios {n['fold_u']} with "
        f"unmodified versus {n['fold_m']} with modified neighbours). The larger gain in points starts from a larger share "
        f"({n['e34_base_m']}% versus {n['e34_base_u']}%).",

        f"In the late window of the same trajectories, the fall in *M* with unmodified neighbours separated in both WFD "
        f"batches and KWW A ({n['late_u_res']} points), but not in KWW B ({n['late_u_kww_b']}). With modified neighbours "
        f"*M* rose by {n['late_m']} points and all four batches separated. In the primary window WFD A had the largest "
        f"difference of responses ({n['did_top']} points versus {n['did_rest']} elsewhere) and the largest starting share "
        "of two-disjoint-edge contacts. Each CG box contains one designated target. Switching the terms on its 199 "
        "neighbours changes the contacting partner along with its surroundings. The AA experiment instead biases 24 "
        "molecules of one component and leaves the eight molecules of the other component unrestrained; neither CG "
        "neighbour setting reproduces that intervention.",

        "**Table S52. The twelve matched starts.** Response to modifying the target with unmodified and with modified "
        "neighbours, in percentage points of contact records (primary window). Diff. is the response with modified "
        "neighbours minus that with unmodified neighbours, computed before rounding. The target-only class is “Target: 2 "
        "sites; partner: 1”.",

        table_s52(),

        "**Table S53. Two earlier readouts of the same runs.** Primary window; each entry is the mean of six matched-start "
        "differences, as a fraction. In each row one side is held at the stated setting and the other is modified.",

        table_s53(),

        "*O* is computed frame by frame over the 300 sampled frames of the window (0.5–299.5 ns). In each frame in which "
        "at least one neighbour contacts either of the target’s two sites, the number of neighbours contacted by both sites "
        "is divided by the number contacted by either, and these ratios are averaged. X₂ of Table S4a instead pools the "
        "contact records of the 299 "
        f"earlier endpoints before dividing. Over the six WFD starts with unmodified neighbours, modifying the target "
        f"changed *O* by {n['o_wfd']} points and X₂ by {n['x2_wfd']} points. Only X₂ is the exact sum of the classes of "
        "Table S4a, which is why the decomposition above uses it. The second readout takes the partner–time pairs in which "
        "a neighbour was contacted by both sites at the earlier of two times 10 ns apart (both in the primary window; 290 "
        "pairs of times) and gives the share in which it was contacted by both again at the later time, as a ratio of "
        "window sums. The pair may separate and re-form in between: this is an endpoint proportion, not a lifetime. It is "
        "a post hoc description; its rule was written after the transition counts had been seen and before the proportions "
        f"were computed. In every cell all six matched-start differences have the sign of the mean ({n['o_starts']} for "
        f"*O*; {n['keep_starts']} for the endpoint share). The 24 differences of a column come from 12 starts at two fixed "
        "settings and are not 24 independent packings. In the WFD cell with the target unmodified, batch A "
        f"({n['keep_wfd_a']}) and batch B ({n['keep_wfd_b']}) differ several-fold. Neither readout is a component of X₂.",
    ])


# ---------------------------------------------------------------------------------------------- outputs
ABSENT = {"manuscript.md": ("KWW gave the same contrast", "Does counting all joint contacts", "on its 199 partners", "0.199–0.231",
                            "0.036–0.226", "from 16.0% to 5.3%"),
          "supporting_information.md": ("multiplied by a percentage", "Target/background", "moved in opposite directions in both sequences and both batches. Three-",
                                        "the third row increases even as the fourth falls")}


def check():
    m_text, si_text = (PAPER / "manuscript.md").read_text(), (PAPER / "supporting_information.md").read_text()
    one, two = base.tables()
    assert si_text.count(one) == 1 and si_text.count(two) == 1, "Table S4a differs from the counts"
    kept_m, kept_si = base.facts()
    kept_m = [item for item in kept_m if item not in base.REPLACED_BY_HELD_BACK]
    for text, wanted, name in ((m_text, kept_m, "manuscript.md"), (si_text, kept_si, "supporting_information.md")):
        for item in wanted:
            assert item in text, f"{name}: {item!r} not found"
    assert m_text.count(main_paragraph()) == 1, "the article paragraph differs from the counts"
    blocks = [si_totals_note(), si_joint_sentences(), si_y2_sentence(), si_figure_note(), si_block()]
    for block in blocks:
        assert si_text.count(block) == 1, f"SI text differs from the counts: {block[:70]!r}"
    for name, text in (("manuscript.md", m_text), ("supporting_information.md", si_text)):
        for phrase in ABSENT[name]:
            assert phrase not in text, f"{name}: superseded text still present: {phrase!r}"
    assert "on its 199 neighbours, with six matched starting packings" in m_text and "| Target/neighbour CG intervention" in si_text
    print(f"Table S4a: 16 rows in two blocks match; {len(kept_m)} kept main-text and {len(kept_si)} kept SI statements match; "
          f"the article paragraph, {len(blocks)} SI passages and Tables S50–S53 ({4 + 4 + len(S51_ROWS) + 12 + 4} rows) match the counts; "
          f"{sum(map(len, ABSENT.values()))} superseded phrases are absent")


def cross_check():
    """Against the audit tables written separately (other code, same signed counts)."""
    folder = next(p / "paper2_figure6a_target_response_audit_20261208" for p in PAPER.parents if (p / "paper2_figure6a_target_response_audit_20261208").is_dir())
    rows = list(csv.DictReader((folder / "AUDIT_TABLES.tsv").open(), delimiter="\t"))
    seen = 0
    for r in rows:
        key = r["quantity"]
        if key == "REC":
            continue
        cell = target_response(r["sequence"], r["neighbours"], key, r["basis"], r["window"])[r["batch"]]
        assert abs(cell["mean"] - float(r["batch_mean_response"])) < 5e-6, r
        assert cell["same"] == int(r["same_sign_of_3"]) and cell["separated"] == bool(int(r["arm_ranges_separated"])), r
        seen += 1
    follow = list(csv.reader((folder / "FOLLOWUP_TABLES.tsv").open(), delimiter="\t"))[1:]
    did = 0
    for r in follow:
        if r[0] == "did":
            cell = difference(r[4], r[1], r[3], r[2])[r[5]]
            assert abs(cell["mean"] - float(r[6])) < 5e-6 and cell["same"] == int(r[7]) and cell["separated"] == bool(int(r[8])), r
            did += 1
    print(f"cross-check: {seen} batch responses of the audit table and {did} differences of responses of the follow-up table agree")


def write():
    text = "\n\n".join(["Table S50, share", table_s50("share"), "Table S50, per sampled time", table_s50("per time"),
                        "Table S51", table_s51(), "Table S52", table_s52(), "Table S53", table_s53()])
    (HERE / "v02210_target_response_tables.md").write_text(text + "\n")
    with (HERE / "v02210_target_response.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["table", "window", "basis", "quantity", "sequence", "neighbours", "batch", "mean", "same_sign_of_3", "runs_separated",
                    "start1", "start2", "start3"])
        for window in RUNS:
            for basis in ("share", "per time"):
                for key in (*S50_KEYS, "P12", "Y2", "E1"):
                    for seq in SEQS:
                        for setting in SETTINGS:
                            for b, c in target_response(seq, setting, key, basis, window).items():
                                w.writerow(["response", window, basis, key, seq, setting, b, f"{c['mean']:.6f}", c["same"], int(c["separated"]),
                                            *(f"{v:.6f}" for v in c["starts"])])
                        for b, c in difference(seq, key, basis, window).items():
                            w.writerow(["difference", window, basis, key, seq, "modified minus unmodified", b, f"{c['mean']:.6f}", c["same"],
                                        int(c["separated"]), *(f"{v:.6f}" for v in c["starts"])])
    print(text)


if __name__ == "__main__":
    if "--check" in sys.argv:
        check()
    elif "--cross-check" in sys.argv:
        cross_check()
    else:
        write()
