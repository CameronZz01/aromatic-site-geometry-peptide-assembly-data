#!/usr/bin/env python3
"""Chain-context panel: all 68 isomer contrasts in one direction (1,3 arrangement minus adjacent).

Reads the full-precision batch-level contrasts generated on 2026-11-15 from the accepted
per-run tables (`chain_context_contrasts_source.tsv`, a byte copy of
`tables_v0.6.1/scope_contrasts_data.tsv`; 3,522 regression checks against the accepted
judge tables at that time).  No trajectory is read and nothing is simulated.

The source writes KWW- and KFF-family contrasts as 1,3 minus adjacent but keeps WFD minus WDF
(adjacent minus 1,3).  Here every contrast is 1,3 minus adjacent.

Checks before anything is written:
  1. every batch-level contrast and separation label is recomputed from the stored run lists;
  2. every rounded entry is compared with the table printed in the v0.10 SI (source direction);
  3. pooled contrasts are recomputed from the merged per-run file of 366 runs where it holds
     both sequences (an independent path to the same accepted values).

Run:  python3 -I -B chain_context_unified.py
"""
import csv
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = HERE / "chain_context_contrasts_source.tsv"
PRINTED = ROOT / "data_use_and_planning/paper2_manuscript_v0.10/SI_v0.10.md"
MERGED = ROOT / ("peptide_martini/experiment_results/extension2/document_reading/paper2_derived/"
                 "M21_SCIENCE_CLOSE18_20261018/SEVEN_NODE_MERGED366/run_windows366.json")
SOURCE_SHA = "5892f30f2578ab0457050dc0954aad3ef3eb6b7c5e36e4d8dc1586468a66adac"

WINDOWS = (("main", "primary"), ("late", "late"))
QUANT = ("O", "d", "U")
MODEL = {"M3": "adapted Martini 3", "M2": "Martini 2.1"}
CONTEXT = {"tri": "tripeptide", "tetra-C": "tetrapeptide, Ser at C-terminus",
           "tetra-N": "tetrapeptide, Ser at N-terminus", "penta": "pentapeptide", "hepta": "heptapeptide"}
CONTEXT_ORDER = list(CONTEXT)
FAMILY_ORDER = ["KWW", "KFF", "WFD"]
MINUS = "−"


def mean(values):
    return math.fsum(values) / len(values)


def arrangement(seq):
    """'1,3' when the two aromatic residues of the three-residue core are separated by one residue."""
    core = seq.strip("S")
    assert len(core) == 3, seq
    positions = [i for i, residue in enumerate(core) if residue in "WF"]
    assert len(positions) == 2, seq
    return "1,3" if positions == [0, 2] else "adjacent"


def family(seq):
    core = seq.strip("S")
    if "D" in core:
        return "WFD"
    return "KFF" if "F" in core else "KWW"


def separation(focal, reference):
    if min(focal) > max(reference):
        return "above"
    if max(focal) < min(reference):
        return "below"
    return "overlap"


def signed(value, digits):
    text = f"{abs(value):.{digits}f}"
    if float(text) == 0:
        return ("+" if value >= 0 else MINUS) + text
    return ("+" if value > 0 else MINUS) + text


def load():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA, "source table changed"
    cells = defaultdict(dict)
    checks = carried = 0
    with open(SOURCE, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["context"], row["condition"], row["focal"], row["reference"], row["model"])
            value = float(row["C"])
            entry = {"C": value}
            if row["batch"] != "pooled":
                entry["sep"] = row["separation"]
                if row["focal_runs"].strip():
                    focal, reference = json.loads(row["focal_runs"]), json.loads(row["reference_runs"])
                    assert abs(mean(focal) - mean(reference) - value) < 1e-12, row
                    assert separation(focal, reference) == row["separation"], row
                    checks += 2
                    entry.update(focal=focal, reference=reference)
                else:
                    # tripeptide WKW minus WWK: carried from the accepted table, which holds the run lists
                    assert row["context"] == "tri" and row["reference"] == "WWK", row
                    carried += 1
            cells[key][(row["window"], row["quantity"], row["batch"])] = entry
    return cells, checks, carried


def batches_of(cell):
    labels = sorted({batch for (_, _, batch) in cell if batch != "pooled"})
    assert labels in (["A", "B"], ["B3", "B4"]), labels
    return labels


def unify(cells):
    rows = []
    for (context, condition, focal, reference, model), cell in cells.items():
        flip = arrangement(focal) == "adjacent"
        assert arrangement(reference if flip else focal) == "1,3" and arrangement(focal if flip else reference) == "adjacent"
        labels = batches_of(cell)
        different_rounds = (context == "tri" and "WWK" in (focal, reference)) or any(
            len(e["focal"]) != len(e["reference"]) for k, e in cell.items() if k[2] != "pooled" and "focal" in e)
        row = dict(family=family(focal), context=context, condition=condition, model=model,
                   one_three=reference if flip else focal, adjacent=focal if flip else reference,
                   flipped_from_source=flip, tripeptide_read_batches=labels == ["B3", "B4"],
                   different_rounds=different_rounds)
        for window, _ in WINDOWS:
            for quantity in QUANT:
                pooled = cell[(window, quantity, "pooled")]["C"]
                seps = [cell[(window, quantity, label)]["sep"] for label in labels]
                if flip:
                    pooled = -pooled
                    seps = [{"above": "below", "below": "above", "overlap": "overlap"}[s] for s in seps]
                row[f"{quantity}_{window}"] = pooled
                row[f"{quantity}_{window}_sep"] = "".join({"above": "+", "below": MINUS, "overlap": "o"}[s] for s in seps)
            row[f"closer_{window}"] = "1,3" if row[f"d_{window}"] < 0 else "adjacent"
            row[f"shares_more_{window}"] = "1,3" if row[f"O_{window}"] > 0 else "adjacent"
            row[f"closer_shares_more_{window}"] = row[f"closer_{window}"] == row[f"shares_more_{window}"]
        rows.append(row)
    rows.sort(key=lambda r: (FAMILY_ORDER.index(r["family"]), r["adjacent"].strip("S"), CONTEXT_ORDER.index(r["context"]),
                             r["condition"] != "low", r["model"] != "M3"))
    return rows


def check_printed(cells):
    """Compare every rounded entry with the table printed in the v0.10 SI (source direction)."""
    model_name = {"Martini 2.1": "M2", "adapted-M3": "M3"}
    printed, compared = {}, 0
    for line in PRINTED.read_text(encoding="utf-8").split("\n"):
        cols = [c.strip() for c in line.split("|")]
        if len(cols) >= 11 and MINUS in cols[3] and cols[4] in model_name:
            focal, reference = [s.strip() for s in cols[3].split(MINUS)]
            printed[(cols[2], focal, reference, model_name[cols[4]])] = cols[5:11]
    assert len(printed) == 68, len(printed)
    for (context, condition, focal, reference, model), cell in cells.items():
        entries = printed[(condition, focal, reference, model)]
        labels = batches_of(cell)
        position = 0
        for quantity in QUANT:
            for window, _ in WINDOWS:
                text = entries[position].replace("†", "")
                position += 1
                number, symbols = re.match(r"([+\-−]?[0-9.]+) \((..)\)", text).groups()
                digits = 2 if quantity == "U" else 3
                value = cell[(window, quantity, "pooled")]["C"]
                assert abs(float(number.replace(MINUS, "-")) - value) <= 0.5 * 10 ** -digits + 1e-9, (focal, quantity, window)
                mine = "".join({"above": "+", "below": MINUS, "overlap": "o"}[cell[(window, quantity, b)]["sep"]] for b in labels)
                assert mine == symbols, (focal, reference, quantity, window, mine, symbols)
                compared += 2
    return compared


def check_merged(cells):
    """Recompute pooled contrasts from the merged per-run file of 366 runs, where both sequences are present."""
    runs = defaultdict(list)
    for record in json.loads(MERGED.read_text()):
        runs[(record["sequence"], record["model"], record["condition"], record["window"])].append(record)
    compared, covered = 0, set()
    for (context, condition, focal, reference, model), cell in cells.items():
        for window, _ in WINDOWS:
            a, b = runs.get((focal, model, condition, window)), runs.get((reference, model, condition, window))
            if not a or not b or len(a) != 6 or len(b) != 6:
                continue
            for quantity, field in (("O", "O"), ("d", "d_nm"), ("U", "U")):
                value = mean([r[field] for r in a]) - mean([r[field] for r in b])
                assert abs(value - cell[(window, quantity, "pooled")]["C"]) < 1e-9, (focal, reference, model, condition, window, quantity)
                compared += 1
            covered.add((context, condition, focal, reference, model))
    return compared, len(covered)


def label(row):
    mark = ("‡" if row["tripeptide_read_batches"] else "") + ("†" if row["different_rounds"] else "")
    return f"{row['one_three']} {MINUS} {row['adjacent']}{mark}"


def markdown(rows, model):
    residues = {"tri": 3, "tetra-C": 4, "tetra-N": 4, "penta": 5, "hepta": 7}
    title = {"M3": "Adapted Martini 3 (Table S23)", "M2": "Martini 2.1 (Table S24)"}[model]
    head = (f"| {title}: 1,3 minus adjacent | Residues | Peptides per box | ΔO, primary | ΔO, late | "
            "Δd (nm), primary | Δd (nm), late | ΔU, primary | ΔU, late | Closer isomer shares more, primary / late |")
    lines = [head, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in rows:
        if r["model"] != model:
            continue
        cellsx = []
        for quantity in QUANT:
            for window, _ in WINDOWS:
                digits = 2 if quantity == "U" else 3
                cellsx.append(f"{signed(r[f'{quantity}_{window}'], digits)}\u00a0({r[f'{quantity}_{window}_sep']})")
        verdict = "\u00a0/\u00a0".join("yes" if r[f"closer_shares_more_{w}"] else "no" for w, _ in WINDOWS)
        lines.append(f"| {label(r)} | {residues[r['context']]} | {'600' if r['condition'] == 'low' else '1,200'} | "
                     + " | ".join(cellsx) + f" | {verdict} |")
    return "\n".join(lines) + "\n"


def summary(rows):
    out = {}
    for model in MODEL:
        selected = [r for r in rows if r["model"] == model]
        info = {"contrasts": len(selected)}
        for window, name in WINDOWS:
            closer_13 = [r for r in selected if r[f"closer_{window}"] == "1,3"]
            farther_13 = [r for r in selected if r[f"closer_{window}"] == "adjacent"]
            exceptions = [r for r in selected if not r[f"closer_shares_more_{window}"]]
            clear = lambda r, q: r[f"{q}_{window}_sep"] in ("++", MINUS * 2)
            resolved = [r for r in selected if clear(r, "O") and clear(r, "d")]
            info[name] = {
                "O_and_d_both_separated_in_both_batches": len(resolved),
                "closer_isomer_shares_more_among_those": sum(bool(r[f"closer_shares_more_{window}"]) for r in resolved),
                "one_three_closer_with_d_separated_in_both_batches": sum(clear(r, "d") for r in closer_13),
                "one_three_closer_d_not_separated": [dict(contrast=f"{r['one_three']} - {r['adjacent']}", condition=r["condition"],
                                                         dd_nm=round(r[f"d_{window}"], 6), dd_batches=r[f"d_{window}_sep"])
                                                    for r in closer_13 if not clear(r, "d")],
                "one_three_isomer_closer": len(closer_13),
                "one_three_isomer_shares_more": sum(r[f"shares_more_{window}"] == "1,3" for r in selected),
                "closer_isomer_shares_more": len(selected) - len(exceptions),
                "one_three_closer_and_shares_more": sum(r[f"shares_more_{window}"] == "1,3" for r in closer_13),
                "one_three_farther_and_shares_less": sum(r[f"shares_more_{window}"] == "adjacent" for r in farther_13),
                "one_three_farther_and_shares_more": sum(r[f"shares_more_{window}"] == "1,3" for r in farther_13),
                "exceptions": [dict(contrast=f"{r['one_three']} - {r['adjacent']}", condition=r["condition"],
                                    dO=round(r[f"O_{window}"], 6), dO_batches=r[f"O_{window}_sep"],
                                    dd_nm=round(r[f"d_{window}"], 6), dd_batches=r[f"d_{window}_sep"]) for r in exceptions],
                "dd_range_nm": [round(min(r[f"d_{window}"] for r in selected), 6), round(max(r[f"d_{window}"] for r in selected), 6)],
                "dO_range": [round(min(r[f"O_{window}"] for r in selected), 6), round(max(r[f"O_{window}"] for r in selected), 6)],
                "dU_same_sign_as_dO": sum(r[f"U_{window}"] * r[f"O_{window}"] > 0 for r in selected),
            }
        out[model] = info
    # the two condition packages: same contrast, same model, 600 versus 1,200 peptides
    pairs = defaultdict(dict)
    for r in rows:
        pairs[(r["model"], r["context"], r["one_three"], r["adjacent"])][r["condition"]] = r
    both = [p for p in pairs.values() if set(p) == {"low", "high"}]
    package = {"pairs": len(both)}
    for window, name in WINDOWS:
        block = {}
        for quantity in QUANT:
            block[quantity] = {
                "same_sign": sum(p["low"][f"{quantity}_{window}"] * p["high"][f"{quantity}_{window}"] > 0 for p in both),
                "max_abs_difference": round(max(abs(p["high"][f"{quantity}_{window}"] - p["low"][f"{quantity}_{window}"]) for p in both), 6),
                "both_packages_both_batches_separated_same_way": sum(
                    p["low"][f"{quantity}_{window}_sep"] == p["high"][f"{quantity}_{window}_sep"]
                    and p["low"][f"{quantity}_{window}_sep"] in ("++", MINUS * 2) for p in both),
            }
        package[name] = block
    for model in MODEL:
        selected = [r for r in rows if r["model"] == model]
        out[model]["O_and_d_batch_entries_with_overlapping_ranges"] = sum(
            "o" in r[f"{q}_{w}_sep"] for r in selected for q in ("O", "d") for w, _ in WINDOWS)
    out["condition_packages"] = package
    return out


def main():
    cells, run_list_checks, carried = load()
    assert len(cells) == 68
    printed_checks = check_printed(cells)
    merged_checks, merged_rows = check_merged(cells)
    rows = unify(cells)
    assert len(rows) == 68 and sum(r["flipped_from_source"] for r in rows) == 10

    fields = ["family", "context", "condition", "model", "one_three", "adjacent", "flipped_from_source",
              "tripeptide_read_batches", "different_rounds"]
    for window, _ in WINDOWS:
        for quantity in QUANT:
            fields += [f"{quantity}_{window}", f"{quantity}_{window}_sep"]
        fields += [f"closer_{window}", f"shares_more_{window}", f"closer_shares_more_{window}"]
    with open(HERE / "chain_context_contrasts_unified.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    for model, name in MODEL.items():
        (HERE / f"chain_context_contrasts_unified_{model}.md").write_text(markdown(rows, model), encoding="utf-8")

    result = {
        "source": SOURCE.name, "source_sha256": SOURCE_SHA,
        "direction": "1,3 arrangement minus adjacent arrangement in every row; ten WFD-family rows reversed relative to the source",
        "contrasts": len(rows),
        "checks": {
            "batch_contrasts_and_separations_recomputed_from_run_lists": run_list_checks,
            "batch_entries_without_run_lists_carried_from_accepted_table": carried,
            "rounded_entries_and_symbols_equal_to_v0.10_SI_table": printed_checks,
            "pooled_contrasts_recomputed_from_merged_366_run_file": merged_checks,
            "contrasts_covered_by_merged_366_run_file": merged_rows,
            "failures": 0,
        },
        "summary": summary(rows),
        "note": ("Rows share reference trajectories (for example WKW with both KWW and WWK), the two windows come from the "
                 "same runs, and the two condition packages reuse no run but repeat the same sequences; counts of rows are "
                 "not counts of independent tests."),
    }
    (HERE / "CHAIN_CONTEXT_UNIFIED_VERIFY.json").write_text(json.dumps(result, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(result["checks"], indent=1))
    print(json.dumps(result["summary"], ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
