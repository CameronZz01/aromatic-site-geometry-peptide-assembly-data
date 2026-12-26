"""Single-peptide coarse-grained rows of Table S26 from the run means in free_penta_cg.tsv."""

import csv
import itertools
import math
from pathlib import Path
from statistics import mean


DATA = Path(__file__).with_name("free_penta_cg.tsv")
MODELS = {"M2": "Martini 2.1", "M3": "adapted Martini 3"}
RUN_TAG = {"M2": "M2", "M3": "M3_k75"}
SEQUENCES = ("SKWWS", "SWKWS", "SWWKS")


def run_means():
    """Return six start means in nm per model and sequence, including SWWKS."""
    identities = {
        f"g4freepenta36__{seq}__{RUN_TAG[model]}__s{i}": (model, seq)
        for model in MODELS for seq in SEQUENCES for i in range(1, 7)
    }
    groups = {key: [] for key in identities.values()}
    with DATA.open(encoding="utf-8", newline="") as handle:
        for run in csv.DictReader(handle, delimiter="\t"):
            name = run["run_id"]
            if name not in identities:
                raise ValueError(f"Unexpected or repeated CG run: {name}")
            grid = tuple(int(run[k]) for k in
                         ("window_start_ns", "window_end_ns", "frame_step_ps", "frames"))
            value = float(run["d_mean_nm"])
            if grid != (50, 200, 20, 7501) or not math.isfinite(value) or value <= 0:
                raise ValueError(f"Invalid time grid or distance: {name}")
            groups[identities.pop(name)].append(value)
    if identities:
        raise ValueError(f"Missing CG runs: {sorted(identities)}")
    return groups


def contrast(left, right):
    """Equal-start mean difference and range across all 6 x 6 combinations."""
    differences = [a - b for a, b in itertools.product(left, right)]
    return mean(left) - mean(right), min(differences), max(differences)


def rows():
    data = run_means()
    result = []
    for model, label in MODELS.items():
        starts = [data[model, seq] for seq in SEQUENCES]
        cells = [f"{mean(x):.3f}\u00a0({min(x):.3f}–{max(x):.3f})" for x in starts]
        delta, lo, hi = (f"{x:+.3f}".replace("-", "−")
                         for x in contrast(starts[1], starts[0]))
        result.append(" | ".join([f"| Single-peptide CG, {label}", *cells,
                                  delta, f"{lo} to {hi} |"]))
    return "\n".join(result)


if __name__ == "__main__":
    DATA.with_name("table_S26_cg_rows.md").write_text(rows() + "\n", encoding="utf-8")
    print(rows())
