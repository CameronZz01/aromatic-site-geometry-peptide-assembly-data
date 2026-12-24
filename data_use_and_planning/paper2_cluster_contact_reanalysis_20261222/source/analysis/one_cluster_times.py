"""When does the largest cluster first hold 95% of the peptides, and when does it keep them?

  python one_cluster_times.py DATA_DIR
Reads largest_cluster_time.tsv (largest cluster in every 1 ns frame of every box). Writes one_cluster_boxes.tsv and
one_cluster_pairs.tsv. First: first frame at 95% or more. Kept: first of 20 successive frames at 95% or more."""
import csv, sys
from pathlib import Path
import numpy as np
D = Path(sys.argv[1]); G = {}
for r in csv.DictReader((D / "largest_cluster_time.tsv").open(), delimiter="\t"): G.setdefault((int(r["peptides"]), r["sequence"], r["change"], r["packing"]), []).append((float(r["time_ns"]), float(r["largest_cluster_pct"])))
G = {k: np.array(sorted(v)) for k, v in G.items()}


def times(g, run=20, level=95 - 1e-9):
    hit = g[:, 1] >= level; first = g[np.argmax(hit), 0] if hit.any() else np.nan; c = np.convolve(hit, np.ones(run, int), "valid") == run; return first, g[np.argmax(c), 0] if c.any() else np.nan


def write(name, rows):
    with (D / name).open("w", newline="") as f: w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


boxes = [dict(peptides=k[0], sequence=k[1], change=k[2], packing=k[3], last_frame_ns=g[-1, 0], first_ns=times(g)[0], kept_ns=times(g)[1]) for k, g in sorted(G.items())]; write("one_cluster_boxes.tsv", boxes)
old = {(int(r["peptides"]), r["sequence"], r["change"], r["packing"]): float(r["from_ns_95pct_20frames"]) for r in csv.DictReader((D / "single_cluster_times.tsv").open(), delimiter="\t")}
for b in boxes: np.testing.assert_equal(b["kept_ns"], old[b["peptides"], b["sequence"], b["change"], b["packing"]])
look = {(b["peptides"], b["sequence"], b["change"], b["packing"]): b for b in boxes}; pairs = []
for (n, q, c, i), b in look.items():
    if c == "unmodified" or (n, q, "unmodified", i) not in look: continue
    a = look[n, q, "unmodified", i]; end = min(a["last_frame_ns"], b["last_frame_ns"])
    def order(k):
        x, y = (np.nan if v[k] > end else v[k] for v in (a, b)); return "not ranked" if np.isnan(x) and np.isnan(y) else "later" if np.isnan(y) or y > x else "earlier" if np.isnan(x) or y < x else "same"
    pairs.append(dict(peptides=n, sequence=q, change=c, packing=i, compared_to_ns=end, first_before=a["first_ns"], first_after=b["first_ns"], first=order("first_ns"), kept_before=a["kept_ns"], kept_after=b["kept_ns"], kept=order("kept_ns"),
                      state="kept" if np.isfinite(b["kept_ns"]) else "reached, not kept" if np.isfinite(b["first_ns"]) else "not reached"))
write("one_cluster_pairs.tsv", pairs)
core = [p for p in pairs if p["change"] in ("aromatic term", "both terms") and p["sequence"] in ("WFD", "KWW", "KFF", "FFK")]; n = lambda k, v, s=core: sum(p[k] == v for p in s)
print(len(core), "pairs | first:", {v: n("first", v) for v in ("later", "earlier", "not ranked")}, "| kept:", {v: n("kept", v) for v in ("later", "earlier", "not ranked")}, "| modified boxes:", {v: n("state", v) for v in ("kept", "reached, not kept", "not reached")})
base = {(p["peptides"], p["sequence"], p["packing"]): (p["first_before"], p["kept_before"]) for p in core}; g = np.array([b - a for a, b in base.values()]); print(len(base), "unmodified boxes, all kept:", np.isfinite(list(base.values())).all(), "gap first to kept: median", np.median(g), "max", g.max())
for c in ("aromatic term", "both terms"): s = [p for p in core if p["change"] == c]; q = [p["kept_after"] - p["first_after"] for p in s if p["state"] == "kept"]; print(c, len(s), {v: n("state", v, s) for v in ("kept", "reached, not kept", "not reached")}, "gap", sorted(q))
for (nn, q) in dict.fromkeys((p["peptides"], p["sequence"]) for p in core): print(nn, q, [(p["change"], p["packing"], p["first_after"], p["kept_after"], p["state"]) for p in core if (p["peptides"], p["sequence"]) == (nn, q)])
