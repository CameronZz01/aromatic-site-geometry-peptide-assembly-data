#!/usr/bin/env python3
"""Render frozen C directions and D1 same-target errors, without trajectory reads.

Outputs: build/03_transfer.svg (live text) and build/03_transfer.png.
Scientific contract:
  A/B: all 24 natural-mixture primary-window observations, separate compositions;
       original configuration and joint-rule labels, never a pooled vote.
  C/D: saved D1 RMSE against the SAME support-restricted observation per group;
       primary and shifted windows remain separate. Six starts, no new intervals.
  P2 emphasis/scoring is post hoc. P3 uses realized intervention contact populations;
       neither panel is a claim of an end-to-end pre-production forecast.
  D2 is not plotted: its composition constants use a different target population.

The custom strip/dodged-dot grammar preserves raw starts and avoids implying
paired comparisons between configurations or between natural compositions.
Only canonical JSON outputs are loaded. Arithmetic below validates saved values.
"""

from pathlib import Path
import hashlib
import json
import math
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
DERIVED = PROJECT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
BUILD = HERE.parent / "build"
C_PATH = DERIVED / "PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json"
D1_PATH = DERIVED / "STATE_TRANSFER_20261124/RUN_D1_20261124/PREDICTOR_TABLE.json"
C_SHA = "da173bb015b3faa5e61cd8459e73a4fd1d837b22bf58ae154b542f13d01aacc1"
D1_SHA = "d58094d7ff05b99ab49ca0191291ce50026de56b4bb9e51884d4f62e20751396"
COLORS = {"AA-C": "#0072B2", "AA-F": "#D55E00"}
CONFIGS = ("AA-C", "AA-F")
GROUPS = (("AA-C", "near"), ("AA-C", "far"), ("AA-F", "near"), ("AA-F", "far"))
METHODS = (
    ("six_parent_mean", "Six-parent constant", "o", -0.18),
    ("layer_mean", "Designed-range mean", "s", 0.0),
    ("registered", "Registered fine-cell", "D", 0.18),
)


def load_pinned(path, expected):
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == expected, f"Source changed: {path.name}"
    return json.loads(raw)


def close(a, b):
    assert math.isclose(a, b, rel_tol=0, abs_tol=1e-12), (a, b)


def validate(c, d1):
    assert c["species"] == {"X": "WFD", "Y": "WDF"}
    assert (len(c["runs"]), len(c["units"]), len(c["configurations"]), len(c["joint_tables"])) == (24, 16, 8, 4)
    runmap = {r["run_id"]: r for r in c["runs"]}
    units = {}
    checked_values = 0
    for u in c["units"]:
        key = (u["configuration"], u["composition"], u["batch"], u["window"])
        assert key not in units
        units[key] = u
        assert len(u["runs"]) == len(u["values"]) == 3
        assert u["missing_runs"] == [] and u["run_status"] == ["REPORTABLE"] * 3
        for rid, value in zip(u["runs"], u["values"]):
            assert rid.endswith(tuple(f"__{u['batch']}__p{i}" for i in (1, 2, 3)))
            record = runmap[rid]["windows"][u["window"]]
            close(value, record["delta_prime"])
            close(value, record["q"]["X>Y"]["PARTNER2"] - record["q"]["X>Y"]["FOCAL2"])
            checked_values += 1
    joints = {(j["composition"], j["window"]): j for j in c["joint_tables"]}
    rich_x = joints[("X24Y08", "main")]
    rich_y = joints[("X08Y24", "main")]
    assert (rich_x["AA_C"], rich_x["AA_F"], rich_x["row"]) == ("NEGATIVE", "POSITIVE", "BOTH_DIRECTIONAL")
    assert rich_x["rules_compatible_with_both"] == [3]
    assert (rich_y["AA_C"], rich_y["AA_F"], rich_y["row"]) == ("NOT_DIRECTIONAL", "POSITIVE", "ONE_DIRECTIONAL")
    assert rich_y["rules_compatible_with_that_configuration"] == [1, 3]
    assert d1["starts"] == [f"{batch}__p{i}" for batch in ("A", "B") for i in (1, 2, 3)]
    assert d1["error_convention"] == "observed minus predicted"
    checked_rmse = 0
    for window in ("main", "main_shift300"):
        for config, arm in GROUPS:
            g = d1["windows"][window]["groups"][config][arm]
            assert len(g["run_ids"]) == len(g["target"]["on_support"]["values"]) == len(g["coverage"]) == 6
            assert all(0 < v <= 1 for v in g["coverage"])
            for key, _, _, _ in METHODS:
                errors = g["errors"]["on_support"][key]
                predictions = g["predictors"][key]["values"]
                assert len(errors["values"]) == len(predictions) == 6
                for obs, pred, err in zip(g["target"]["on_support"]["values"], predictions, errors["values"]):
                    close(obs - pred, err)
                close(math.sqrt(sum(v*v for v in errors["values"]) / 6), errors["rmse"])
                checked_rmse += 1
    return units, joints, {"C_run_window_values": checked_values, "D1_saved_RMSE": checked_rmse}


def style_axis(ax):
    ax.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#555555")
        ax.spines[spine].set_linewidth(0.7)
    ax.tick_params(axis="both", labelsize=8, width=0.6, length=3)
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.55, zorder=0)
    ax.set_axisbelow(True)


def plot_natural(ax, composition, units, joints, letter):
    style_axis(ax)
    j = joints[(composition, "main")]
    labels = {"NEGATIVE": "negative", "POSITIVE": "positive", "NOT_DIRECTIONAL": "unresolved"}
    for x, config in enumerate(CONFIGS):
        for batch, marker, center in (("A", "o", -0.105), ("B", "^", 0.105)):
            u = units[(config.replace("-", "_"), composition, batch, "main")]
            for packing, value in enumerate(u["values"]):
                jitter = (packing - 1) * 0.052
                ax.scatter(x + center + jitter, value, s=32, marker=marker,
                           facecolors=COLORS[config], edgecolors="white", linewidths=0.55, zorder=3)
    ax.axhline(0, color="#777777", linewidth=0.85, zorder=1)
    ax.set_xlim(-0.48, 1.48)
    ax.set_ylim(-0.15, 0.115)
    ax.set_yticks([-0.15, -0.10, -0.05, 0, 0.05, 0.10])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xticks([0, 1], [f"{config}\n{labels[j[config.replace('-', '_')]]}" for config in CONFIGS])
    for label, config in zip(ax.get_xticklabels(), CONFIGS):
        label.set_color(COLORS[config])
    title = "24 WFD + 8 WDF" if composition == "X24Y08" else "8 WFD + 24 WDF"
    ax.set_title(title, loc="left", fontsize=9, pad=9)
    ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)
    joint_text = "Compatible with both: rule 3" if composition == "X24Y08" else "Compatible with AA-F: rules 1 and 3"
    ax.text(0.5, -0.36, joint_text, transform=ax.transAxes, ha="center", fontsize=8)


def plot_rmse(ax, window, d1, letter):
    style_axis(ax)
    for x, (config, arm) in enumerate(GROUPS):
        g = d1["windows"][window]["groups"][config][arm]
        for key, _, marker, offset in METHODS:
            rmse = g["errors"]["on_support"][key]["rmse"]
            ax.scatter(x + offset, rmse, s=32, marker=marker,
                       facecolors="white" if key == "six_parent_mean" else COLORS[config],
                       edgecolors=COLORS[config], linewidths=1.1, zorder=3)
    ax.set_xlim(-0.48, 3.48)
    ax.set_ylim(0, 0.16)
    ax.set_yticks([0, 0.04, 0.08, 0.12, 0.16])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xticks(range(4), [f"{config}\n{'near' if arm == 'near' else 'separated'}" for config, arm in GROUPS])
    for label, (config, _) in zip(ax.get_xticklabels(), GROUPS):
        label.set_color(COLORS[config])
    title = "Primary samples: 10–299 ns" if window == "main" else "Shifted samples: 310–599 ns"
    ax.set_title(title, loc="left", fontsize=9, pad=9)
    ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)


def main():
    c, d1 = load_pinned(C_PATH, C_SHA), load_pinned(D1_PATH, D1_SHA)
    units, joints, checks = validate(c, d1)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8,
        "svg.fonttype": "none", "svg.hashsalt": "paper2-transfer-v1",
        "axes.unicode_minus": True, "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(7.2, 6.5))
    a = fig.add_axes([0.11, 0.65, 0.365, 0.23])
    b = fig.add_axes([0.61, 0.65, 0.365, 0.23])
    cc = fig.add_axes([0.11, 0.20, 0.365, 0.23])
    d = fig.add_axes([0.61, 0.20, 0.365, 0.23])
    plot_natural(a, "X24Y08", units, joints, "a")
    plot_natural(b, "X08Y24", units, joints, "b")
    a.set_ylabel("Δ′ = q(WDF dual) − q(WFD dual)", fontsize=8.5, labelpad=7)
    plot_rmse(cc, "main", d1, "c")
    plot_rmse(d, "main_shift300", d1, "d")
    cc.set_ylabel("Same-target RMSE", fontsize=8.5, labelpad=7)
    fig.text(0.11, 0.970, "Natural mixtures: primary samples (10–299 ns)", fontsize=10, fontweight="bold")
    fig.legend(handles=[Line2D([], [], linestyle="none", marker=m, color="#444444", markersize=5,
                               label=f"Batch {batch} (three packings)") for batch, m in (("A", "o"), ("B", "^"))],
               loc="upper left", bbox_to_anchor=(0.105, 0.954), ncol=2, frameon=False, fontsize=8,
               handletextpad=0.5, columnspacing=2.0)
    fig.text(0.11, 0.515, "Imposed response: state information and its time-window boundary", fontsize=10, fontweight="bold")
    fig.legend(handles=[Line2D([], [], linestyle="none", marker=m, markeredgecolor="#444444",
                               markerfacecolor="white" if key == "six_parent_mean" else "#444444",
                               markersize=5, label=name) for key, name, m, _ in METHODS],
               loc="upper left", bbox_to_anchor=(0.105, 0.502), ncol=3, frameon=False, fontsize=7.8,
               handletextpad=0.4, columnspacing=1.4)
    fig.text(0.11, 0.102, "RMSE uses the same support-restricted observation within each group; six starts, no new test labels.", fontsize=7.5)
    fig.text(0.11, 0.078, "Shifted AA-C separated-arm support: 81.1–88.3%. Windows are not independent repeats.", fontsize=7.5)
    fig.text(0.11, 0.054, "Rule 1: arrangement; rule 3: pure-system two-site use. Unresolved is neither support nor rejection.", fontsize=7.5)
    BUILD.mkdir(parents=True, exist_ok=True)
    metadata = {"Title": "Natural direction and same-target intervention prediction",
                "Description": f"Frozen C SHA256 {C_SHA}; D1 SHA256 {D1_SHA}. Data paths and field assertions are in transfer.py.",
                "Creator": "transfer.py", "Date": None}
    svg = BUILD / "03_transfer.svg"
    png = BUILD / "03_transfer.png"
    fig.savefig(svg, metadata=metadata)
    fig.savefig(png, dpi=300, metadata={"Title": metadata["Title"], "Description": metadata["Description"]})
    plt.close(fig)
    root = ET.parse(svg).getroot()
    ns = {"s": "http://www.w3.org/2000/svg"}
    live_texts = root.findall(".//s:text", ns)
    assert len(live_texts) >= 35 and not root.findall(".//s:image", ns)
    assert any("unresolved" in "".join(node.itertext()) for node in live_texts)
    print(json.dumps({"status": "PASS", "checks": checks, "C_primary_points": 24,
                      "D1_RMSE_points": 24, "live_svg_texts": len(live_texts),
                      "embedded_raster_images": 0, "outputs": [str(svg), str(png)]}, indent=2))


if __name__ == "__main__":
    main()
