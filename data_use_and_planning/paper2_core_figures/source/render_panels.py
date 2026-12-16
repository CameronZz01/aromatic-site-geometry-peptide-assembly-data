#!/usr/bin/env python3
"""Figure 1 molecular plates from accepted *technical* caches and original PyMOL renders.

Run: python3 -B source/render_panels.py
Environment variable PAPER2_PYMOL can point to the PyMOL executable.
No trajectory decoding, population estimates or scientific-endpoint reclassification.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


WORKER = "paper2_conformer_worker"
FRAME_PS = 160_000.0
PURPLE = "#804799"
GREEN = "#08786b"
INK = "#203347"
MUTED = "#4f6477"


def pymol_worker(directory: Path) -> None:
    from chempy import Atom, Bond
    from chempy.models import Indexed
    from pymol import cmd

    scene = json.loads((directory / "conformers.json").read_text())
    rings = "((resn TRP and name CG+CD1+NE1+CE2+CD2+CE3+CZ3+CH2+CZ2) or (resn PHE and name CG+CD1+CD2+CE1+CE2+CZ))"
    for name, data in scene["arms"].items():
        cmd.reinitialize()
        for target, rgb in (("wfd", (0.50, 0.28, 0.60)), ("wfd_pale", (0.79, 0.72, 0.86))):
            cmd.set_color(target, rgb)
        cmd.bg_color("white")
        for key, val in (
            ("ray_opaque_background", 1), ("antialias", 2), ("orthoscopic", 1),
            ("ray_trace_mode", 1), ("ray_trace_gain", 0.08), ("specular", 0.15),
            ("ambient", 0.45), ("stick_radius", 0.17), ("ray_shadows", 0),
            ("depth_cue", 0), ("valence", 0), ("dash_radius", 0.09),
            ("dash_gap", 0.32), ("dash_length", 0.48),
        ):
            cmd.set(key, val)
        model = Indexed()
        for entry in data["atoms"]:
            a = Atom()
            a.coord, a.name, a.symbol = entry["xyz"], entry["name"], entry["element"]
            a.chain, a.resn, a.resi = "A", entry["residue"], str(entry["index"])
            a.hetatm = False
            model.atom.append(a)
        for i, j in scene["bonds"]:
            b = Bond()
            b.index, b.order = [i, j], 1
            model.bond.append(b)
        cmd.load_model(model, "pep")
        loaded = cmd.get_model("pep")
        atom_id = {(int(a["index"]), a["name"]): i for i, a in enumerate(data["atoms"])}
        order = [atom_id[(int(a.resi), a.name)] for a in loaded.atom]
        expected_bonds = {tuple(sorted(b)) for b in scene["bonds"]}
        got = {tuple(sorted(order[i] for i in b.index)) for b in loaded.bond}
        if sorted(order) != list(range(len(data["atoms"]))) or got != expected_bonds:
            raise RuntimeError(f"PyMOL changed the topology-bond list: new {got - expected_bonds}, missing {expected_bonds - got}")
        cmd.hide("everything", "pep")
        cmd.show("sticks", "pep")
        cmd.color("wfd_pale", "pep")
        cmd.color("wfd", "pep and " + rings)
        cmd.color("red", "pep and elem O")
        cmd.color("blue", "pep and elem N")
        cmd.set_bond("stick_radius", 0.27, "pep and " + rings, "pep and " + rings)
        for k, coord in enumerate(data["ring_centers"]):
            obj = f"rc{k}"
            cmd.pseudoatom(obj, pos=coord)
            cmd.hide("everything", obj)
            cmd.show("spheres", obj)
            cmd.set("sphere_scale", 0.20, obj)
            cmd.color("wfd", obj)
        cmd.distance("coordinate", "rc0", "rc1", reset=1)
        cmd.hide("labels", "coordinate")
        cmd.color("grey30", "coordinate")
        for point in scene["common_zoom_corners"]:
            cmd.pseudoatom("common_reference", pos=point)
        cmd.reset()
        cmd.zoom("common_reference", buffer=1.5, complete=1)
        cmd.hide("everything", "common_reference")
        cmd.png(str(directory / f"{name}.png"), width=1140, height=820, dpi=300, ray=1)
        print("Shared-camera render:", name)


if WORKER in sys.argv:
    pymol_worker(Path(sys.argv[-1]))
elif __name__ == "__main__":
    import itertools
    import numpy as np
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from PIL import Image

    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "paper2-structure"})
    FIG = Path(__file__).resolve().parents[1]
    PROJECT = FIG.parents[1]
    DERIVED = PROJECT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
    CACHE = DERIVED / "GEOMETRIC_OPPORTUNITY_20261124/adequacy"
    RENDER = DERIVED / "CI_RENDER_20261125"
    CATALOG_SHA = "e0e28f6624e2107cfbcea8ae2a0d9106896310a2999439bb8f28c1e520662746"
    FAR = "ciaa__X24Y08__AA_F__FAR__A__p1"
    NEAR = "ciaa__X24Y08__AA_F__NEAR__A__p1"
    ITP = DERIVED / f"CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/{NEAR}/peptide_WFD.itp"
    ITP_SHA = "defe4d1a6fbd31816a6ca46c19bad6f6d848ae1fd0f97ded25b4756e62ce9c7c"
    PAIRS = (
        {
            "stem": "AAF_separated_pair_WDF_strict_dual",
            "class_masks": (3, 12),
            "expected_exact_mask": 12,
            "meta_sha256": "5691f5add7439bf973d1a3b4584ca92fbae2b7615dcf4c3525a450e471c949a1",
            "png_sha256": "f38d4ea9c0cfd54e9cee90f58077e5053439305274a60b885ec6b8b0731e78fb",
        },
        {
            "stem": "AAF_separated_pair_both_two_site",
            "class_masks": (6, 9, 7, 11, 13, 14, 15),
            "expected_exact_mask": 14,
            "meta_sha256": "a946529ecfb288139f79ac5ab4288dc4b32d812902842e0f279aca392b2f944e",
            "png_sha256": "57a993547640b39713beda7ea90c9d334829848ad2990de4b9617b0ca21e139f",
        },
    )

    def require_sha(path: Path, expected: str) -> Path:
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Unexpected input SHA256: {path}\n{actual}\n{expected}")
        return path

    def load_array(run: str, catalog: dict):
        row, = (r for r in catalog["source_manifests"] if r["run_id"] == run)
        path = CACHE / row["path"]
        meta = json.loads(require_sha(path, row["sha256"]).read_text())
        if (
            meta["source_run_id"] != run or meta["status"] != "TECHNICAL_ONLY"
            or meta["checks"]["replay"]["status"] != "PASS"
        ):
            raise ValueError(f"Coordinates not accepted as technical replay: {run}")
        with np.load(require_sha(path.parent / meta["arrays_file"], meta["arrays_sha256"]), allow_pickle=False) as z:
            frame = int(np.argmin(np.abs(z["time_ps"] - 154_500.0)))
            if z["time_ps"][frame] != FRAME_PS:
                raise ValueError(f"Unexpected frame in {run}")
            if list(z["species"]) != ["WFD"] * 24 + ["WDF"] * 8:
                raise ValueError(f"Unexpected molecule order in {run}")
            frame_keys = ("whole_heavy_nm", "ring_centers_nm", "original_contact_masks")
            molecule_keys = ("heavy_elements", "heavy_atom_names", "heavy_atom_residues")
            a = {k: z[k][frame] for k in frame_keys} | {k: z[k] for k in molecule_keys}
        return a, {"run": run, "coordinate_sha256": meta["arrays_sha256"], "manifest_sha256": row["sha256"]}

    def profile(topology: Path, residues, names):
        heavy = {}
        bonds = []
        section = None
        for line in require_sha(topology, ITP_SHA).read_text().splitlines():
            line = line.split(";", 1)[0].strip()
            if line.startswith("["):
                section = line.strip("[] ").strip()
            elif line and not line.startswith("#") and section == "atoms":
                col = line.split()
                if float(col[7]) > 3:
                    heavy[int(col[0])] = (int(col[2]), col[4])
            elif line and not line.startswith("#") and section == "bonds":
                i, j = map(int, line.split()[:2])
                if i in heavy and j in heavy:
                    bonds.append((i, j))
        if list(heavy.values()) != list(zip(residues, names, strict=True)) or len(heavy) != 34:
            raise ValueError("Topology and accepted cache differ on heavy-atom order")
        zero_based = {key: k for k, key in enumerate(heavy)}
        return [(zero_based[i], zero_based[j]) for i, j in bonds]

    def verify_pair(pair: dict, arrays):
        stem = pair["stem"]
        meta = json.loads(require_sha(RENDER / "scenes" / f"{stem}.json", pair["meta_sha256"]).read_text())
        png = require_sha(RENDER / "png" / f"{stem}.png", pair["png_sha256"])
        masks = arrays["original_contact_masks"]
        i, j = next(
            (i, j) for i in range(24) for j in range(24, 32)
            if int(masks[i, j]) in pair["class_masks"]
        )
        edges = [list((a, b)) for a, b in itertools.product((0, 1), repeat=2) if int(masks[i, j]) & (1 << (2 * a + b))]
        if (
            meta["run"], meta["time_ns"], meta["WFD_molecule"], meta["WDF_molecule"],
            meta["registered_mask"], meta["edges_WFDsite_WDFsite"]
        ) != (FAR, FRAME_PS / 1000, i + 1, j + 1, pair["expected_exact_mask"], edges):
            raise ValueError(f"First-in-class pair mismatch: {stem}")
        return png, meta | {"scene_sha256": pair["meta_sha256"], "rendered_png_sha256": pair["png_sha256"]}

    def normalized(v):
        return v / np.linalg.norm(v)

    def orient_to_trp(x, rings, index):
        n, ca, c = [x[index[k]] for k in ("N", "CA", "C")]
        a = normalized(c - ca)
        b = normalized(n - ca - ((n - ca) @ a) * a)
        basis = np.column_stack([a, b, np.cross(a, b)])
        return (x - ca) @ basis, (rings - ca) @ basis

    def compose(out_dir: Path, directory: Path, far_img, near_img, pair_data, context):
        fig = plt.figure(figsize=(7.35, 5.38), facecolor="white")
        fig.text(0.044, 0.975, "WFD ring-distance intervention and contact layouts",
                 fontsize=13, fontweight="bold", va="top", color=INK)
        fig.text(0.044, 0.925, "AA-F  ·  24 WFD + 8 WDF  ·  start A/p1  ·  saved coordinates at 160 ns",
                 fontsize=8.3, va="top", color=MUTED)

        def label(x, y, code, text, detail, detail_color=MUTED):
            fig.text(x, y, f"({code})", fontsize=10.2, color=INK, fontweight="bold")
            fig.text(x + 0.045, y, text, fontsize=10.2, color=INK, fontweight="bold")
            fig.text(x + 0.045, y - 0.04, detail, fontsize=8.1, color=detail_color)

        def img(path, x, y, width, height, crop=None):
            ax = fig.add_axes((x, y, width, height))
            with Image.open(path) as picture:
                if crop is not None:
                    picture = picture.crop(crop)
                ax.imshow(np.asarray(picture.convert("RGB")), interpolation="antialiased")
            ax.set_axis_off()

        # One crop (and thus one pixel-to-length scale) for both conformer exports.
        bounds = []
        for path in (far_img, near_img):
            with Image.open(path) as file:
                rgb = np.asarray(file.convert("RGB"))
                ii, jj = np.where(rgb.min(axis=2) < 235)
                bounds.append((jj.min(), ii.min(), jj.max(), ii.max()))
                w, h = file.size
        common_crop = (
            max(0, min(b[0] for b in bounds) - 32), max(0, min(b[1] for b in bounds) - 32),
            min(w, max(b[2] for b in bounds) + 33), min(h, max(b[3] for b in bounds) + 33),
        )
        fig.add_artist(plt.Line2D((0.045, 0.949), (0.512, 0.512), color="#d6dfe7", linewidth=0.7))
        for x, code, arm, file in ((0.048, "c", "separated", far_img), (0.521, "d", "near", near_img)):
            row = context["conformers"][arm]
            text = "Separated bias" if arm == "separated" else "Near bias"
            label(x, 0.857, code, text, f"WFD molecule {row['molecule_number']}  ·  r$_{{cc}}$ = {row['ring_center_distance_nm']:.3f} nm", PURPLE)
            img(file, x + 0.018, 0.556, 0.417, 0.260, common_crop)
        fig.text(0.058, 0.525, "r$_{cc}$: intrapeptide W1–F2 ring-center distance; only WFD carries this bias.",
                 fontsize=7.8, color=MUTED)

        for x, code, title, (file, row) in zip(
            (0.048, 0.521), ("e", "f"), ("WDF strict dual · 2 edges", "Both use two sites · 3 edges"), pair_data, strict=True
        ):
            label(x, 0.475, code, title, f"WFD {row['WFD_molecule']} / WDF {row['WDF_molecule']}  ·  same separated-arm frame")
            # Same deterministic crop for the two original 1100 x 1100 pair renders.
            img(file, x - 0.005, 0.15, 0.449, 0.260, (42, 290, 1044, 818))
            e = row["edges_WFDsite_WDFsite"]
            e_names = [f"{('W1', 'F2')[i]}–{('W1', 'F3')[j]}" for i, j in e]
            fig.text(x + 0.012, 0.143, "Registered edges: " + ", ".join(e_names), fontsize=7.9, color=INK)
        fig.text(0.058, 0.093, "WFD", fontsize=8.3, color=PURPLE, fontweight="bold")
        fig.text(0.134, 0.093, "WDF", fontsize=8.3, color=GREEN, fontweight="bold")
        fig.text(0.212, 0.093, "Each dashed line in (e,f) denotes one contact edge between aromatic sites.",
                 fontsize=7.8, color=MUTED)
        fig.text(0.058, 0.058, "Dashes are drawn between ring centers for display; the contact threshold applies to mapped beads.",
                 fontsize=7.8, color=MUTED)
        fig.text(0.058, 0.023, "Conformers are from different runs; the two layouts are different pairs, not a transition.",
                 fontsize=7.8, color=MUTED)
        fig.savefig(directory / "05_molecular_plate.svg", metadata={"Date": None})
        fig.savefig(directory / "05_molecular_plate.png", dpi=300)
        plt.close(fig)
        for ext in ("svg", "png"):
            source = directory / f"05_molecular_plate.{ext}"
            if source.stat().st_size < 10_000:
                raise RuntimeError(f"Unsuccessful figure assembly: {source.name}")
            source.replace(out_dir / source.name)

    def main():
        catalog = json.loads(require_sha(CACHE / "COORDINATE_SOURCES.json", CATALOG_SHA).read_text())
        payload = {}
        bindings = {}
        for arm, run in (("separated", FAR), ("near", NEAR)):
            payload[arm], bindings[arm] = load_array(run, catalog)
        pair_data = [verify_pair(entry, payload["separated"]) for entry in PAIRS]

        # Technical selection fixed before viewing any conformer: first common WFD
        # molecule index in the prescribed distance bands at the registered 160 ns frame.
        ring_d = {arm: np.linalg.norm(z["ring_centers_nm"][:, 1] - z["ring_centers_nm"][:, 0], axis=1) for arm, z in payload.items()}
        m = next(i for i in range(24) if ring_d["near"][i] <= 0.60 and 0.70 <= ring_d["separated"][i] <= 0.95)
        ref = payload["separated"]
        n_atoms = len(ref["heavy_atom_names"][m])
        for k in ("heavy_atom_names", "heavy_atom_residues", "heavy_elements"):
            np.testing.assert_array_equal(ref[k][m], payload["near"][k][m])
        names, res, elem = (ref[k][m] for k in ("heavy_atom_names", "heavy_atom_residues", "heavy_elements"))
        bonds = profile(ITP, res, names)
        index = {names[i]: i for i in range(n_atoms) if res[i] == 1}
        aligned = {
            arm: orient_to_trp(z["whole_heavy_nm"][m], z["ring_centers_nm"][m], index)
            for arm, z in payload.items()
        }
        # One shared orthographic camera: both ring-center vectors lie in the
        # viewing plane, so neither drawn ring-center span is foreshortened.
        e = normalized(aligned["separated"][1][1] - aligned["separated"][1][0])
        n = normalized(np.cross(e, aligned["near"][1][1] - aligned["near"][1][0]))
        cam = np.column_stack([e, np.cross(n, e), n])
        combined = []
        scene = {"arms": {}, "bonds": bonds}
        for arm, (coords, rings) in aligned.items():
            coord_ang, ring_ang = (coords @ cam) * 10, (rings @ cam) * 10
            np.testing.assert_allclose(np.linalg.norm(ring_ang[1, :2] - ring_ang[0, :2]) / 10, ring_d[arm][m], atol=1e-12)
            combined.extend(coord_ang)
            scene["arms"][arm] = {
                "atoms": [
                    {"xyz": c.tolist(), "name": str(name), "element": str(el), "index": int(i), "residue": ("TRP", "PHE", "ASP")[i - 1]}
                    for c, name, el, i in zip(coord_ang, names, elem, res, strict=True)
                ],
                "ring_centers": ring_ang.tolist(),
            }
        lower, upper = np.min(combined, axis=0), np.max(combined, axis=0)
        scene["common_zoom_corners"] = [list(p) for p in itertools.product(*zip(lower.tolist(), upper.tolist()))]
        context = {
            "evidence_class": "TECHNICAL_ONLY; single-frame illustration, no population estimate",
            "frame_time_ps": FRAME_PS, "model": "AA-F", "start": "A/p1",
            "composition": "24 WFD + 8 WDF", "cache_catalog_sha256": CATALOG_SHA,
            "conformer_selection": "Lowest common WFD index in the near (<=0.60 nm) and separated (0.70–0.95 nm) bands at 160 ns.",
            "conformer_camera": "N-terminal N,C-alpha,C registration; common orthographic camera and zoom. Both d vectors lie in image plane.",
            "conformer_topology": {"file": str(ITP.relative_to(PROJECT)), "sha256": ITP_SHA, "heavy_atoms": n_atoms, "heavy_bonds": len(bonds)},
            "conformers": {
                arm: bindings[arm] | {"molecule_number": m + 1, "ring_center_distance_nm": float(ring_d[arm][m])}
                for arm in ("separated", "near")
            },
            "pair_selection": "Original CI_RENDER_20261125 first pair by molecule index for each registered class; both in the same separated-arm frame.",
            "definition_edges": "Any mapped SC bead pair <= 0.60 nm with minimum image; render connector between ring centers for legibility.",
            "pairs": [meta for _, meta in pair_data],
        }
        out_dir = FIG / "build"
        cmd = (os.environ.get("PAPER2_PYMOL") or "/Applications/PyMOL.app/Contents/MacOS/PyMOL")
        with TemporaryDirectory(prefix=".molecular-plate-", dir=out_dir) as td:
            directory = Path(td)
            (directory / "conformers.json").write_text(json.dumps(scene) + "\n")
            proc = subprocess.run([cmd, "-cq", str(Path(__file__).resolve()), "--", WORKER, td], text=True, capture_output=True)
            if proc.returncode or not all((directory / f"{a}.png").exists() for a in ("separated", "near")):
                raise RuntimeError(f"PyMOL failed:\n{proc.stdout}\n{proc.stderr}")
            compose(out_dir, directory, directory / "separated.png", directory / "near.png", pair_data, context)
            source = directory / "05_molecular_plate.json"
            source.write_text(json.dumps(context, indent=2, ensure_ascii=False) + "\n")
            source.replace(out_dir / source.name)
        print("Verified both registered masks, source hashes, and same-scale conformers.")

    main()
