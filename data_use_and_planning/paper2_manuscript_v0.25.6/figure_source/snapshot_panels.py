#!/usr/bin/env python3
"""Render the six coarse-grained snapshots of Figure 6d once and keep them as panel images."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PANELS = HERE / "panels"
SCENES = PANELS / "scenes_fig6d"
SRC = HERE.parents[1] / "paper2_core_figures" / "source"
sys.path.insert(0, str(SRC))
sys.path.insert(0, str(HERE))

import numpy as np

LARGEST_RGB = {"A": (0.20, 0.34, 0.50), "H": (0xa2 / 255, 0x3b / 255, 0x72 / 255), "OFF": (0x8a / 255, 0x6d / 255, 0.0)}
SIZE = 1500


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    import system_and_formation as sf
    import formation as fm
    import display_scenes as ds
    manifest_path = sf.MORPHO / "MANIFEST.json"
    assert sf.sha(manifest_path) == "41b0a13ead558da8b2303dcb1327a03cc23916468e84419f0941077268735fe6"
    manifest = json.loads(manifest_path.read_text())
    for name in ("scripts/mdframes.py", "scripts/build_scenes.py", "VALIDATION.json"):
        assert sf.sha(sf.MORPHO / name) == manifest["files_sha256"][name], name
    validation = json.loads((sf.MORPHO / "VALIDATION.json").read_text())
    assert validation["summary"]["frames_not_equal"] == 0
    t, series, _, _ = fm.load_curves()
    ind = int(np.where(t == sf.TIME_PS / 1000)[0].item())
    jobs, verified = [], []
    for seq, runs in sf.RUNS.items():
        for arm, run in zip(sf.ARMS, runs):
            match = [ln for ln in validation["frames"] if ln["run"] == run and ln["time_ps"] == sf.TIME_PS]
            assert len(match) == 1 and match[0]["equal"] and match[0]["site_masks_equal"]
            row = ds.build(sf.MORPHO, run, sf.TIME_PS, sf.SCENE_DIGESTS[run], SCENES)
            lcc = float(series[seq][arm][1, ind])
            assert lcc == match[0]["lcc_registered"] == match[0]["lcc_mine"]
            assert abs(600 * lcc - row["n_largest"]) < 1e-9
            jobs.append(dict(pdb=str(SCENES / row["display_pdb"]), png=str(PANELS / f"cg_{seq}_{arm}.png"),
                             rgb=LARGEST_RGB[arm], size=SIZE, margin=1.5, outline=1))
            verified.append(dict(run=run, arm=arm, seq=seq, n=row["n_largest"], scene_pdb_sha256=row["source_scene_sha256"],
                                 display_pdb="scenes_fig6d/" + row["display_pdb"], display_pdb_sha256=row["display_pdb_sha256"],
                                 components_of_two_or_more=row["components"], largest_component_spans=bool(row["spanning_ranks"]),
                                 box_nm=round(row["box_nm"][0], 3), origin_shift_fraction=row["origin_shift_fraction"],
                                 beads_outside_frame=row["beads_outside_frame"], beads=row["beads"],
                                 links_cut_by_frame=row["links_cut_by_frame"]))
    assert sf.PYMOL.is_file(), "PyMOL launcher unavailable"
    renderer = HERE / "render_fig6d.py"
    job_file = PANELS / "cg_jobs.json"
    job_file.write_text(json.dumps(jobs))
    for job in jobs:
        Path(job["png"]).unlink(missing_ok=True)
    subprocess.run([str(sf.PYMOL), "-cq", str(renderer), "--", str(job_file)], capture_output=True, text=True,
                   timeout=1800, check=True, cwd=str(HERE))
    job_file.unlink()
    for job, row in zip(jobs, verified):
        png = Path(job["png"])
        assert png.is_file() and png.stat().st_size > 10_000
        row["png"] = png.name
        row["png_sha256"] = hashlib.sha256(png.read_bytes()).hexdigest()
    (PANELS / "figure6_snapshots.json").write_text(json.dumps(dict(
        evidence_class="TECHNICAL_ONLY; single-frame illustration, no population estimate",
        time_ns=sf.TIME_PS / 1000, start_index=2, renderer="render_fig6d.py (PyMOL, ray traced)", renderer_sha256=sha(renderer),
        display_scenes_sha256=sha(HERE / "display_scenes.py"), manifest_sha256=sf.sha(manifest_path),
        picture="largest component in the colour of its arm, all other peptides grey (shades alternate between components); "
                "components that do not span the box are drawn whole; box origin translated periodically; one camera, one scale",
        scenes=verified), indent=2, ensure_ascii=False) + "\n")
    print(json.dumps([(r["seq"], r["arm"], r["n"], r["components_of_two_or_more"], r["largest_component_spans"]) for r in verified]))


if __name__ == "__main__":
    main()
