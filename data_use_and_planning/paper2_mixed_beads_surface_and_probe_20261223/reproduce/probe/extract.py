"""Take the 30 probe frames of each of the 24 runs from the public 1-ns grid trajectories.

python3 -B extract.py FOLDER OUTPUT    FOLDER holds the unpacked archives cg_reduced__cg_distance_and_orientation__part13_*.tar
"""
from pathlib import Path
import csv, hashlib, sys
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

HERE = Path(__file__).resolve().parent


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def extract(folder, target):
    archived = {r["path_in_archive"]: r for r in table(HERE.parents[3] / "docs/RUNS.tsv")}
    # box lengths as in the original trajectories; the grid files round some of them in the last digit
    boxes = {(r["arm"], int(r["ps"])): [r["x_nm"], r["y_nm"], r["z_nm"]] for r in table(HERE / "boxes.tsv")}
    jobs = table(HERE / "runs.tsv")
    assert len(jobs) == 24 and len(boxes) == 720 and not target.exists()
    target.mkdir()
    ps = np.arange(50500, 340501, 10000)
    for job in jobs:
        run, arm = job["run_id"], job["run_id"][4:]
        row = archived["cg_distance_and_orientation/" + run]
        path = folder / row["path_in_archive"] / row["main_trajectory_file"]
        with path.open("rb") as h:
            assert hashlib.file_digest(h, "sha256").hexdigest() == row["main_trajectory_sha256"], path
        with XTCFile(str(path)) as traj:
            frames = {round(f.time): (f.x.copy(), f.box.copy()) for f in traj}
        xyz = np.array([frames[t][0] for t in ps])
        box = np.array([np.diag(np.array(boxes[arm, t], dtype=np.float32)) for t in ps])
        assert xyz.shape == (30, 7200, 3) and xyz.dtype == np.float32
        assert np.abs(box - np.array([frames[t][1] for t in ps])).max() < 3e-6
        np.savez_compressed(target / (arm + ".npz"), xyz=xyz, box=box, ps=ps)
        print("extracted", arm, flush=True)


if __name__ == "__main__":
    assert __debug__
    extract(*map(Path, sys.argv[1:]))
