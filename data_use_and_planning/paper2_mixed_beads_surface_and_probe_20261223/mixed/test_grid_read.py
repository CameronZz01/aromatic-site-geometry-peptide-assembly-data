"""Offline tests, using only synthetic objects and one historical diagonal.

python3 -B test_grid_read.py --reference
No production snapshot, new trajectory or accepted output is read or written.
"""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import grid_read as grid
from grid_read import rd, np, require


def rejects(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("invalid input was accepted")


def guards():
    arm = rd.names[0]
    meta = dict(arm=arm, source_sha256="a" * 64, source_size=10**9,
                grid_sha256="b" * 64, nframes=17501, ngrid=350,
                n_atoms=rd.jobs[arm]["job"]["n"], full_finite=True)
    md = dict(endpoint=dict(files={"md.xtc": meta["source_sha256"]}),
              outputs={"md.xtc": {"B": meta["source_size"]}})
    def check(receipt):
        grid.check_metadata(arm, receipt, md, meta["grid_sha256"])
    check(meta)
    wrong = dict(arm=rd.names[1], source_sha256="0" * 64, grid_sha256="a" * 64,
                 source_size=999, nframes=350, ngrid=349, n_atoms=7200, full_finite=1)
    for k, v in wrong.items():
        rejects(lambda: check({**meta, k: v}))
    rejects(lambda: check({}))
    risk = np.array([[5.5, .05, .2, 1, 11.]])
    con = np.array([[5.5, .05, .2, 11.]])
    t = np.ones((1, 50))
    a = (None, risk, con, t, None, None)
    b = (None, risk, con, t / 2, None, None)
    with patch.object(rd.r2, "one", side_effect=[a, b]):
        ev, ch = grid.event_tables(np.zeros((350, 600)), [np.empty((0, 2))] * 350)
    require(ch["status"] == "REVIEW" and ch["contact_same"] and not ch["together20_same"]
            and ev[0]["kept_pct"] == 100 and ch["via6_kept_pct"] == 50, ch)
    print("PASS synthetic metadata guards and threshold disagreement record", flush=True)


def byte_slice(source, target):
    with rd.XTCFile(str(source)) as x, source.open("rb") as src, target.open("xb") as out:
        require(len(x) == 17501 and x.n_atoms == 62918, "historical source")
        offsets = x.offsets
        for i in grid.INDICES:
            start, stop = int(offsets[i]), int(offsets[i + 1])
            src.seek(start)
            data = src.read(stop - start)
            require(len(data) == stop - start > 0, i)
            out.write(data)


def reference():
    manifest = rd.ENG / "STATIC_ONLY_rflm6yd6" / "diagonals.json"
    require(rd.sha(manifest) == rd.spec["diagonal"], "diagonal manifest")
    source = rd.BASE / rd.load(manifest)["r1_H"]["Q5_TC5"]["path"] / "md.xtc"
    n = 62918
    with TemporaryDirectory() as tmp:
        target = Path(tmp) / "historical.xtc"
        byte_slice(source, target)
        rejects(lambda: next(grid.frames(target, n - 1)))
        with rd.XTCFile(str(source)) as original, rd.XTCFile(str(target)) as sample:
            require(len(sample) == 350, "sample length")
            for idx in grid.INDICES:
                original.seek(idx)
                a, b = original.read(), sample.read()
                require(a.step == b.step and a.time == b.time and a.prec == b.prec
                        and np.array_equal(a.box, b.box) and np.array_equal(a.x, b.x), idx)
        print("PASS historical Q5_TC5 r1_H: 350/350 byte-sliced frames, all atoms", flush=True)
        z, e, cross = grid.analyze(target, n)
    original_z, original_e = rd.readout(source, n, full=False)
    v, ev = rd.diagonals()
    for c in rd.CUTS:
        require(z[c].keys() == original_z[c].keys(), c)
        for key, value in z[c].items():
            require(np.array_equal(value, original_z[c][key], equal_nan=True), (c, key))
            if c == .6 or key not in ("W", "F"):
                require(rd.eq(value, v[rd.OLD[0], 1, "H", c][key]), (c, key))
    require(len(e) == len(original_e) == 2, "event thresholds")
    for current, old in zip(e, original_e):
        require(current.keys() == old.keys(), "event fields")
        for key, value in current.items():
            require(np.array_equal(value, old[key], equal_nan=True), key)
            require(rd.eq(value, ev[rd.OLD[0], 1, "H", current["minimum"]][key]), key)
    print("PASS same metrics as original reader (exact) and diagonal archives (1e-8)")
    print("Direct 30p vs 6p filtered to 30:", cross)


if __name__ == "__main__":
    guards()
    if "--reference" in sys.argv:
        reference()
