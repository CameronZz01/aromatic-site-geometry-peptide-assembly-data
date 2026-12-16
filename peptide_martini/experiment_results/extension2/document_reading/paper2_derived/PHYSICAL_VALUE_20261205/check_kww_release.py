"""Read the named KWW completion receipt and its bound output, not MD arrays."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent


def read_bound(path, expected):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA256 does not match: {path.name}")
    return json.loads(raw)


def check(ok, why):
    if not ok:
        raise ValueError(why)


def verify(lock, complete):
    check(all(len(h) == 64 and all(c in "0123456789abcdef" for c in h)
              for h in (lock, complete)), "external SHA256 required")
    read_bound(HERE / "approvals" / "kww" / "SCIENCE_LOCK.json", lock)
    root = HERE / "runs" / "kww" / lock / "score"
    r = read_bound(root / "COMPLETE.json", complete)
    check((r["branch"], r["stage"], r["status"], r["science_lock_sha256"]) ==
          ("kww", "score", "COMPLETED_NUMERICAL_STAGE", lock), "receipt identity")
    check(set(r["files"]) == {"result.json"}, "unexpected output set")
    data = read_bound(root / "result.json", r["files"]["result.json"])
    g, p = data["geometry"], data["partner"]
    boxes = list(g["boxes"].values())
    check(len(boxes) == 24 and len({b["parent"] for b in boxes}) == 18 and
          all(b["n"] == 9280 for b in boxes), "cohort or denominator")
    stats = {}
    for m in data["model_order"]:
        z = [b for b in boxes if b["model"] == m]
        check(len(z) == 6 and all(sum(b["batch"] == a for b in z) == 3 for a in "AB"), "batch balance")
        for a in ("phi_a", "phi_b"):
            for k in ("q", "R"):
                check(math.isclose(mean(b[a][k] for b in z),g[a][k][m],abs_tol=1e-12), "box mean")
        stats[m] = dict(q_b_pct=g["phi_b"]["q"][m]*100, R_b=g["phi_b"]["R"][m],
                        q_b_batch_pct={a:g["phi_b"]["q_by_batch"][a][m]*100 for a in "AB"},
                        q_a_pct=g["phi_a"]["q"][m]*100,
                        Y_pct=100*mean(b["Y_fraction"] for b in z),
                        no_partner_pct=100*mean(b["u_zero_fraction"] for b in z))
    folds = {f["test_batch"]:dict(status=f["status"], gain=f["gain"],
                supported_bins=f["supported_d_bins"],
                retained_pct={m: v["retained_mass"]*100 for m,v in f["arms"].items()})
             for f in p["folds"]}
    check(len(folds) == 2 and all(f["status"] == "SCORABLE" or f["gain"] is None for f in folds.values()),
          "bad unsupported-fold handling")
    return dict(lock=lock, complete=complete, result=r["files"]["result.json"], physical=stats,
                q_b_leave_one_ranges=g["phi_b"]["leave_one_parent_range"], folds=folds)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("lock")
    ap.add_argument("complete")
    a = ap.parse_args()
    print(json.dumps(verify(a.lock,a.complete), ensure_ascii=False, indent=2, allow_nan=False))
