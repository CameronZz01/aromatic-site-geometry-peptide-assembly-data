"""In-memory primitives for the low-concentration pure-KWW candidate. No file reader or CLI."""
from dataclasses import dataclass
from math import atan2, degrees, fsum, hypot

import numpy as np


MODELS = ("AA-C", "AA-F", "M3-A", "M3-OFF")
PHASE_DEG = {"phi_a": 9.2, "phi_b": 16.5}  # Default type 1, n = 1, positive k.


def _finite(x, name):
    x = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(x)):
        raise ValueError(f"{name}: nonfinite")
    return x


def proper_deg(points):
    """Four ordered, already molecule-whole points: cis=0, signed dihedral in degrees."""
    p = _finite(points, "points")
    if p.shape != (4, 3):
        raise ValueError("ordered quartet expected")
    axis = p[2] - p[1]
    norm = np.linalg.norm(axis)
    if norm <= 1e-12:
        raise ValueError("degenerate central bond")
    axis /= norm
    v, w = p[0] - p[1], p[3] - p[2]
    v -= np.dot(v, axis) * axis
    w -= np.dot(w, axis) * axis
    if min(np.linalg.norm(v), np.linalg.norm(w)) <= 1e-12:
        raise ValueError("undefined torsion plane")
    return degrees(atan2(np.dot(np.cross(axis, v), w), np.dot(v, w)))


def circular_summary(phi_deg, term):
    """One box; q is a fraction, R a length. Frames and all 32 molecules have equal weight."""
    if term not in PHASE_DEG:
        raise ValueError("unknown registered term")
    x = _finite(phi_deg, term)
    if x.ndim != 2 or x.shape[0] == 0 or x.shape[1] != 32:
        raise ValueError("expected nonempty (frames,32) angles per parent")
    if np.any(np.abs(x) > 180.0):
        raise ValueError("signed degrees outside reader convention")
    mu = PHASE_DEG[term] - 180.0
    delta = (x - mu + 180.0) % 360.0 - 180.0
    # Fused population about a fixed direction is distinct from concentration about any direction.
    q = float(np.mean(np.abs(delta) <= 30.0))
    rad = np.deg2rad(x)
    return q, hypot(float(np.cos(rad).mean()), float(np.sin(rad).mean()))


def common_indices(time_ps, representation):
    """Verify the complete native low-pure export; return the 290 exact common-time indices.

    Aligns windows only. There is no molecule, trajectory or snapshot pairing across models.
    """
    t = _finite(time_ps, "time_ps")
    if representation == "AA":
        native = np.arange(10_000, 300_001, 100)
    elif representation == "CG":
        native = np.arange(500, 600_000, 1000)
    else:
        raise ValueError("expected AA or CG low-pure export")
    if t.shape != native.shape or not np.array_equal(t, native):
        raise ValueError("native time grid mismatch; no interpolation or truncation")
    target = np.arange(10_500, 300_000, 1000)
    idx = np.searchsorted(t, target)
    if len(idx) != 290 or not np.array_equal(t[idx], target):
        raise ValueError("common grid missing")
    return idx


@dataclass(frozen=True)
class BoxScore:
    model: str
    batch: str
    packing: int
    parent: str  # identity-bound packing key; CG A and OFF share this key, not just slot number
    score: float


def summarize_q(rows):
    """Equal packings then equal batches; drop a *physical* parent (two rows for paired CG).

    Input = one q in [0,1] per box for ONE registered angle, using the complete common window.
    Returns all batch/arm means and a sensitivity envelope for each named contrast (not CI).
    """
    rows = tuple(rows)
    slots = {(m, b, p) for m in MODELS for b in ("A", "B") for p in (1, 2, 3)}
    by_slot = {(r.model, r.batch, r.packing): r for r in rows}
    if len(rows) != 24 or set(by_slot) != slots:
        raise ValueError("expected 24 distinct registered slots")
    parents = {}
    for r in rows:
        if not isinstance(r.parent, str) or not r.parent.strip() or not 0 <= r.score <= 1:
            raise ValueError("invalid parent or q fraction")
        parents.setdefault(r.parent, set()).add((r.model, r.batch, r.packing))
    for r in rows:
        models = ("M3-A", "M3-OFF") if r.model.startswith("M3-") else (r.model,)
        if parents[r.parent] != {(m, r.batch, r.packing) for m in models}:
            raise ValueError("unverified CG pairing or duplicated independent packing")

    def aggregate(exclude=None):
        batch = {}
        for m in MODELS:
            for b in ("A", "B"):
                scores = [r.score for r in rows if (r.model, r.batch) == (m, b) and r.parent != exclude]
                batch[m, b] = fsum(scores) / len(scores)
        arm = {m: (batch[m, "A"] + batch[m, "B"]) / 2 for m in MODELS}
        return batch, arm

    batch, arm = aggregate()
    contrasts = (("M3-A", "M3-OFF"), ("M3-A", "AA-C"), ("M3-A", "AA-F"),
                 ("M3-OFF", "AA-C"), ("M3-OFF", "AA-F"))
    drops = {p: aggregate(p)[1] for p in sorted(parents)}
    return {"batch": batch, "arm": arm,
            "contrasts": {(m, n): arm[m] - arm[n] for m, n in contrasts},
            "leave_one_parent_range": {(m, n): (min(a[m]-a[n] for a in drops.values()),
                                                max(a[m]-a[n] for a in drops.values()))
                                       for m, n in contrasts}}
