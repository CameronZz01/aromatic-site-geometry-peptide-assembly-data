"""Site geometry of one WFD molecule (nm)."""
import numpy as np


_SHELL = 0.45
_CONTACT = 0.60
_PROBE = 0.17
_RADII = {"C": 0.170, "N": 0.155, "O": 0.152}
_EPS2 = 1e-12
_Z = np.repeat((2 * np.arange(8, dtype=np.float64) + 1) / 8 - 1, 16)
_PHI = np.tile(2 * np.pi * np.arange(16, dtype=np.float64) / 16, 8)
_SIDE = np.sqrt(1 - _Z**2)
_LOCAL = np.column_stack((_Z, _SIDE * np.cos(_PHI), _SIDE * np.sin(_PHI)))


def _xyz(value, shape, name):
    raw = np.asarray(value)
    if raw.shape != shape or raw.dtype.kind not in "iuf" or np.ma.isMaskedArray(value):
        raise ValueError(f"{name}: expected a real unmasked array of shape {shape}")
    xyz = raw.astype(np.float64, copy=False)
    if not np.isfinite(xyz).all():
        raise ValueError(f"{name}: non-finite coordinate")
    return xyz


def wfd_scores(ring_centers_nm, site_beads_nm, site_slots, heavy_nm, heavy_elements):
    """Return (S, G) for one WFD, each an integral multiple of 1/128."""
    centers = _xyz(ring_centers_nm, (2, 3), "ring_centers_nm")
    sites = _xyz(site_beads_nm, (8, 3), "site_beads_nm")
    heavy = _xyz(heavy_nm, (34, 3), "heavy_nm")
    slots = np.asarray(site_slots)
    if (slots.shape != (8,) or slots.dtype.kind not in "iu" or
            np.ma.isMaskedArray(site_slots) or not np.isin(slots, [0, 1]).all() or
            int((slots == 0).sum()) not in (3, 5)):
        raise ValueError("site_slots: expected 3/5 integer slot ids 0 and 1")
    elements = np.asarray(heavy_elements)
    if (elements.shape != (34,) or elements.dtype.kind != "U" or
            np.ma.isMaskedArray(heavy_elements) or not np.isin(elements, list(_RADII)).all()):
        raise ValueError("heavy_elements: expected 34 C/N/O element symbols")
    core2 = np.square([_PROBE + _RADII[e] for e in elements])

    with np.errstate(over="raise", invalid="raise", divide="raise"):
        axis = centers[1] - centers[0]
        distance = np.linalg.norm(axis)
        if distance <= 1e-8:
            raise ValueError("degenerate ring-centre axis")
        e1 = axis / distance
        midpoint = centers[0] + 0.5 * axis
        local_heavy = heavy - midpoint
        transverse = local_heavy - (local_heavy @ e1)[:, None] * e1
        lengths = np.linalg.norm(transverse, axis=1)
        longest = lengths.max()
        if longest <= 1e-8:
            raise ValueError("degenerate WFD body frame")
        idx = np.flatnonzero(lengths >= longest - 1e-10)[0]
        e2 = transverse[idx] / lengths[idx]
        e3 = np.cross(e1, e2)
        directions = _LOCAL @ np.stack((e1, e2, e3))
        q = _SHELL * directions

        delta = sites[None, :, :] - midpoint - q[:, None, :]
        reached = np.einsum("ijk,ijk->ij", delta, delta) <= _CONTACT**2 + _EPS2
        both = reached[:, slots == 0].any(axis=1) & reached[:, slots == 1].any(axis=1)
        if not both.any():
            return 0.0, 0.0
        v = local_heavy[None, :, :] - q[both, None, :]
        u = directions[both]
        t_star = np.maximum(0.0, np.einsum("ijk,ik->ij", v, u))
        nearest = v - t_star[:, :, None] * u[:, None, :]
        dist2 = np.einsum("ijk,ijk->ij", nearest, nearest)
        blocked = (dist2 < core2[None, :] - _EPS2).any(axis=1)
        return int((~blocked).sum()) / len(q), int(both.sum()) / len(q)
