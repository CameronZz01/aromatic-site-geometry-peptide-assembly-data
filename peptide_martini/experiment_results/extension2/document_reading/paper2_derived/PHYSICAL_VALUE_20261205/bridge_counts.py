"""Pair-labelled branch for the candidate protocol; array-in/array-out, no file reader.

Pass the archived residue keys for ONE frame. A key is low*(2*N)+high;
an endpoint is 2*molecule+site. Return focal-row counts, not fitted probabilities.
Keep this module separate from partner-blind geometry: no feature is constructed here.
"""
import numpy as np


def frame_counts(keys, species, x="WFD", y="WDF"):
    species = tuple(species)
    if x == y or not x or not y or set(species) != {x, y}:
        raise ValueError("need two distinct named species and no unassigned molecules")
    n = len(species)
    k = np.asarray(keys)
    if k.ndim != 1 or k.dtype.kind not in "iu":
        raise ValueError("one integer residue-key vector per frame")
    if k.size and (int(k.min()) < 0 or int(k.max()) >= (2*n)**2):
        raise ValueError("endpoint outside assigned molecule list")
    if len(np.unique(k)) != len(k):
        raise ValueError("duplicate residue key in a frame")
    lo, hi = np.divmod(k.astype(np.int64), 2*n)
    if np.any(lo >= hi) or np.any(lo//2 == hi//2):
        raise ValueError("noncanonical or intramolecular residue keys")
    xs = np.array([i for i, s in enumerate(species) if s == x])
    ys = np.array([i for i, s in enumerate(species) if s == y])
    xi, yi = np.full(n, -1), np.full(n, -1)
    xi[xs], yi[ys] = np.arange(len(xs)), np.arange(len(ys))
    unlike = (xi[lo//2] >= 0) != (xi[hi//2] >= 0)
    a, b = lo[unlike], hi[unlike]
    X, Y = np.where(xi[a//2] >= 0, a, b), np.where(xi[a//2] >= 0, b, a)
    masks = np.zeros((len(xs), len(ys)), dtype=np.uint8)
    np.bitwise_or.at(masks, (xi[X//2], yi[Y//2]), (1 << (2*(X%2) + Y%2)).astype(np.uint8))
    # Bits (0,2) or (1,3) share an actual Y site on this particular Y molecule.
    bridges = ((masks & 5) == 5) | ((masks & 10) == 10)
    return xs, (masks != 0).sum(axis=1), bridges.sum(axis=1)
