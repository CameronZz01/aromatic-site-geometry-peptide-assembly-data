"""Pre-release KW accumulator for ordered site keys; no filesystem or XTC entry.

One window and one cutoff per call. Input keys come from the separately bound
M3/periodic contact adapter. At 0.55 and 0.65 only the joint-use sensitivity
is required. Keys include ALL molecule pairs, not just heterotypic contacts.
"""
import numpy as np

BOUNDS = {"primary": (10000, 299000), "shift": (310000, 599000)}
JOINT = (6, 7, 9, 11, 13, 14, 15)


def _require(ok, reason):
    if not ok:
        raise ValueError(reason)


def frame_masks(keys):
    v = np.asarray(keys)
    _require(v.ndim == 1 and v.dtype.kind in "iu" and np.all((v >= 0) & (v < 4096)), "invalid keys")
    left, right = np.divmod(v.astype(np.int64), 64)
    i, j = left // 2, right // 2
    _require(np.all(i < j) and np.unique(v).size == v.size, "self, unordered or duplicate edges")
    pairs = np.zeros((32, 32), dtype=np.uint8)
    np.bitwise_or.at(pairs, (i, j), (1 << (2 * (left % 2) + right % 2)).astype(np.uint8))
    return pairs


class Window:
    def __init__(self, name, cutoff):
        _require(name in BOUNDS and cutoff in (0.55, 0.60, 0.65), "window or cutoff not registered")
        self.name, self.cutoff = name, cutoff
        self.lo, self.hi = BOUNDS[name]
        self.n = 0
        self.blocks = np.zeros((6, 16), dtype=np.int64)
        self.by_k = np.zeros((13, 16), dtype=np.int64) if cutoff == 0.60 else None

    def update(self, time_ps, keys):
        _require(time_ps == self.lo + 100 * self.n and time_ps <= self.hi, "grid: skipped, repeated or out of window")
        masks = frame_masks(keys)
        h = masks[:24, 24:]
        block = self.n // 482   # 482,482,482,482,482,481 (matches frozen technical blocks)
        self.blocks[block] += np.bincount(h.ravel(), minlength=16)
        if self.by_k is not None:
            ii, jj = np.nonzero(h)
            adj = (masks | masks.T) != 0
            # Exclude the two focal molecules, include third-party neighbours
            # of either partner only once, including homotypic neighbours.
            k = (adj[ii] | adj[jj+24]).sum(axis=1) - 2
            _require(np.all((0 <= k) & (k <= 30)), "invalid crowd level")
            np.add.at(self.by_k, (np.minimum(k, 12), h[ii, jj]), 1)
        self.n += 1

    def finish(self, technical_contacts=None):
        _require(self.n == 2891, "incomplete registered grid")
        h = self.blocks.sum(axis=0)
        frames = np.array([482]*5+[481])
        _require(np.array_equal(self.blocks.sum(axis=1), 192*frames), "opportunities by block")
        nc = self.blocks[:, 1:].sum(axis=1)
        if self.by_k is not None:
            _require(np.array_equal(self.by_k.sum(axis=0)[1:], h[1:]) and not self.by_k[:, 0].any(), "crowding total")
            if technical_contacts is not None:
                _require(np.array_equal(nc, technical_contacts), "six frozen boolean denominators mismatch")
        joint = int(h[list(JOINT)].sum())
        out = dict(frames=self.n, opportunities=int(h.sum()), contacts=int(nc.sum()), joint=joint)
        if self.by_k is not None:
            out.update(hist=h.tolist(), block_hist=self.blocks.tolist(), crowd_hist=self.by_k.tolist())
        return out
