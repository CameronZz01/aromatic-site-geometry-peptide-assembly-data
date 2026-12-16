"""Read-only WFD FAR source adapter for a gated caller, not a science CLI.

feature_stage(inventory_row) -> {time_ps,step,WFD_index,d,S,G}.
label_stage(inventory_row) -> ({time_ps,step,WFD_index,n,k}, parity_audit).
Time-major grids have 580 frames x 24 zero-based WFDs. The caller must seal
both windows for all parents BEFORE invoking label_stage, enforce approval and
resource limits, and keep outputs private until the whole run passes.
"""
import importlib.util
import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import inventory as inv
from bridge_counts import frame_counts
from wfd_geometry import wfd_scores


SPECIES = ("WFD",) * 24 + ("WDF",) * 8
SITE_ORDER = {"WFD": [1, 2], "WDF": [1, 3]}
BEAD_IDS = {"WFD": [1, 2, 3, 4, 5, 7, 8, 9], "WDF": [1, 2, 3, 4, 5, 9, 10, 11]}
CLOCK = np.arange(10000, 600001, 100, dtype=np.int64)
WINDOWS = {"main": (10000, 299000), "main_shift300": (310000, 599000)}
TIMES = np.concatenate([np.arange(lo, hi + 1, 1000, dtype=np.int64) for lo, hi in WINDOWS.values()])
SLOTS = np.repeat([0, 1], [5, 3])
CLASSES = {"E1": [1, 2, 4, 8], "FOCAL2": [5, 10], "PARTNER2": [3, 12],
           "SAME": [9], "CROSS": [6], "E3": [7, 11, 13, 14], "E4": [15]}
REPLAY = inv.CI / "CUTOFF_CHECK_20261125/cutoff_replay.py"
EXTRACT = inv.G / "extract_geometry.py"
REFERENCE = inv.CI / "readout/READ_20261124/direction/PER_RUN.json"
PINS = {inv.SRC: inv.SRC_PIN, EXTRACT: "98677bd33f62a2880f271c3613bc6e69f669eca91f571de48a1cd0604c3829dd",
        REPLAY: "a056b05ca247d18a7a2ba83d06d1af2fdbe4ffdf892662956cf11e7a6f19ecae",
        REFERENCE: "9ec834778ef241b5d919ecca9c7207dfacfa5f4ef53112a729a743795551d67c"}


def _require(ok, reason):
    if not ok:
        raise ValueError("WFD: " + reason)


def _load_code(rel, name):
    path = inv.ROOT / rel
    _require(inv.sha(path) == PINS[rel], f"reader pin: {rel}")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _axes():
    return dict(time_ps=TIMES.copy(), step=TIMES * 500, WFD_index=np.arange(24, dtype=np.int64))


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


@dataclass
class _Source:
    row: dict
    identity: dict
    gro: Path
    xtc: Path
    sites: Path
    stamps: dict
    geometry: object
    adapter: object
    raw: object
    reader: object
    meta: dict
    chirality_ids: dict


def _open_source(row):
    """Re-bind the given reviewed manifest entry to named paths, not caller paths."""
    rid = row["run_id"]
    match = re.fullmatch(r"ciaa__X24Y08__(AA_[CF])__FAR__([AB])__p([123])", rid)
    _require(match is not None and row["cohort"] == "WFD_FAR", "outside 12 FAR parents")
    cfg, batch, rep = match.groups()
    for rel, pin in PINS.items():
        _require(inv.sha(inv.ROOT / rel) == pin, f"source pin: {rel}")
    # No result is read from PER_RUN above. Snapshot the canonical files
    # BEFORE hashing, so replacements during validation also invalidate readout.
    parent = f"hetaa__X24Y08__{cfg}__N32__HIGH__{batch}__p{rep}"
    sci = inv.ROOT / inv.SITE / rid / "SCIENCE"
    files = (sci/"IDENTITY.json", inv.ROOT/inv.CI/"parents"/parent/"npt.gro",
             sci/"SITE_FRAMES_100PS.npz", inv.ROOT/inv.cached_xtc(rid))
    stamps = {p: _stamp(p) for p in files}
    official = inv.wfd(rid, cfg, "FAR", batch, int(rep), inv.doc(inv.SRC)["records"], True)
    for key in ("parent_run_id", "configuration", "batch", "replicate", "cohort"):
        _require(row[key] == official[key], f"inventory mismatch: {key}")
    def manifest_key(entry):
        return entry["path"], entry["bytes"], entry["expected_sha256"]
    _require(list(map(manifest_key, row["inputs"])) == list(map(manifest_key, official["inputs"])),
             "source paths/bytes/digests disagree with registered FAR inventory")
    ip, _, xtc, gro, sites = [inv.ROOT / item["path"] for item in official["inputs"]]
    _require(set(stamps) == {ip, gro, sites, xtc} and all(_stamp(p) == old for p, old in stamps.items()),
             "source changed while validating bytes")
    ident = json.loads(ip.read_bytes())
    geometry = _load_code(EXTRACT, "physical_wfd_geometry_source")
    adapter, raw = geometry.frozen_modules_cached()  # verifies all original reader dependencies
    raw.check_row(adapter, ident)
    _require(ident["reader_sha256"] == geometry.PINS and ident["role"] == "production"
             and ident["site_residues"] == SITE_ORDER and ident["site_bead_indices_in_M3_peptide"] == BEAD_IDS
             and ident["window_ps"] == [10000, 600000] and ident["site_grid_ps"] == 100
             and ident["box_grid_ps"] == 10, "accepted reader, mapping or grid identity")
    reader = adapter.MixedFrameReader(gro, list(SPECIES), cfg.replace("_", "-"), models=("M3",))
    # Construction checks every ordered GRO peptide atom/residue against its
    # species- and configuration-specific topology before forming any features.
    meta = geometry.topology_metadata(reader)
    _require(reader.n == 32 and reader.peptide_atoms == 32 * 59
             and np.array_equal(meta["species"], SPECIES)
             and meta["heavy_atom_indices"].shape == (32, 34)
             and (np.diff(meta["heavy_atom_indices"], axis=1) > 0).all()
             and np.isin(meta["heavy_elements"], ["C", "N", "O"]).all()
             and np.array_equal(meta["site_bead_slot"], np.tile(SLOTS, (32, 1)))
             and np.array_equal(meta["site_bead_indices"], [BEAD_IDS[s] for s in SPECIES]), "atom/slot map")
    chiral = {}
    for species, context in reader.context.items():
        _require(list(map(len, context["rings"])) == [9, 6], "chemical atom counts")
        idx = {(a["resid"], a["name"]): i for i, a in enumerate(context["chemical_atoms"])}
        chiral[species] = [[idx[r, a] for a in ("CA", "N", "C", "CB")] for r in (1, 2, 3)]
    return _Source(official, ident, gro, xtc, sites, stamps, geometry, adapter, raw, reader, meta, chiral)


def _cache_axes(z, src):
    """No partner masks, residue keys, or contact fields in this common path."""
    identity = src.identity
    _require(str(z["run_id"]) == src.row["run_id"] and str(z["composition"]) == "X24Y08"
             and str(z["label_gro_sha256"]) == identity["inputs"]["label_gro"]["sha256"]
             and str(z["xtc_sha256"]) == identity["inputs"]["xtc"][0]["sha256"]
             and np.array_equal(z["species"], SPECIES)
             and str(z["mapping"]) == "M3" and int(z["n_peptides"]) == 32
             and float(z["cutoff_nm"]) == 0.60
             and np.array_equal(z["site_residues"], [SITE_ORDER[s] for s in SPECIES]), "cache identity")
    _require(np.array_equal(z["time_ps"], CLOCK) and np.array_equal(z["step"], CLOCK * 500), "cache clock/step")
    box = z["box_nm"]
    centers = z["ring_centers_nm"]  # compressed member also contains WDF; never sent to feature kernel
    _require(box.shape == (len(CLOCK), 3) and centers.shape == (len(CLOCK), 32, 2, 3), "cache coordinate shape")
    return box, centers


def _selected_frames(src, boxes, checkpoint):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile  # native x and box are already nm
    pos = 0
    for t, step, frame in src.raw.native_frames(src.adapter, np, XTCFile, [src.xtc], src.reader, 10000, {}):
        if t < TIMES[pos]:
            continue
        _require(t == TIMES[pos] and step == int(t) * 500, "missing or shifted selected frame")
        checkpoint()
        box = src.raw.box_lengths(src.adapter, np, frame, t)
        j = int((t - 10000) // 100)
        _require(np.allclose(box, boxes[j], rtol=0, atol=1e-12) and (box > 1.20).all(), "cache box/PBC")
        yield pos, j, frame.x, box
        pos += 1
        if pos == len(TIMES):
            break
    _require(pos == len(TIMES), "incomplete two-window native stream")
    _require(all(_stamp(p) == old for p, old in src.stamps.items()), "source changed during replay")


def _check_chiral(whole, ids):
    # For a canonical L non-glycine CA the oriented triple (N,C,CB), all
    # relative to CA, is positive. Reject mirror inversion/planar degeneracy.
    p = whole[:, ids]
    n, c, cb = (p[:, :, k] - p[:, :, 0] for k in (1, 2, 3))
    volume = np.einsum("nri,nri->nr", np.cross(n, c), cb)
    _require(np.isfinite(volume).all() and (volume > 1e-12).all(), "unknown/inverted alpha-carbon chirality")


def _feature_frame(src, focal_xyz, box, reference):
    """Accept only 24 WFD blocks: no copy of WDF, labels or contact-dependent filtering."""
    reader = src.reader
    _require(focal_xyz.shape == (24 * 59, 3) and reference.shape == (24, 2, 3), "focal-only input")
    whole = np.asarray([reader.pbc.whole_molecule(block.tolist(), reader.edges[i], box.tolist())[0]
                        for i, block in enumerate(focal_xyz.astype(np.float64).reshape(24, 59, 3))])
    _check_chiral(whole, src.chirality_ids["WFD"])
    context = reader.context["WFD"]
    centers = np.stack([whole[:, ids].mean(axis=1) for ids in context["rings"]], axis=1)
    _require(np.allclose(centers, reference, rtol=0, atol=1e-12), "WFD chemical ring centers")
    axis = centers[:, 1] - centers[:, 0]
    _require((np.abs(axis) < box / 2).all(), "chemical ring vector not in whole minimum image")
    mapping = context["models"]["M3"]
    beads = np.einsum("ba,nac->nbc", mapping["matrix"][mapping["select"]], whole)
    reader.frozen.site_center_distances(beads.reshape(-1, 3), box, 24, (5, 3))  # whole/MIC domain guard
    scores = [wfd_scores(centers[i], beads[i], SLOTS, chain[src.meta["heavy_atom_indices"][i]],
                         src.meta["heavy_elements"][i]) for i, chain in enumerate(whole)]
    return np.linalg.norm(axis, axis=1), *np.asarray(scores).T


def feature_stage(row, *, checkpoint=None):
    """No old counts/keys, masks, partner-derived values or fitted models."""
    tick = checkpoint or (lambda: None)
    tick()
    src = _open_source(row)
    out = dict(_axes(), **{k: np.empty((len(TIMES), 24)) for k in ("d", "S", "G")})
    with np.load(src.sites, allow_pickle=False) as z:
        boxes, centers = _cache_axes(z, src)
        for pos, j, xyz, box in _selected_frames(src, boxes, tick):
            out["d"][pos], out["S"][pos], out["G"][pos] = _feature_frame(
                src, xyz[:24 * 59], box, centers[j, :24])
    return out


def _offsets(z):
    keys, off = z["residue_keys"], z["residue_key_offsets"]
    _require(keys.ndim == 1 and keys.dtype == np.int64 and off.shape == (len(CLOCK) + 1,)
             and off.dtype == np.int64 and off[0] == 0 and off[-1] == len(keys)
             and (off[1:] >= off[:-1]).all(), "invalid ragged key offsets")
    return keys, off


def _pair_masks_from_beads(beads, box):
    """All 24x8 true XY pairs; independent of archived keys/neighbor algorithms."""
    _require(beads.shape == (32, 8, 3) and np.isfinite(beads).all(), "invalid mapped site coordinates")
    delta = beads[:24, None, :, None] - beads[None, 24:, None, :]
    delta -= box * np.rint(delta / box)
    hits = np.einsum("xyabi,xyabi->xyab", delta, delta) <= 0.60 ** 2
    masks = np.zeros((24, 8), dtype=np.uint8)
    for a in range(2):
        for b in range(2):
            masks |= hits[:, :, SLOTS == a][:, :, :, SLOTS == b].any(axis=(2, 3)).astype(np.uint8) << (2*a+b)
    return masks


def _hist_summary(hist):
    return dict(possible_pairs=int(np.sum(hist)), contacts=int(np.sum(hist[1:])),
                bridges=int(np.sum(hist[[5, 7, 10, 11, 13, 14, 15]])), hist16=hist.tolist())


def _check_old(hist, ref):
    total = int(hist[1:].sum())
    _require(int(hist.sum()) == 2891 * 192 and ref["D"]["X>Y"] == total, "legacy 100ps denominator")
    for k, masks in CLASSES.items():
        _require(abs(float(ref["q"]["X>Y"][k]) * total - int(hist[masks].sum())) < 1e-7,
                 f"legacy 100ps class {k}")


def label_stage(row, *, checkpoint=None):
    """Call only AFTER all feature files are sealed. Return labels and parity diagnostics."""
    tick = checkpoint or (lambda: None)
    tick()
    src = _open_source(row)
    legacy = _load_code(REPLAY, "physical_wfd_cutoff_source")
    ref = inv.doc(REFERENCE)["runs"][row["run_id"]]
    _require(ref["parent_run_id"] == row["parent_run_id"] and ref["batch"] == row["batch"]
             and ref["configuration"] == src.identity["configuration"] and ref["packing"] == row["replicate"]
             and ref["arm"] == "far" and ref["sites_sha256"] == src.identity["arrays_sha256"][src.sites.name],
             "legacy per-parent reference identity")
    out = dict(_axes(), **{k: np.empty((len(TIMES), 24), dtype=np.int64) for k in ("n", "k")})
    audit = {}
    with np.load(src.sites, allow_pickle=False) as z:
        boxes, centers = _cache_axes(z, src)
        keys, off = _offsets(z)
        selected_hist = {}
        for win, (lo, hi) in WINDOWS.items():
            full, sub = np.zeros(16, dtype=np.int64), np.zeros(16, dtype=np.int64)
            for j in np.flatnonzero((CLOCK >= lo) & (CLOCK <= hi)):
                if j % 100 == 0:
                    tick()
                h = legacy.hist(keys[off[j]:off[j+1]])  # includes all 192 opportunities
                full += h
                if (CLOCK[j] - lo) % 1000 == 0:
                    sub += h
            _check_old(full, ref["windows"][win])
            _require(sub.sum() == 290 * 192, "subgrid denominator")
            selected_hist[win] = np.zeros(16, dtype=np.int64)
            audit[win] = dict(full_100ps=_hist_summary(full), cache_1ns=_hist_summary(sub))
        for pos, j, xyz, box in _selected_frames(src, boxes, tick):
            archived = keys[off[j]:off[j+1]]
            whole, mapped, _ = src.reader.mapped_frame(xyz, box)
            for species, members in src.reader.members.items():
                _check_chiral(whole[members], src.chirality_ids[species])
            ring, _ = src.reader.rings(whole)
            _require(np.allclose(ring, centers[j], rtol=0, atol=1e-12), "both-species chemical ring centers")
            beads = np.asarray([chain[idx] for chain, idx in zip(mapped["M3"], src.meta["site_bead_indices"])])
            src.reader.frozen.site_center_distances(beads.reshape(-1, 3), box, 32, (5, 3))
            measured = _pair_masks_from_beads(beads, box)
            encoded = src.geometry.keys_to_pair_masks(archived, 32)[:24, 24:]
            _require(np.array_equal(measured, encoded), "coordinate vs accepted per-partner pair masks")
            indices, n, k = frame_counts(archived, SPECIES)
            _require(np.array_equal(indices, out["WFD_index"])
                     and np.array_equal(n, (measured != 0).sum(axis=1))
                     and np.array_equal(k, (((measured & 5) == 5) | ((measured & 10) == 10)).sum(axis=1)),
                     "focal counts vs independent coordinate masks")
            out["n"][pos], out["k"][pos] = n, k
            win = "main" if TIMES[pos] <= WINDOWS["main"][1] else "main_shift300"
            selected_hist[win] += np.bincount(measured.ravel(), minlength=16)
    for win, hist in selected_hist.items():
        audit[win]["replay_1ns"] = _hist_summary(hist)
        _require(audit[win]["replay_1ns"] == audit[win]["cache_1ns"], "subgrid coordinate/archive parity")
    return out, audit
