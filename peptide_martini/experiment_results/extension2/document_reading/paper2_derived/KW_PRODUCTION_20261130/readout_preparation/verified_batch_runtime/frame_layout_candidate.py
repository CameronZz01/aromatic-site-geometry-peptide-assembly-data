#!/usr/bin/env python3
"""KWW/WKW coordinate-to-layout candidate; CLI accepts only frozen legacy fixtures."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

from layout_counts_candidate import measure

WINDOWS = {"main": (10_000, 299_000), "main_shift300": (310_000, 599_000)}
OLD = "PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(ok, why):
    if not ok:
        raise ValueError(why)


def keys_to_masks(keys, offsets, nx):
    """Same frame, same ordered molecular pair; X=KWW first, Y=WKW second."""
    keys = np.asarray(keys)
    off = np.asarray(offsets)
    check(0 < nx < 32 and keys.ndim == off.ndim == 1 and keys.dtype.kind in "ui"
          and off.dtype.kind in "ui" and len(off) > 1 and off[0] == 0 and off[-1] == len(keys),
          "invalid key/offset array")
    check(np.all(off[1:] >= off[:-1]), "offsets run backwards")
    left, right = np.divmod(keys.astype(np.int64), 64)
    check(np.all((left >= 0) & (left < 64) & (left // 2 < right // 2)), "invalid ordered residue key")
    i, j = left // 2, right // 2
    hetero = (i < nx) & (j >= nx)
    ti = np.repeat(np.arange(len(off)-1), np.diff(off).astype(np.int64))[hetero]
    choice = (2 * (left[hetero] % 2) + (right[hetero] % 2)).astype(np.uint8)
    masks = np.zeros((len(off)-1, nx, 32-nx), dtype=np.uint8)
    np.bitwise_or.at(masks, (ti, i[hetero], j[hetero]-nx), np.left_shift(np.uint8(1), choice))
    return masks


def masks_from_positions(sites, box, nx=24, cutoff=0.60):
    """Independent minimum-image distances for two ordered five-bead aromatic sites."""
    sites, box = np.asarray(sites, dtype=float), np.asarray(box, dtype=float)
    check(0 < nx < 32 and cutoff in (.55, .60, .65), "unregistered grouping/cutoff")
    check(sites.shape == (32, 10, 3) and box.shape == (3,) and np.isfinite(sites).all()
          and np.isfinite(box).all() and (box > 2 * cutoff).all(), "invalid positions or orthogonal box")
    sites = np.mod(sites, box).reshape(32, 2, 5, 3)
    masks = np.zeros((nx, 32-nx), dtype=np.uint8)
    for x in range(2):
        for y in range(2):
            d = np.abs(sites[:nx, None, x, :, None, :] - sites[None, nx:, y, None, :, :])
            d = np.minimum(d, box - d)
            hit = (np.linalg.norm(d, axis=-1) <= cutoff).any(axis=(-1, -2))
            masks |= hit.astype(np.uint8) * (1 << (2*x+y))
    return masks


def parent_frame_checks(root):
    spec = importlib.util.spec_from_file_location(
        "kw_registered_preflight_adapter", root / "KW_PREFLIGHT_20261129/accept_preflight.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    checked = []
    for cfg in ("AA_C", "AA_F"):
        reader, ids = module.reader_for(cfg)
        ident = root / OLD / "READ_20261114" / "collected_AA" / (
            "hetaa__K24W08__" + cfg + "__N32__HIGH__A__p1") / "SCIENCE" / "IDENTITY.json"
        old = json.loads(ident.read_text())
        check(sha(module.PARENT[cfg]) == old["inputs"]["run_directory_files_sha256"]["npt.gro"],
              "old NPT source digest mismatch")
        check(reader.counts["M3"] == (5, 5) or list(reader.counts["M3"]) == [5, 5], "ordered M3 site size")
        check(all(old["site_bead_indices_in_M3_peptide"][s] == row.tolist()
                  for s, row in zip(old["species"], ids)), "registered M3 selected bead list differs")
        coords = np.array([a["position_nm"] for a in reader.atoms[:reader.peptide_atoms]])
        box = reader.initial_box
        _, beads, _ = reader.mapped_frame(coords, box)
        selected = beads["M3"][np.arange(32)[:, None], ids]
        for cutoff in (.55, .60, .65):
            oracle = reader.site_values(selected.reshape(-1, 3), box, "M3", cutoff)[1]
            expected = keys_to_masks(oracle, [0, len(oracle)], 24)[0]
            actual = masks_from_positions(selected, box, cutoff=cutoff)
            check(np.array_equal(expected, actual), f"{cfg} {cutoff}: exact mask mismatch")
            checked.append(dict(configuration=cfg, cutoff_nm=cutoff, pair_masks=actual.size,
                                nonzero=int(np.count_nonzero(actual)), parent_gro_sha256=sha(module.PARENT[cfg])))
    return checked


def legacy_windows(root):
    state = root / "STATE_TRANSFER_20261124"
    receipt = state / "ROOT_ACCEPTANCE_20261124.json"
    desc = json.loads(receipt.read_text())
    check(desc["status"] == "ACCEPTED_SCOPED_POSTHOC_ANALYSES", "D3B not accepted")
    record = desc["outputs"]["D3B"]
    reference = state / record["path"]
    check(sha(reference) == record["sha256"], "D3B identity")
    runs = json.loads(reference.read_text())["runs"]
    check(len(runs) == 24, "legacy cohort incomplete")
    links, windows = {}, 0
    for rid, r in sorted(runs.items()):
        check(rid.startswith("hetaa__K") and "/" not in rid, "not a legacy natural run")
        d = root / OLD / "READ_20261114/collected_AA" / rid / "SCIENCE"
        ident = json.loads((d / "IDENTITY.json").read_text())
        arr = d / "SITE_FRAMES_100PS.npz"
        expected = ident["arrays_sha256"][arr.name]
        check(sha(arr) == expected and ident["run_id"] == rid and ident["configuration"] == r["configuration"],
              f"{rid}: legacy array or run identity")
        nx = {"K24W08": 24, "K08W24": 8}[r["composition"]]
        check(ident["species"] == ["KWW"]*nx + ["WKW"]*(32-nx), "species registry order")
        with np.load(arr, allow_pickle=False) as z:
            check(str(z["run_id"]) == rid and z["species"].tolist() == ident["species"], "npz identity")
            t = z["time_ps"]
            masks = keys_to_masks(z["residue_keys"], z["residue_key_offsets"], nx)
        for w, (a, b) in WINDOWS.items():
            keep = (a <= t) & (t <= b)
            check(np.array_equal(t[keep], np.arange(a, b+1, 100)), f"{rid}: {w} registered grid")
            m = masks[keep]
            h = np.bincount(m.ravel(), minlength=16)
            vals = measure(h, m.size)
            ref = r["windows"][w]["whole_pool"]
            g = vals["counts"]
            n = vals["contacts"]
            got = dict(E1=g["single"]/n, FOCAL2=g["SDX"]/n, PARTNER2=g["SDY"]/n,
                       SAME=int(h[9])/n, CROSS=int(h[6])/n, E3=g["E3"]/n, E4=g["E4"]/n,
                       M=vals["M"], s_X=(g["SDX"]+g["NB"]+g["E3"]+g["E4"])/n,
                       s_Y=vals["partner_two_sites"], delta_prime=(g["SDY"]-g["SDX"])/n)
            check(n == ref["records"] and all(abs(v-ref[k]) <= 1e-12 for k, v in got.items()),
                  f"{rid}: {w} D3B integer denominator / layout parity")
            windows += 1
        links[rid] = expected
    return dict(source_sha256=record["sha256"], source_receipt_sha256=sha(receipt), arrays=links,
                run_windows=windows, fields_checked_each=12, status="MATCHED")


def synthetic_checks():
    box = np.array([5., 5., 5.])
    x = np.full((32, 10, 3), 2.5)
    x[:24] = 1.5
    x[0, :5] = [0.1, .1, .1]
    x[24, 5:] = [4.6, .1, .1]
    check(masks_from_positions(x, box)[0, 0] == 2, "periodic image and slot order")
    x[24, 5:] += [5., -5., 10.]
    check(masks_from_positions(x, box)[0, 0] == 2, "multiple periodic images")
    check(masks_from_positions(x, box, cutoff=.55)[0, 0] == 2, "registered sensitivity")
    h = keys_to_masks([0*64+49, 1*64+48, 0*64+49, 1*64+49], [0, 3, 4], 24)
    check(h[:, 0, 0].tolist() == [6, 8], "deduplicated edge union and frame separation")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--derived-root", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    check(not a.out.exists(), "refusing to overwrite regression artifact")
    synthetic_checks()
    data = dict(status="CANDIDATE_REGRESSION_PASS_NOT_PRODUCTION_RELEASE",
                production_files_opened=False, module_sha256=sha(Path(__file__)),
                counts_kernel_sha256=sha(Path(__file__).with_name("layout_counts_candidate.py")),
                old_parent_coordinate_checks=parent_frame_checks(a.derived_root),
                old_natural_saved_key_replay=legacy_windows(a.derived_root))
    with a.out.open("x") as f:
        json.dump(data, f, indent=2)
    print("PASS: 6 old-parent coordinate checks, 48 accepted legacy run-windows, no new layouts")
