#!/usr/bin/env python3
"""Coordinate extraction engineering; no MD, poses, null values or population tables.

The command line supports technical GRO snapshots or at most 32 explicit-time
XTC replay frames. XTC replay requires the accepted SITE_FRAMES cache, its identity
receipt, a registered run row and exact input hashes. Production
population extraction is deliberately not enabled before the protocol is frozen.
All output coordinates are float64 nm in each molecule's whole image.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True
for _option in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_option, "1")
import numpy as np

HERE = Path(__file__).resolve().parent
D2 = HERE.parent
READER = D2 / "PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/reader_c/aa"
PINS = {
    "read_hetaa.py": "bc210c8307d169829e6c821e6f0afcb0a4aee17110faed732b124c4fb70e06f9",
    "hetero_adapter.py": "ffb9f815eb019f38e21f93b292d0107a54c0ea29abad89dda8c9134c01f45213",
    "SOURCE_LOCK.json": "bcf9f1dfed8723e381c885c136cfc16eb3e44d20c1f216680ba187e030c9abee",
}
SCHEMA = "geometry-coordinate-manifest-v1"
CUTOFF_NM = 0.60


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def frozen_modules():
    for name, expected in PINS.items():
        require(sha(READER / name) == expected, "frozen_reader_hash:" + name)
    adapter = load_module(READER / "hetero_adapter.py", "geometry_frozen_adapter")
    adapter.load()  # verifies every file of SOURCE_LOCK, not just the outer reader
    raw = load_module(READER / "read_hetaa.py", "geometry_frozen_raw")
    return adapter, raw


def topology_metadata(reader):
    """Elements from native peptide atom names, checked against topology masses.

    Only CHNO exists in the pinned peptide topology. CA here means carbon-alpha,
    not calcium. Unknown symbols/masses fail; no radius or steric convention is
    inferred here. All-atom COM includes the actual topology hydrogen masses.
    """
    top = {s: reader.pbc.peptide_graph(reader.itp[s].read_bytes())[0]
           for s in set(reader.species)}
    mass_bounds = {"H": (0.9, 2.1), "C": (11.9, 12.2), "N": (13.9, 14.2), "O": (15.8, 16.2)}
    by_species = {}
    for species, atoms in top.items():
        elements, masses = [], []
        for atom in atoms:
            element = atom["name"].lstrip("0123456789")[0]
            require(element in mass_bounds, "unknown_peptide_element")
            low, high = mass_bounds[element]
            require(low <= atom["mass"] <= high, "element_mass_inconsistent")
            elements.append(element)
            masses.append(atom["mass"])
        heavy = np.flatnonzero(np.asarray(elements) != "H")
        context = reader.context[species]["models"]["M3"]
        by_species[species] = dict(
            heavy=heavy, elements=np.asarray(elements)[heavy],
            names=np.asarray([a["name"] for a in atoms])[heavy],
            residues=np.asarray([a["resid"] for a in atoms], dtype=np.int64)[heavy],
            masses=np.asarray(masses), select=np.asarray(context["select"], dtype=np.int64),
            slots=np.repeat(np.arange(2), context["counts"]).astype(np.int64))
    require(len({len(v["heavy"]) for v in by_species.values()}) == 1, "unequal_heavy_counts")
    require(len({len(v["select"]) for v in by_species.values()}) == 1, "unequal_site_bead_counts")
    rows = [by_species[s] for s in reader.species]
    return dict(
        heavy_atom_indices=np.asarray([r["heavy"] for r in rows]),
        heavy_elements=np.asarray([r["elements"] for r in rows]),
        heavy_atom_names=np.asarray([r["names"] for r in rows]),
        heavy_atom_residues=np.asarray([r["residues"] for r in rows]),
        heavy_masses=np.asarray([r["masses"][r["heavy"]] for r in rows]),
        all_atom_masses=np.asarray([r["masses"] for r in rows]),
        site_bead_indices=np.asarray([r["select"] for r in rows]),
        site_bead_slot=np.asarray([r["slots"] for r in rows]),
        species=np.asarray(reader.species), molecule_index=np.arange(reader.n, dtype=np.int64))


def keys_to_pair_masks(keys, n):
    """Row i is focal; bits 0,1,2,3 are (0,0),(0,1),(1,0),(1,1)."""
    masks = np.zeros((n, n), dtype=np.uint8)
    seen = set()
    for key in np.asarray(keys, dtype=np.int64):
        left, right = divmod(int(key), 2 * n)
        require(0 <= left < right < 2 * n and left // 2 != right // 2, "invalid_residue_key")
        require(int(key) not in seen, "duplicate_residue_key")
        seen.add(int(key))
        i, a = divmod(left, 2)
        j, b = divmod(right, 2)
        masks[i, j] |= np.uint8(1 << (2 * a + b))
        masks[j, i] |= np.uint8(1 << (2 * b + a))
    return masks


def independent_pair_masks(sites, slots, box, cutoff=CUTOFF_NM):
    """Slow exact all-pair checker, independent of the frozen neighbor search."""
    sites, slots, box = np.asarray(sites), np.asarray(slots), np.asarray(box)
    require(sites.ndim == 3 and sites.shape[-1] == 3, "site_shape")
    require(slots.shape == sites.shape[:2], "slot_shape")
    require(np.isfinite(sites).all() and np.isfinite(box).all() and box.shape == (3,)
            and (box > 2 * cutoff).all(), "coordinates_or_box_invalid")
    n = len(sites)
    masks = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        for j in range(i + 1, n):
            delta = sites[i, :, None, :] - sites[j, None, :, :]
            delta -= box * np.round(delta / box)
            squared = np.einsum("abc,abc->ab", delta, delta)
            for a in range(2):
                for b in range(2):
                    require(np.any(slots[i] == a) and np.any(slots[j] == b), "empty_site")
                    if np.any(squared[np.ix_(slots[i] == a, slots[j] == b)] <= cutoff ** 2):
                        masks[i, j] |= np.uint8(1 << (2 * a + b))
                        masks[j, i] |= np.uint8(1 << (2 * b + a))
    return masks


def extract_frame(reader, metadata, coordinates_nm, box_nm, check_independent=True):
    """No randomization: preserve one actual whole-molecule conformation."""
    box = np.asarray(box_nm, dtype=np.float64)
    whole, projected, _ = reader.mapped_frame(coordinates_nm, box)
    site_indices = metadata["site_bead_indices"]
    sites = np.asarray([projected["M3"][i, ids] for i, ids in enumerate(site_indices)])
    # The same frozen <= 0.60-nm kernel, with the same Trp/Phe site counts.
    _, keys = reader.site_values(sites.reshape(-1, 3), box, "M3", CUTOFF_NM)
    H, _ = frozen_modules_cached()
    _, from_keys = H.kernels(reader.n)
    partner_masks, _ = from_keys(keys)
    masks = keys_to_pair_masks(keys, reader.n)
    if check_independent:
        require(np.array_equal(masks, independent_pair_masks(sites, metadata["site_bead_slot"], box)),
                "frozen_vs_independent_contact_masks")
    heavy = np.asarray([whole[i, ids] for i, ids in enumerate(metadata["heavy_atom_indices"])])
    mass = metadata["all_atom_masses"]
    com = np.einsum("na,nac->nc", mass, whole) / mass.sum(axis=1)[:, None]
    centers, normals = reader.rings(whole)
    return dict(whole_heavy_nm=heavy, site_beads_nm=sites, peptide_com_nm=com,
                box_nm=box, original_contact_masks=masks,
                partner_masks=np.asarray(partner_masks, dtype=np.uint32),
                residue_keys=np.asarray(keys, dtype=np.int64), ring_centers_nm=centers,
                ring_normals=normals)


from functools import lru_cache
frozen_modules_cached = lru_cache(maxsize=1)(frozen_modules)


def assemble(metadata, frames, times, steps):
    require(len(frames) == len(times) == len(steps) and len(frames) > 0, "frame_axis")
    require(len(set(times)) == len(times) and list(times) == sorted(times), "time_axis")
    arrays = {k: np.asarray(v) for k, v in metadata.items()}
    for name in frames[0]:
        if name != "residue_keys":
            arrays[name] = np.asarray([f[name] for f in frames])
    arrays["time_ps"] = np.asarray(times, dtype=np.float64)
    arrays["step"] = np.asarray(steps, dtype=np.int64)
    arrays["residue_keys"] = np.concatenate([f["residue_keys"] for f in frames])
    arrays["residue_key_offsets"] = np.cumsum([0] + [len(f["residue_keys"]) for f in frames], dtype=np.int64)
    return arrays


def verify_saved_frames(arrays, accepted_sites, expected_sha256):
    """Exact per-frame original-mask replay; this is not a scientific summary.

    The cache hash is mandatory. Frames must match time and step exactly; no
    nearest-time selection, no missing-frame drop. Also checks ring coordinates
    at a tolerance accounting only for numeric evaluation (no XTC quantization).
    """
    require(sha(accepted_sites) == expected_sha256, "accepted_cache_hash")
    with np.load(accepted_sites, allow_pickle=False) as z:
        require(np.array_equal(z["species"], arrays["species"]), "cache_species")
        reference_times, reference_steps = z["time_ps"], z["step"]
        for out_index, t in enumerate(arrays["time_ps"]):
            hits = np.flatnonzero(reference_times == t)
            require(len(hits) == 1, "cache_time_missing_or_duplicate")
            idx = int(hits[0])
            require(int(reference_steps[idx]) == int(arrays["step"][out_index]), "cache_step")
            lo, hi = z["residue_key_offsets"][idx:idx + 2]
            got_lo, got_hi = arrays["residue_key_offsets"][out_index:out_index + 2]
            require(np.array_equal(z["residue_keys"][lo:hi], arrays["residue_keys"][got_lo:got_hi]), "cache_residue_keys")
            require(np.array_equal(z["partner_masks"][idx], arrays["partner_masks"][out_index]), "cache_partner_masks")
            require(np.array_equal(keys_to_pair_masks(z["residue_keys"][lo:hi], len(arrays["species"])),
                                   arrays["original_contact_masks"][out_index]), "cache_pair_masks")
            for name in ("box_nm", "ring_centers_nm"):
                require(np.allclose(z[name][idx], arrays[name][out_index], rtol=0, atol=1e-12), "cache_" + name)
            # SVD normal sign is arbitrary: compare absolute per-ring dot product.
            dots = np.einsum("nsc,nsc->ns", z["ring_normals"][idx], arrays["ring_normals"][out_index])
            require(np.allclose(np.abs(dots), 1.0, rtol=0, atol=1e-12), "cache_ring_normals")
    return dict(status="PASS", exact_frames=len(arrays["time_ps"]), accepted_sites_sha256=expected_sha256)


def extract_selected_xtc(gro, xtc, row, explicit_times_ps, accepted_sites,
                         label_sha256, xtc_sha256, accepted_sites_sha256):
    """Bounded technical replay API (at most 32 explicit times), not population extraction.

    Not called during this implementation's parent-GRO tests. No random poses,
    scientific rates or protocol selection is performed here.
    """
    requested = [float(t) for t in explicit_times_ps]
    require(0 < len(requested) <= 32 and requested == sorted(set(requested)), "explicit_times_required_max32")
    require(all(10000 <= t <= 600000 and t % 100 == 0 for t in requested), "registered_100ps_grid")
    require(sha(gro) == label_sha256 and sha(xtc) == xtc_sha256, "source_hash")
    require(sha(accepted_sites) == accepted_sites_sha256, "accepted_cache_hash")
    H, raw = frozen_modules_cached()
    raw.check_row(H, row)
    require(row["composition"] == "X24Y08" and row["n_WFD"] == 24 and row["n_WDF"] == 8,
            "scope_CI24_or_C12_X24Y08_only")
    with np.load(accepted_sites, allow_pickle=False) as accepted:
        require(str(accepted["run_id"]) == row["run_id"], "cache_run_id")
        require(str(accepted["label_gro_sha256"]) == label_sha256
                and str(accepted["xtc_sha256"]) == xtc_sha256, "cache_source_hash_binding")
    reader = H.MixedFrameReader(gro, row["species"], row["configuration"], models=("M3",))
    metadata = topology_metadata(reader)
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    frames, times, steps, state = [], [], [], {}
    before = (Path(xtc).stat().st_size, Path(xtc).stat().st_mtime_ns)
    started = time.perf_counter()
    processing_seconds = 0.0
    for t, step, frame in raw.native_frames(H, np, XTCFile, [xtc], reader, 10000, state):
        if t in requested:
            box = raw.box_lengths(H, np, frame, t)
            processing_started = time.perf_counter()
            frames.append(extract_frame(reader, metadata, frame.x, box))
            processing_seconds += time.perf_counter() - processing_started
            times.append(t)
            steps.append(step)
        if t >= requested[-1]:
            break
    require(times == requested, "explicit_times_not_all_found")
    require(before == (Path(xtc).stat().st_size, Path(xtc).stat().st_mtime_ns), "xtc_changed_during_read")
    arrays = assemble(metadata, frames, times, steps)
    replay = verify_saved_frames(arrays, accepted_sites, accepted_sites_sha256)
    return arrays, dict(replay=replay, seconds=time.perf_counter() - started,
                        coordinate_processing_seconds=processing_seconds,
                        native_frames_decoded=state["decoded"], source_run_id=row["run_id"])


def save_technical_bundle(out, arrays, source, checks):
    out = Path(out)
    require(not out.exists(), "output_exists_no_overwrite")
    out.mkdir(parents=True)
    path = out / "COORDINATES.npz"
    np.savez_compressed(path, **arrays)
    manifest = dict(schema=SCHEMA, status="TECHNICAL_ONLY", source_run_id=source["run_id"],
                    configuration=source["configuration"], arrays_file=path.name,
                    arrays_sha256=sha(path), source=source, checks=checks,
                    frozen_reader_sha256=PINS,
                    metadata=dict(coordinate_units="nm", time_units="ps",
                                  whole_reconstruction="frozen bonds plus minimum-image whole_molecule",
                                  com_definition="all_atoms_topology_mass_weighted",
                                  mass_units="dalton", pair_selection="not_applied",
                                  contact_definition="any mapped SC bead pair <= 0.60 nm with MIC",
                                  mask_encoding="bit 1<<(2*row_slot+column_slot); row is focal",
                                  molecule_index_base=0, atom_index_base=0,
                                  excluded_volume_model="not_selected_not_evaluated",
                                  randomized_poses=0, population_outputs=False,
                                  production_cache_replay=(checks.get("replay", {}).get("status")
                                                           or "NOT_TESTED_PARENT_SNAPSHOT_ONLY")))
    (out / "COORDINATE_MANIFEST.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--technical-gro", required=True, type=Path)
    ap.add_argument("--configuration", choices=("AA-C", "AA-F"), required=True)
    ap.add_argument("--source-run-id", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--xtc", type=Path)
    ap.add_argument("--explicit-times-ps", type=float, nargs="+")
    ap.add_argument("--runs-json", type=Path)
    ap.add_argument("--accepted-sites", type=Path)
    ap.add_argument("--identity-json", type=Path)
    args = ap.parse_args(argv)
    H, _ = frozen_modules_cached()
    if args.xtc is not None:
        require(all((args.explicit_times_ps, args.runs_json, args.accepted_sites, args.identity_json)),
                "xtc_requires_explicit_times_runs_cache_identity")
        table = json.loads(args.runs_json.read_text())
        rows = [r for r in table["runs"] if r["run_id"] == args.source_run_id]
        require(len(rows) == 1 and rows[0]["configuration"] == args.configuration, "run_row_identity")
        identity = json.loads(args.identity_json.read_text())
        require(identity["run_id"] == args.source_run_id and identity["role"] == "production", "identity_run_role")
        require(identity["reader_sha256"] == PINS, "identity_reader_pins")
        inputs = identity["inputs"]
        require(len(inputs["xtc"]) == 1, "single_segment_only")
        arrays, checks = extract_selected_xtc(
            args.technical_gro, args.xtc, rows[0], args.explicit_times_ps, args.accepted_sites,
            inputs["label_gro"]["sha256"], inputs["xtc"][0]["sha256"],
            identity["arrays_sha256"]["SITE_FRAMES_100PS.npz"])
        source = dict(run_id=args.source_run_id, configuration=args.configuration,
                      role="bounded_production_coordinate_replay_technical_only",
                      label_gro=str(args.technical_gro.resolve()), label_gro_sha256=sha(args.technical_gro),
                      xtc=str(args.xtc.resolve()), xtc_sha256=sha(args.xtc),
                      accepted_sites=str(args.accepted_sites.resolve()), accepted_sites_sha256=sha(args.accepted_sites),
                      identity_json=str(args.identity_json.resolve()), identity_json_sha256=sha(args.identity_json),
                      runs_json=str(args.runs_json.resolve()), runs_json_sha256=sha(args.runs_json),
                      explicit_times_ps=args.explicit_times_ps)
        save_technical_bundle(args.out, arrays, source, checks)
        print(json.dumps(dict(status="TECHNICAL_ONLY", manifest=str(args.out / "COORDINATE_MANIFEST.json"),
                              checks=checks, scientific_population_outputs=False)))
        return
    require(not any((args.explicit_times_ps, args.runs_json, args.accepted_sites, args.identity_json)),
            "partial_xtc_arguments")
    reader = H.MixedFrameReader(args.technical_gro, ["WFD"] * 24 + ["WDF"] * 8, args.configuration)
    meta = topology_metadata(reader)
    xyz = np.asarray([a["position_nm"] for a in reader.atoms])
    started = time.perf_counter()
    frame = extract_frame(reader, meta, xyz, np.asarray(reader.initial_box[:3]))
    elapsed = time.perf_counter() - started
    arrays = assemble(meta, [frame], [0.0], [0])
    source = dict(run_id=args.source_run_id, configuration=args.configuration,
                  role="parent_npt_technical_snapshot_not_production", label_gro=str(args.technical_gro.resolve()),
                  label_gro_sha256=sha(args.technical_gro), time_axis="technical_zero_not_production")
    manifest = save_technical_bundle(args.out, arrays, source,
                                    dict(frozen_vs_independent_original_masks="PASS", extraction_seconds=elapsed))
    print(json.dumps(dict(status=manifest["status"], manifest=str(args.out / "COORDINATE_MANIFEST.json"),
                          extraction_seconds=elapsed, scientific_population_outputs=False)))


if __name__ == "__main__":
    main()
