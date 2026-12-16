#!/usr/bin/env python3
"""Fixed G4 N32 AA bridge successor: frozen projection, chunks, small summaries.

The adapter is unchanged. This file only selects the approved fixed windows,
transports frames with resumable chunks, and summarizes the resulting arrays.
All time units are ps. No sampling or AA-CG compatibility PASS is produced.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ADAPTER_PATH = Path(os.environ.get("G4AA_READER_PATH", str(HERE.parent / "aa_bridge_read.py"))).resolve()
sys.path.insert(0, str(ADAPTER_PATH.parent))
import aa_bridge_read as adapter

BIN_PATH = ADAPTER_PATH.parent.parent / "MONO_AA_CG/mono_bin_contract.py"
BIN_SHA = "3498379738871f0ffa443ae3f87f2f63a919a2ea14607172688e6af897ce978f"
N = 32
CUTOFFS = (0.60, 0.55, 0.65)
WINDOWS = {
    "main": (10000., 300000., True),
    "half_1": (10000., 155000., False), "half_2": (155000., 300000., True),
    "block_1": (10000., 82500., False), "block_2": (82500., 155000., False),
    "block_3": (155000., 227500., False), "block_4": (227500., 300000., True),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def atomic_npz(path, values):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **values)
    tmp.replace(path)


def bins_module():
    require(sha(BIN_PATH) == BIN_SHA, "frozen_bin_source_changed")
    name = "g4aa_fixed_bins"
    spec = importlib.util.spec_from_file_location(name, BIN_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def selection(times, window):
    lo, hi, final_inclusive = window
    times = np.asarray(times)
    return (times >= lo) & ((times <= hi) if final_inclusive else (times < hi))


@lru_cache(maxsize=1024)
def independent_random_expectation(a, b):
    if not a + b:
        return None
    return math.fsum(math.comb(a, j) * math.comb(N - 1 - a, b - j) / math.comb(N - 1, b)
                     * j / (a + b - j)
                     for j in range(max(0, a + b - (N - 1)), min(a, b) + 1))


def independent_sites(sites, keys, offsets):
    """Rebuild partner identities from residue-pair keys, without frozen math."""
    frame_count = len(sites)
    require(sites.shape == (frame_count, N, 7), "independent_sites_shape")
    max_error = 0.
    for fi in range(frame_count):
        sets = [[set(), set()] for _ in range(N)]
        count = np.zeros(N, dtype=np.int64)
        frame_keys = keys[offsets[fi]:offsets[fi + 1]]
        require(len(np.unique(frame_keys)) == len(frame_keys), "duplicate_residue_keys")
        for key in frame_keys:
            left, right = divmod(int(key), 2 * N)
            li, ls = divmod(left, 2)
            ri, rs = divmod(right, 2)
            require(0 <= li < N and 0 <= ri < N and li != ri, "external_partner_key_invalid")
            sets[li][ls].add(ri)
            sets[ri][rs].add(li)
            count[li] += 1
            count[ri] += 1
        for mi, (first, second) in enumerate(sets):
            a, b, shared, union = len(first), len(second), len(first & second), len(first | second)
            expected = independent_random_expectation(a, b)
            value = np.asarray([a, b, shared, union, count[mi],
                                shared / union if union else np.nan,
                                expected if expected is not None else np.nan])
            require(np.array_equal(np.isnan(value), np.isnan(sites[fi, mi])), "independent_nan_mismatch")
            difference = float(np.max(np.abs(np.nan_to_num(value) - np.nan_to_num(sites[fi, mi]))))
            require(difference < 1e-12, "independent_partner_array_mismatch")
            max_error = max(max_error, difference)
    return max_error


def transport(reader, xtc, output, identity, chunk_frames=128):
    """Resume only committed complete chunks; preserve unfinished evidence."""
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    output.mkdir(parents=True, exist_ok=True)
    index_path = output / "READ_RESULT.json"
    index = {"source_identity": identity, "chunks": [], "selected_frames": 0,
             "transport_complete": False, "selection": {"stride": 1, "begin_ps": 10000., "end_ps": 300000.},
             "fields": {"geometry": adapter.GEOMETRY_FIELDS, "site": adapter.SITE_FIELDS,
                        "chemical": adapter.CHEMICAL_FIELDS}, "mapping_models": ["M2", "M3"],
             "contact_cutoffs_nm": list(CUTOFFS), "n_peptides": N}
    if index_path.exists():
        index = json.loads(index_path.read_text())
        require(index["source_identity"] == identity, "resume_source_identity_changed")
        for chunk in index["chunks"]:
            require(sha(output / chunk["path"]) == chunk["sha256"], "committed_chunk_changed")
        if index["transport_complete"]:
            return index
    else:
        atomic_json(index_path, index)
    skip_through = index["chunks"][-1]["last_time_ps"] if index["chunks"] else -math.inf
    rows = []
    decoded, previous_time, previous_step = 0, None, None
    source_stat = xtc.stat()
    selected_times = []
    for chunk in index["chunks"]:
        with np.load(output / chunk["path"], allow_pickle=False) as data:
            selected_times.extend(data["time_ps"].tolist())

    def flush():
        if not rows:
            return
        data = {"time_ps": np.asarray([r[0] for r in rows]), "step": np.asarray([r[1] for r in rows]),
                "box_nm": np.asarray([r[2] for r in rows]), "chemical": np.asarray([r[3]["chemical"] for r in rows]),
                "geometry_fields": np.asarray(adapter.GEOMETRY_FIELDS), "site_fields": np.asarray(adapter.SITE_FIELDS),
                "chemical_fields": np.asarray(adapter.CHEMICAL_FIELDS)}
        for model in reader.models:
            data[model + "_geometry"] = np.asarray([r[3]["mappings"][model]["geometry"] for r in rows])
            for cutoff in CUTOFFS:
                key = f"{cutoff:.2f}"
                stem = model + "_r" + key.replace(".", "p")
                records = [r[3]["mappings"][model]["contacts"][key] for r in rows]
                data[stem + "_sites"] = np.asarray([r[0] for r in records])
                data[stem + "_residue_key_offsets"] = np.cumsum([0] + [len(r[1]) for r in records])
                data[stem + "_residue_keys"] = np.concatenate([r[1] for r in records])
        target = output / f"frames_{len(index['chunks']):05d}.npz"
        # An uncommitted last file can result from interruption between the NPZ
        # rename and index commit. Preserve it before recomputing that chunk.
        if target.exists():
            target.rename(target.with_name(target.name + ".uncommitted_" + str(time.time_ns())))
        atomic_npz(target, data)
        index["chunks"].append({"path": target.name, "sha256": sha(target), "frames": len(rows),
                                "first_time_ps": rows[0][0], "last_time_ps": rows[-1][0]})
        index["selected_frames"] += len(rows)
        atomic_json(index_path, index)
        rows.clear()

    with XTCFile(str(xtc), "r") as stream:
        for frame in stream:
            decoded += 1
            t, step = float(frame.time), int(frame.step)
            require(math.isfinite(t) and (previous_time is None or t > previous_time), "XTC_times_not_increasing")
            require(previous_step is None or step > previous_step, "XTC_steps_not_increasing")
            previous_time, previous_step = t, step
            require(frame.x.shape in ((reader.total_atoms, 3), (reader.peptide_atoms, 3)), "XTC_atom_layout")
            if t > 300000.:
                break
            if t < 10000. or t <= skip_through:
                continue
            box = np.asarray(frame.box, dtype=float)
            require(np.max(np.abs(box - np.diag(np.diag(box)))) < 1e-7, "noncubic_XTC")
            lengths = np.diag(box)
            rows.append((t, step, lengths.copy(), reader.frame(frame.x, lengths, CUTOFFS)))
            selected_times.append(t)
            if len(rows) >= chunk_frames:
                flush()
    flush()
    after = xtc.stat()
    require((source_stat.st_size, source_stat.st_mtime_ns) == (after.st_size, after.st_mtime_ns), "XTC_changed_during_read")
    require(index["selected_frames"] > 0, "no_main_window_frames")
    intervals = np.diff(selected_times)
    index.update({"transport_complete": True, "decoded_frames_last_invocation": decoded,
                  "first_selected_time_ps": selected_times[0], "last_selected_time_ps": selected_times[-1],
                  "expected_main_frames_at_10ps": 29001, "observed_intervals": int(len(intervals)),
                  "intervals_not_10ps": int(np.count_nonzero(np.abs(intervals - 10.) > 0.01)),
                  "full_fixed_window_at_10ps": bool(len(selected_times) == 29001 and
                      abs(selected_times[0] - 10000.) < 0.01 and abs(selected_times[-1] - 300000.) < 0.01 and
                      np.all(np.abs(intervals - 10.) <= 0.01))})
    atomic_json(index_path, index)
    return index


def finite_average(values):
    values = np.asarray(values)
    valid = np.isfinite(values)
    return float(values[valid].mean()) if valid.any() else None


def distribution_support(counts, column, grid, bins):
    """Expose frozen under/overflow bins rather than silently renormalizing."""
    contract = bins._contract(grid)
    lower = upper = 0
    if column.name == "d":
        lower, upper = int(counts[0]), int(counts[-1])
    elif column.name == "theta_bbb":
        lower, upper = int(counts[0]), int(counts[-1])
    elif column.name in ("d_phi_a", "d_phi_b"):
        joint = counts.reshape(contract.d_joint.n_bins, contract.phi.n_bins)
        lower, upper = int(joint[0].sum()), int(joint[-1].sum())
    return {"records_including_underflow_overflow": int(counts.sum()),
            "linear_underflow_records": lower, "linear_overflow_records": upper,
            "periodic_angles_have_no_outside_sector": True}


def summarize(arrays, output, index, sequence, configuration, source_identity):
    """Independent key reconstruction and descriptive, equal-frame summaries."""
    bins = bins_module()
    output.mkdir(parents=True, exist_ok=True)
    acc = {}
    hist = {}
    checks = {"checked_frames": 0, "checked_peptide_records_per_mapping_cutoff": 0,
              "max_independent_site_difference": 0., "all_checks_match": True}
    for name in WINDOWS:
        acc[name] = {"frames": 0, "chemical_sums": np.zeros(2), "mappings": {},
                     "volume_sum": 0., "volume_squared_sum": 0., "volume_min": math.inf, "volume_max": -math.inf,
                     "edge_sum": np.zeros(3), "edge_min": np.full(3, math.inf), "edge_max": np.full(3, -math.inf),
                     "concentration_sum": np.zeros(4)}
        for model in ("M2", "M3"):
            acc[name]["mappings"][model] = {"geometry_sums": np.zeros(4), "contacts": {}}
            for cutoff in CUTOFFS:
                key = f"{cutoff:.2f}"
                acc[name]["mappings"][model]["contacts"][key] = {
                    "site_frame_sums": np.zeros(7), "site_defined_frames": np.zeros(7, dtype=np.int64),
                    "covered_geometry_sums": np.zeros(4), "covered_geometry_frames": 0,
                    "covered_peptide_frames": 0, "frames_with_O": 0, "frames_without_O": 0,
                    "coverage_min": 1., "coverage_max": 0.}
            for grid in bins.GRID_NAMES:
                meta = bins.contract_metadata(grid)
                for column in meta.columns:
                    prefix = f"{name}__{model}__{grid}__{column.name}"
                    hist[prefix + "__all_count"] = np.zeros(column.n_bins, dtype=np.int64)
                    for cutoff in CUTOFFS:
                        stem = prefix + "__r" + f"{cutoff:.2f}".replace(".", "p")
                        hist[stem + "__covered_count"] = np.zeros(column.n_bins, dtype=np.int64)
                        hist[stem + "__site_finite_count"] = np.zeros((column.n_bins, 7), dtype=np.int64)
                        hist[stem + "__site_sum"] = np.zeros((column.n_bins, 7))
    for chunk in index["chunks"]:
        path = arrays / chunk["path"]
        require(sha(path) == chunk["sha256"], "summary_chunk_changed")
        with np.load(path, allow_pickle=False) as saved:
            data = {key: saved[key] for key in saved.files}
        times = data["time_ps"]
        require(data["box_nm"].shape == (len(times), 3) and np.isfinite(data["box_nm"]).all()
                and (data["box_nm"] > 0).all(), "box_array_invalid")
        require(np.isfinite(data["chemical"]).all(), "chemical_nonfinite")
        checks["checked_frames"] += len(times)
        for model in ("M2", "M3"):
            geometry = data[model + "_geometry"]
            require(geometry.shape == (len(times), N, 4) and np.isfinite(geometry).all(), "geometry_array_invalid")
            encoded = {}
            for grid in bins.GRID_NAMES:
                flat = geometry.reshape(-1, 4)
                result = bins.encode_seven_readouts(d_nm=flat[:, 0], phi_a_deg=flat[:, 1],
                    phi_b_deg=flat[:, 2], theta_bbb_deg=flat[:, 3], grid=grid)
                encoded[grid] = np.asarray(result.rows).reshape(len(times), N, 7)
            for cutoff in CUTOFFS:
                key = f"{cutoff:.2f}"
                stem = model + "_r" + key.replace(".", "p")
                sites = data[stem + "_sites"]
                error = independent_sites(sites, data[stem + "_residue_keys"], data[stem + "_residue_key_offsets"])
                checks["max_independent_site_difference"] = max(checks["max_independent_site_difference"], error)
                checks["checked_peptide_records_per_mapping_cutoff"] += len(times) * N
                for name, window in WINDOWS.items():
                    mask = selection(times, window)
                    if not mask.any():
                        continue
                    current, geo = sites[mask], geometry[mask]
                    a = acc[name]["mappings"][model]["contacts"][key]
                    covered = current[:, :, 3] > 0
                    coverage = covered.mean(axis=1)
                    a["covered_peptide_frames"] += int(covered.sum())
                    a["frames_with_O"] += int(covered.any(axis=1).sum())
                    a["frames_without_O"] += int((~covered.any(axis=1)).sum())
                    a["coverage_min"] = min(a["coverage_min"], float(coverage.min()))
                    a["coverage_max"] = max(a["coverage_max"], float(coverage.max()))
                    for col in range(7):
                        frame_means = [finite_average(frame[:, col]) for frame in current]
                        good = [value for value in frame_means if value is not None]
                        a["site_frame_sums"][col] += math.fsum(good)
                        a["site_defined_frames"][col] += len(good)
                    for frame_geo, frame_cover in zip(geo, covered):
                        if frame_cover.any():
                            a["covered_geometry_sums"] += frame_geo[frame_cover].mean(axis=0)
                            a["covered_geometry_frames"] += 1
                    for grid, categories in encoded.items():
                        cats = categories[mask].reshape(-1, 7)
                        values = current.reshape(-1, 7)
                        for ci, column in enumerate(bins.contract_metadata(grid).columns):
                            prefix = f"{name}__{model}__{grid}__{column.name}"
                            hstem = prefix + "__r" + key.replace(".", "p")
                            labels = cats[:, ci]
                            np.add.at(hist[hstem + "__covered_count"], labels[covered.ravel()], 1)
                            for si in range(7):
                                finite = np.isfinite(values[:, si])
                                np.add.at(hist[hstem + "__site_finite_count"][:, si], labels[finite], 1)
                                np.add.at(hist[hstem + "__site_sum"][:, si], labels[finite], values[finite, si])
            for name, window in WINDOWS.items():
                mask = selection(times, window)
                if not mask.any():
                    continue
                acc[name]["mappings"][model]["geometry_sums"] += geometry[mask].mean(axis=1).sum(axis=0)
                for grid, categories in encoded.items():
                    for ci, column in enumerate(bins.contract_metadata(grid).columns):
                        prefix = f"{name}__{model}__{grid}__{column.name}"
                        np.add.at(hist[prefix + "__all_count"], categories[mask, :, ci].ravel(), 1)
        for name, window in WINDOWS.items():
            mask = selection(times, window)
            acc[name]["frames"] += int(mask.sum())
            if mask.any():
                acc[name]["chemical_sums"] += data["chemical"][mask].mean(axis=1).sum(axis=0)
                edges = data["box_nm"][mask]
                volumes = np.prod(edges, axis=1)
                acc[name]["volume_sum"] += float(volumes.sum())
                acc[name]["volume_squared_sum"] += float(np.square(volumes).sum())
                acc[name]["volume_min"] = min(acc[name]["volume_min"], float(volumes.min()))
                acc[name]["volume_max"] = max(acc[name]["volume_max"], float(volumes.max()))
                acc[name]["edge_sum"] += edges.sum(axis=0)
                acc[name]["edge_min"] = np.minimum(acc[name]["edge_min"], edges.min(axis=0))
                acc[name]["edge_max"] = np.maximum(acc[name]["edge_max"], edges.max(axis=0))
                concentrations = np.asarray([32., source_identity["ion_counts"]["Na"], source_identity["ion_counts"]["Cl"], min(source_identity["ion_counts"].values())])[None, :] / (0.602214076 * volumes[:, None]) * 1000.
                acc[name]["concentration_sum"] += concentrations.sum(axis=0)
    summaries = {}
    for name, a in acc.items():
        nf = a["frames"]
        row = {"window_ps": list(WINDOWS[name][:2]), "final_endpoint_inclusive": WINDOWS[name][2],
               "frames": nf, "peptide_frames": nf * N,
               "chemical_mean_all": {k: float(v / nf) if nf else None for k, v in zip(adapter.CHEMICAL_FIELDS, a["chemical_sums"])},
               "actual_box_environment": {
                   "counts": {"peptides": 32, **source_identity["ion_counts"], "salt_pairs": min(source_identity["ion_counts"].values())},
                   "volume_nm3": {"mean": a["volume_sum"] / nf if nf else None,
                       "min": a["volume_min"] if nf else None, "max": a["volume_max"] if nf else None,
                       "population_sd": math.sqrt(max(0., a["volume_squared_sum"] / nf - (a["volume_sum"] / nf) ** 2)) if nf else None},
                   "box_edges_nm_xyz": {"mean": (a["edge_sum"] / nf).tolist() if nf else None,
                       "min": a["edge_min"].tolist() if nf else None, "max": a["edge_max"].tolist() if nf else None},
                   "mean_concentration_mM": {k: float(v / nf) if nf else None
                       for k, v in zip(("peptides", "Na", "Cl", "salt_pairs"), a["concentration_sum"])},
                   "concentration_operation": "equal-frame mean of count/(0.602214076*actual_frame_volume_nm3)*1000"},
               "mappings": {}}
        for model, m in a["mappings"].items():
            mapped_row = {"geometry_mean_all": {k: float(v / nf) if nf else None for k, v in zip(adapter.GEOMETRY_FIELDS, m["geometry_sums"])},
                          "contacts": {}, "distribution_support": {}}
            for key, c in m["contacts"].items():
                mapped_row["contacts"][key] = {
                    "means_equal_peptide_within_frame_then_equal_defined_frame": {
                        k: float(v / count) if count else None
                        for k, v, count in zip(adapter.SITE_FIELDS, c["site_frame_sums"], c["site_defined_frames"])},
                    "defined_frames_by_field": dict(zip(adapter.SITE_FIELDS, map(int, c["site_defined_frames"]))),
                    "covered_geometry_mean_equal_frame": {k: float(v / c["covered_geometry_frames"]) if c["covered_geometry_frames"] else None
                        for k, v in zip(adapter.GEOMETRY_FIELDS, c["covered_geometry_sums"])},
                    "O_covered_peptide_frames": c["covered_peptide_frames"], "O_defined_frames": c["frames_with_O"],
                    "O_undefined_frames": c["frames_without_O"],
                    "O_peptide_frame_coverage": c["covered_peptide_frames"] / (nf * N) if nf else None,
                    "O_frame_coverage_min": c["coverage_min"] if nf else None,
                    "O_frame_coverage_max": c["coverage_max"] if nf else None}
            for grid in bins.GRID_NAMES:
                support = {}
                for column in bins.contract_metadata(grid).columns:
                    prefix = f"{name}__{model}__{grid}__{column.name}"
                    counts = hist[prefix + "__all_count"]
                    require(int(counts.sum()) == nf * N, "geometry_histogram_record_loss")
                    support[column.name] = distribution_support(counts, column, grid, bins)
                    for key, c in m["contacts"].items():
                        hstem = prefix + "__r" + key.replace(".", "p")
                        require(int(hist[hstem + "__covered_count"].sum()) == c["covered_peptide_frames"],
                                "covered_histogram_record_loss")
                mapped_row["distribution_support"][grid] = support
            row["mappings"][model] = mapped_row
        summaries[name] = row
    atomic_npz(output / "DISTRIBUTIONS.npz", hist)
    check_report = {"status": "INDEPENDENT_ARRAY_CHECK_COMPLETED", **checks,
                    "checks": ["residue_keys_to_partner_sets", "n1_n2_I_U_A_O_reconstruction",
                               "conditional_hypergeometric_random_expectation", "U_n1_plus_n2_minus_I",
                               "same_peptide_same_frame_geometry", "committed_chunk_sha", "histogram_record_conservation"],
                    "independence_scope": "independent array reconstruction, not independent AA mapping or physical validation"}
    atomic_json(output / "ARRAY_CHECK.json", check_report)
    atomic_json(output / "SOURCE_IDENTITY.json", source_identity)
    metadata = {grid: bins.contract_metadata(grid)._asdict() for grid in bins.GRID_NAMES}
    atomic_json(output / "BIN_CONTRACT.json", {"source_sha256": BIN_SHA, "grids": metadata,
        "conditional_statistics": "same-peptide-frame integer counts and sums; raw O NaN excluded only from O statistics",
        "underflow_overflow": "frozen linear bins retain distinct underflow and overflow; no dropped out-of-range records"})
    result = {"status": "FIXED_TERM_READOUT_COMPLETED", "readout_complete": True,
              "UTC": datetime.now(timezone.utc).isoformat(), "sequence": sequence, "configuration": configuration,
              "n_peptides": N, "production_ns": 300, "sampling_status": "NOT_ASSESSED", "AA_CG_compatibility": "UNKNOWN",
              "frame_transport": {k: index[k] for k in ("selected_frames", "first_selected_time_ps", "last_selected_time_ps",
                  "expected_main_frames_at_10ps", "observed_intervals", "intervals_not_10ps", "full_fixed_window_at_10ps")},
              "windows": summaries, "units": {"distance": "nm", "angles": "degree", "time": "ps"},
              "aggregation": "single-run empirical equal-frame summaries; N32 molecules and frames are not independent runs",
              "geometry_angle_means": "arithmetic angle means are descriptive; interpretation uses the saved periodic distributions",
              "distributions": {"path": "DISTRIBUTIONS.npz", "sha256": sha(output / "DISTRIBUTIONS.npz"),
                  "keys": len(hist), "conditional_readout_scope": "empirical counts/sums in frozen geometry bins, no causal mediation"},
              "sources": "SOURCE_IDENTITY.json", "array_check": "ARRAY_CHECK.json"}
    # This is the only completion marker, committed after every small result.
    atomic_json(output / "RUN_SUMMARY.json", result)
    return result


def run(gro, peptide_itp, xtc, out, sequence, configuration, source_manifest=None, chunk_frames=128, run_dir=None,
        allow_short_test=False):
    paths = {"gro": Path(gro).resolve(), "peptide_itp": Path(peptide_itp).resolve(), "xtc": Path(xtc).resolve()}
    require(sequence in ("KWW", "WKW") and configuration in ("AA-C", "AA-F"), "approved_scope_only")
    require(type(chunk_frames) is int and chunk_frames > 0, "chunk_frames_invalid")
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    lock = out / ".science_successor.lock"
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        # Reclaim a dead local process lock; never run two readers on one output.
        existing = json.loads(lock.read_text())
        try:
            os.kill(existing["pid"], 0)
        except ProcessLookupError:
            lock.rename(out / ("dead_process_lock_" + str(time.time_ns()) + ".json"))
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        else:
            raise RuntimeError("science_successor_already_running")
    os.write(fd, json.dumps({"pid": os.getpid(), "UTC": datetime.now(timezone.utc).isoformat()}).encode())
    os.close(fd)
    try:
        reader = adapter.FrameReader(paths["gro"], paths["peptide_itp"], sequence, configuration, N)
        config = adapter.build.CONFIG[configuration]
        counts = {"Na": sum(a["resname"] == config["positive"] for a in reader.atoms),
                  "Cl": sum(a["resname"] == config["negative"] for a in reader.atoms)}
        require(counts == {"Na": 19, "Cl": 51}, "N32_ion_identity_or_count_changed")
        identity = {"sequence": sequence, "configuration": configuration, "n_peptides": N,
            "engineering_fixture": bool(allow_short_test), "ion_counts": counts,
            "run_directory": str(Path(run_dir).resolve()) if run_dir else None,
            "run_id": Path(run_dir).name if run_dir else None,
            "inputs": {key: {"path": str(path), "sha256": sha(path)} for key, path in paths.items()},
            "adapter_path": str(ADAPTER_PATH), "adapter_sha256": sha(ADAPTER_PATH),
            "successor_sha256": sha(Path(__file__)), "bin_contract_sha256": BIN_SHA,
            "source_pins": reader.source_pins}
        if source_manifest:
            path = Path(source_manifest).resolve()
            identity["worker_source_manifest"] = {"path": str(path), "sha256": sha(path)}
        summary = out / "SMALL_RESULTS/RUN_SUMMARY.json"
        if summary.exists():
            prior = json.loads((summary.parent / "SOURCE_IDENTITY.json").read_text())
            require(prior == identity, "completed_source_identity_changed")
            return json.loads(summary.read_text())
        index = transport(reader, paths["xtc"], out / "arrays", identity, chunk_frames)
        require(allow_short_test or index["full_fixed_window_at_10ps"], "production_fixed_window_or_10ps_frames_incomplete")
        return summarize(out / "arrays", out / "SMALL_RESULTS", index, sequence, configuration, identity)
    except Exception as error:
        atomic_json(out / ("READ_EXCEPTION_" + str(time.time_ns()) + ".json"), {
            "UTC": datetime.now(timezone.utc).isoformat(), "type": type(error).__name__, "message": str(error),
            "status": "READ_EXCEPTION_PRESERVED_NO_SCIENTIFIC_COMPLETION"})
        raise
    finally:
        lock.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--source-manifest", type=Path)
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--peptide-itp", type=Path, required=True)
    parser.add_argument("--xtc", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sequence", choices=["KWW", "WKW"], required=True)
    parser.add_argument("--configuration", choices=["AA-C", "AA-F"], required=True)
    parser.add_argument("--chunk-frames", type=int, default=128)
    args = parser.parse_args()
    result = run(args.gro, args.peptide_itp, args.xtc, args.out, args.sequence, args.configuration,
                 args.source_manifest, args.chunk_frames, args.run_dir)
    print(json.dumps({k: result[k] for k in ("status", "readout_complete", "sequence", "configuration", "sampling_status")}))


if __name__ == "__main__":
    main()
