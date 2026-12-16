#!/usr/bin/env python3
"""AA reader for mixed WFD/WDF boxes: validate / canary / full (the reader program of the first hetero pack, HETERO_AA24_CG6_20261110, with the sequence names replaced).

read_hetaa.py --run-dir DIR --run-id RID --runs-json RUNS.json --mode (validate|canary|full) --out OUT
              [--xtc FILE] [--until-ns X]

Saves raw arrays and technical quantities only. No mean, proportion, count table or
histogram of a contact or per-peptide quantity is computed, printed or written here.

  validate  input checks only                                   -> OUT/READER_VALIDATE.json
  canary    validate, then the full read path on 10 ns..X of a
            frozen snapshot; technical quantities only          -> OUT/CANARY.json
  full      validate, then 10.0 ns..expected_ns (rehearsal 12)  -> OUT/SCIENCE/, OUT/READ_TECHNICAL.json

Exit codes: 0 pass; 41 R_LIB; 42 R_ANALYSIS; 43 GUARD (+ OUT/GUARD.json); 44 M_IDENTITY;
45 M_FRAMES; 46 M_NUMERIC; 47 (any other code) M_UNCLEAR.

Contact definition (unchanged): M3 projection, 0.60 nm, frozen kernel. Keys are saved on
the 0.1 ns grid in the encoding of the signed SAMPLED_EVENTS600.npz. Single thread.
Labels come from DIR/npt.gro (DIR/md.gro if absent); the trajectory is DIR/md.xtc or --xtc.
--until-ns ends the window early (canary: default is the last frame of the snapshot).
"""
import os
import sys

sys.dont_write_bytecode = True
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_name, "1")          # single-threaded reader; the driver's own setting wins

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
MODEL, CUTOFF_NM = "M3", 0.60
BEGIN_PS, FRAME_PS, SAMPLE_PS, DT_PS = 10000., 10., 100., 0.002
REPORT = {"validate": "READER_VALIDATE.json", "canary": "CANARY.json", "full": "READ_TECHNICAL.json"}
SITE_ARRAYS, BOX_ARRAYS, IDENTITY = "SITE_FRAMES_100PS.npz", "BOX_10PS.npz", "IDENTITY.json"
R_LIB, R_ANALYSIS, M_UNCLEAR = 41, 42, 47


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def save_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=1, allow_nan=False) + "\n")
    tmp.replace(path)


def save_npz(path, arrays):
    import numpy as np
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    tmp.replace(path)


def libraries():
    """numpy, scipy, MDAnalysis and the pinned frozen closure. Any failure here is R_LIB."""
    import numpy  # noqa: F401
    import scipy.spatial  # noqa: F401
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import hetero_adapter as H
    H.load()
    return H, XTCFile


def run_row(H, runs_json, run_id):
    try:
        table = json.loads(Path(runs_json).read_text())
    except (OSError, ValueError) as failure:
        raise H.IdentityError("runs_json_unreadable", error=type(failure).__name__) from None
    rows = [r for r in table.get("runs", []) if r.get("run_id") == run_id]
    if len(rows) != 1:
        raise H.IdentityError("run_id_not_unique_in_runs_json", matches=len(rows))
    declared = {k: tuple(v) for k, v in table.get("site_residues", {}).items()}
    if any(declared.get(s) != H.SITE_RESIDUES[s] for s in set(rows[0].get("species", [])) & set(H.SITE_RESIDUES)):
        raise H.IdentityError("site_residues_ne_reader")
    return rows[0]


def check_row(H, row):
    species = row.get("species")
    ok = (row.get("arm") == "AA" and row.get("configuration") in ("AA-C", "AA-F") and isinstance(species, list)
          and row.get("N") == len(species) == 32 and set(species) <= set(H.SITE_RESIDUES)
          and species == ["WFD"] * row.get("n_WFD", -1) + ["WDF"] * row.get("n_WDF", -1)
          and isinstance(row.get("expected_ns"), (int, float)))
    if not ok:
        raise H.IdentityError("runs_row_scope_or_species_order")


def same_native_state(H, np, a, b):
    """A segment may start with the previous segment's last frame: one observation, not two (read_cont600.boundary_equal)."""
    limit = 1 / float(a.prec) + 1 / float(b.prec)
    ok = int(a.step) == int(b.step) and a.x.shape == b.x.shape and np.array_equal(a.box, b.box)
    if ok:
        delta = np.asarray(a.x, dtype=float) - np.asarray(b.x, dtype=float)
        box = np.diag(np.asarray(a.box, dtype=float))
        delta -= box * np.round(delta / box)
        ok = float(np.max(np.abs(delta))) <= limit + np.finfo(np.float32).eps * float(np.max(box))
    if not ok:
        raise H.FramesError("xtc_boundary_duplicate_differs", time_ps=float(a.time))


def native_frames(H, np, XTCFile, paths, reader, first_time_max, state):
    """Frames on the native 10 ps grid, in order: t = 10 k ps, step = t / 0.002, fixed atom layout."""
    expected = previous = atoms = None
    state.update(decoded=0, boundary_duplicates=0, xtc_atoms=None)
    for file_index, path in enumerate(paths):
        try:
            stream = XTCFile(str(path), "r")
        except Exception as failure:
            raise H.FramesError("xtc_unreadable", file=file_index, error=type(failure).__name__) from None
        with stream:
            iterator, first = iter(stream), True
            while True:
                try:
                    frame = next(iterator)
                except StopIteration:
                    break
                except Exception as failure:
                    raise H.FramesError("xtc_truncated_or_damaged", file=file_index, frames_before=state["decoded"],
                                        error=type(failure).__name__) from None
                t = float(frame.time)
                if not math.isfinite(t):
                    raise H.NumericError("xtc_time_nonfinite", frame=state["decoded"])
                if frame.x.shape not in ((reader.total_atoms, 3), (reader.peptide_atoms, 3)) or (
                        atoms is not None and len(frame.x) != atoms):
                    raise H.IdentityError("xtc_atom_count", atoms=int(frame.x.shape[0]), peptide_atoms=reader.peptide_atoms,
                                          gro_atoms=reader.total_atoms)
                atoms = state["xtc_atoms"] = len(frame.x)
                if expected is None:
                    if not (0. <= t <= first_time_max and t % FRAME_PS == 0.):
                        raise H.FramesError("xtc_first_frame_time", time_ps=t, latest_allowed_ps=first_time_max)
                elif first and file_index and t == float(previous.time):
                    same_native_state(H, np, previous, frame)
                    state["boundary_duplicates"] += 1
                    first = False
                    continue
                elif t != expected:
                    raise H.FramesError("xtc_time_grid", frame=state["decoded"], time_ps=t, expected_time_ps=expected)
                if int(frame.step) != int(round(t / DT_PS)):
                    raise H.FramesError("xtc_step_ne_time", frame=state["decoded"], time_ps=t, step=int(frame.step))
                first, previous, expected = False, frame, t + FRAME_PS
                state["decoded"] += 1
                yield t, int(frame.step), frame


def box_lengths(H, np, frame, t):
    box = np.asarray(frame.box, dtype=float)
    if not np.isfinite(box).all():
        raise H.NumericError("xtc_box_nonfinite", time_ps=t)
    lengths = np.diag(box)
    if np.max(np.abs(box - np.diag(lengths))) >= 1e-7 or lengths.min() <= 0 or lengths.max() - lengths.min() > 1e-7:
        raise H.ReaderError("xtc_box_not_orthogonal_cubic", time_ps=t)
    return lengths


def package_itp_check(H, reader, folder):
    """The pack's own per-species peptide topologies (package/aa/inputs/RID/peptide_<SEQ>.itp), when present,
    must describe the same atoms and bonds as the pinned reference the reader makes molecules whole with."""
    checked = 0
    for s in sorted(set(reader.species)):
        path = Path(folder) / f"peptide_{s}.itp" if folder else None
        if path is None or not path.is_file():
            continue
        try:
            atoms, edges = reader.pbc.peptide_graph(path.read_bytes())
        except (ValueError, UnicodeDecodeError):
            raise H.IdentityError("package_peptide_itp_unreadable", species=s) from None
        reference, reference_edges = reader.pbc.peptide_graph(reader.itp[s].read_bytes())
        identity = [[(a["resid"], a["resname"], a["name"]) for a in rows] for rows in (atoms, reference)]
        if identity[0] != identity[1] or edges != reference_edges:
            raise H.IdentityError("package_peptide_itp_ne_reference", species=s)
        checked += 1
    return checked


def validate(H, XTCFile, row, gro, xtcs, end_ps, exact_end, first_time_max, package_inputs=None):
    """Input checks only. Returns (report, reader, stat of the trajectory files). end_ps None: up to the last frame."""
    import numpy as np
    started = time.perf_counter()
    check_row(H, row)
    checks = {"runs_row_scope_and_species_order": True, "frozen_sources_pinned": True}
    if gro is None or not Path(gro).is_file():
        raise H.FramesError("label_gro_missing")
    try:
        reader = H.MixedFrameReader(gro, row["species"], row["configuration"], models=(MODEL,))
    except H.ReaderError:
        raise
    except ValueError as failure:
        name = str(failure)
        if name in ("gro_nonfinite", "box_nonfinite"):
            raise H.NumericError("label_" + name) from None
        if name.startswith("gro_") or name.startswith("box_") or "could not convert" in name or "invalid literal" in name:
            raise H.FramesError("label_gro_damaged", reason=name.split(":")[0][:60]) from None
        if name.startswith(("native_", "AA_F_", "chemical_atom_missing", "projection_heavy_atom_missing", "peptide_block_count")):
            raise H.IdentityError("label_identity:" + name.split(":")[0][:60]) from None
        raise
    except UnicodeDecodeError:
        raise H.FramesError("label_gro_damaged", reason="not_ascii") from None
    checks.update(label_gro_readable=True, peptide_atom_count=True, per_peptide_identity_matches_species=True,
                  site_residues_match_contract=True, site_bead_counts_equal_between_species=True)
    config = reader.build.CONFIG[row["configuration"]]
    ions = {"Na": sum(a["resname"] == config["positive"] for a in reader.atoms),
            "Cl": sum(a["resname"] == config["negative"] for a in reader.atoms)}
    if ions != {"Na": row.get("Na"), "Cl": row.get("Cl")}:
        raise H.IdentityError("ion_counts", found=ions, expected={"Na": row.get("Na"), "Cl": row.get("Cl")})
    checks["ion_counts"] = True
    counts = {"peptides": reader.n, "n_WFD": reader.species.count("WFD"), "n_WDF": reader.species.count("WDF"),
              "gro_atoms": reader.total_atoms, "peptide_atoms": reader.peptide_atoms, **ions,
              "package_peptide_itp_checked": package_itp_check(H, reader, package_inputs)}
    if not xtcs or not all(Path(p).is_file() for p in xtcs):
        raise H.FramesError("xtc_missing")
    if end_ps is not None and not (math.isfinite(end_ps) and end_ps >= BEGIN_PS and end_ps % FRAME_PS == 0.):
        raise H.ReaderError("window_end_not_on_10ps_grid_at_or_after_10ns")
    stat = [(Path(p).stat().st_size, Path(p).stat().st_mtime_ns) for p in xtcs]
    files = {"label_gro": {"path": str(Path(gro).resolve()), "sha256": sha(gro)},
             "xtc": [{"path": str(Path(p).resolve()), "sha256": sha(p), "bytes": s[0]} for p, s in zip(xtcs, stat)]}
    state, first, last, window = {}, None, None, 0
    for t, step, frame in native_frames(H, np, XTCFile, xtcs, reader, first_time_max, state):
        box_lengths(H, np, frame, t)
        if not np.isfinite(frame.x).all():
            raise H.NumericError("xtc_coordinates_nonfinite", time_ps=t)
        first = t if first is None else first
        last = t
        window += t >= BEGIN_PS and (end_ps is None or t <= end_ps)
    if first is None:
        raise H.FramesError("xtc_no_frames")
    if end_ps is None:
        end_ps = max(last, BEGIN_PS)
    if last < end_ps:
        raise H.FramesError("xtc_window_incomplete", last_time_ps=last, required_end_ps=end_ps)
    if exact_end and last != end_ps:
        raise H.FramesError("xtc_longer_than_expected", last_time_ps=last, expected_end_ps=end_ps)
    checks.update(xtc_readable=True, xtc_atom_layout=True, time_grid_10ps=True, steps_match_time=True,
                  window_complete=True, box_finite_orthogonal_cubic=True, coordinates_finite=True)
    counts.update(xtc_atoms=state["xtc_atoms"], xtc_frames=state["decoded"], first_time_ps=first, last_time_ps=last,
                  boundary_duplicates=state["boundary_duplicates"], window_frames_10ps=int(window),
                  window_frames_10ps_expected=int((end_ps - BEGIN_PS) // FRAME_PS) + 1,
                  sampled_frames_100ps_expected=int((end_ps - BEGIN_PS) // SAMPLE_PS) + 1)
    if counts["window_frames_10ps"] != counts["window_frames_10ps_expected"]:
        raise H.FramesError("xtc_window_frame_count", found=counts["window_frames_10ps"])
    report = {"pass": True, "checks": checks, "counts": counts, "files": files,
              "window_ps": [BEGIN_PS, end_ps], "seconds": time.perf_counter() - started}
    return report, reader, stat


def read_window(H, XTCFile, reader, xtcs, end_ps, first_time_max, stat):
    """The full read path on the 0.1 ns grid. Returns (raw arrays, technical record)."""
    import numpy as np
    started = time.perf_counter()
    independent_sites, from_keys = H.kernels(reader.n)
    key = f"{CUTOFF_NM:.2f}"
    box_time, box_step, box = [], [], []
    rows = {name: [] for name in ("time", "step", "box", "masks", "geometry", "chemical", "sites", "keys", "centers", "normals")}
    offsets = [0]
    worst = {"independent_site_max_error": 0., "from_keys_O_max_error": 0., "ring_vs_frozen_chemical_max_abs_diff": 0.,
             "local_d_vs_site_d_max_abs_diff_nm": 0., "whole_closure_max_residual_nm": 0.}
    state = {}
    for t, step, frame in native_frames(H, np, XTCFile, xtcs, reader, first_time_max, state):
        if t < BEGIN_PS:
            continue
        if t > end_ps:
            break
        lengths = box_lengths(H, np, frame, t)
        box_time.append(t)
        box_step.append(step)
        box.append(lengths.copy())
        if (t - BEGIN_PS) % SAMPLE_PS != 0.:
            continue
        try:
            value = reader.frame(frame.x, lengths, (CUTOFF_NM,))
        except H.GuardError as guard:
            guard.detail.update(time_ps=t, step=step, native_frame_index=state["decoded"] - 1,
                                sampled_frame_index=len(rows["time"]), box_nm=lengths.tolist())
            raise
        mapped = value["mappings"][MODEL]
        sites, keys = mapped["contacts"][key]
        # Integer rechecks of the signed chain: independent partner-set rebuild
        # (science_successor.independent_sites) and the identity-layer rebuild
        # (neighbor_events.from_keys with the identity600.consume comparisons).
        error = independent_sites(sites[None], keys, np.array([0, len(keys)]))
        masks, rebuilt = from_keys(keys)
        H.require(np.array_equal(rebuilt[:, :5], sites[:, :5]), "identity_static_count_regression")
        H.require(np.array_equal(np.isnan(rebuilt[:, 5]), np.isnan(sites[:, 5])) and
                  np.allclose(np.nan_to_num(rebuilt[:, 5]), np.nan_to_num(sites[:, 5]), rtol=0, atol=1e-12), "identity_original_O")
        o_error = float(np.max(np.abs(np.nan_to_num(rebuilt[:, 5]) - np.nan_to_num(sites[:, 5]))))
        for name, new in (("independent_site_max_error", error), ("from_keys_O_max_error", o_error),
                          ("ring_vs_frozen_chemical_max_abs_diff", value["ring_regression_max_abs_diff"]),
                          ("local_d_vs_site_d_max_abs_diff_nm", mapped["local_d_max_abs_diff_nm"]),
                          ("whole_closure_max_residual_nm", value["whole_max_residual_nm"])):
            worst[name] = max(worst[name], float(new))
        for name, new in (("time", t), ("step", step), ("box", lengths.copy()), ("masks", masks), ("geometry", mapped["geometry"]),
                          ("chemical", value["chemical"]), ("sites", sites[:, :6]), ("keys", keys.copy()),
                          ("centers", value["ring_centers"]), ("normals", value["ring_normals"])):
            rows[name].append(new)
        offsets.append(offsets[-1] + len(keys))
    after = [(Path(p).stat().st_size, Path(p).stat().st_mtime_ns) for p in xtcs]
    if after != stat:
        raise H.FramesError("xtc_changed_during_read")
    times, box_time = np.asarray(rows["time"]), np.asarray(box_time)
    if not (np.array_equal(box_time, np.arange(BEGIN_PS, end_ps + FRAME_PS / 2, FRAME_PS)) and
            np.array_equal(times, np.arange(BEGIN_PS, end_ps + FRAME_PS / 2, SAMPLE_PS))):
        raise H.FramesError("window_grid_changed_after_validate")
    species = np.asarray(reader.species)
    arrays = {
        "sites": {
            # same names, dtypes and encoding as the signed SAMPLED_EVENTS600.npz
            "time_ps": times, "partner_masks": np.asarray(rows["masks"], dtype=np.uint32),
            "M3_geometry": np.asarray(rows["geometry"]), "chemical_geometry": np.asarray(rows["chemical"]),
            "source_sites_six_fields": np.asarray(rows["sites"]),
            "residue_keys": np.concatenate(rows["keys"]), "residue_key_offsets": np.asarray(offsets, dtype=np.int64),
            # added for the mixed boxes
            "step": np.asarray(rows["step"], dtype=np.int64), "box_nm": np.asarray(rows["box"]),
            "ring_centers_nm": np.asarray(rows["centers"]), "ring_normals": np.asarray(rows["normals"]),
            "species": species, "site_residues": np.asarray([H.SITE_RESIDUES[s] for s in reader.species], dtype=np.int64),
            "n_peptides": np.asarray(reader.n), "cutoff_nm": np.asarray(CUTOFF_NM), "mapping": np.asarray(MODEL),
            "site_fields": np.asarray(H.SITE_FIELDS[:6]), "geometry_fields": np.asarray(reader.adapter.GEOMETRY_FIELDS),
            "chemical_fields": np.asarray(reader.adapter.CHEMICAL_FIELDS)},
        "box": {"time_ps": box_time, "step": np.asarray(box_step, dtype=np.int64), "box_nm": np.asarray(box)},
    }
    seconds = time.perf_counter() - started
    technical = {
        "frames": {"native_frames_decoded": state["decoded"], "window_frames_10ps": len(box_time),
                   "sampled_frames_100ps": len(times), "first_sampled_time_ps": float(times[0]),
                   "last_sampled_time_ps": float(times[-1]), "boundary_duplicates": state["boundary_duplicates"]},
        "guard": {"triggered_frames": 0},
        "integer_recheck": {"frames_checked": len(times), "partner_set_rebuild_equal": True,
                            "identity_layer_integer_fields_equal": True, **{k: worst[k] for k in list(worst)[:2]}},
        "regression": {k: worst[k] for k in list(worst)[2:]},
        "timing": {"read_seconds": seconds, "ms_per_sampled_frame": 1000 * seconds / len(times)},
    }
    return arrays, technical


def science_identity(H, row, reader, report, run_dir, runs_json):
    def optional(folder, names):
        return {n: sha(Path(folder) / n) for n in names if folder and (Path(folder) / n).is_file()}
    inputs = Path(runs_json).resolve().parent.parent / "aa" / "inputs" / row["run_id"] if runs_json else None
    keep = ("run_id", "arm", "role", "configuration", "composition", "n_WFD", "n_WDF", "batch", "packing_replica",
            "N", "Na", "Cl", "nominal_peptide_mM", "expected_ns", "species", "species_order")
    return {
        "schema": "hetaa-science-identity-v1", "UTC": utc(), **{k: row[k] for k in keep if k in row},
        "site_residues": {s: list(H.SITE_RESIDUES[s]) for s in sorted(set(reader.species))},
        "site_slots": "slot 0 is the peptide's Trp and slot 1 its Phe (its first and second aromatic residue in chain order)",
        "site_bead_indices_in_M3_peptide": {s: reader.context[s]["models"][MODEL]["select"] for s in sorted(set(reader.species))},
        "contact_definition": "signed read: M3 projection, residue pair in contact when any SC bead pair is <= 0.60 nm (frozen kernel)",
        "key_encoding": "key = low * (2 N) + high; endpoint = 2 * peptide_index + slot; same as the signed SAMPLED_EVENTS600.npz",
        "guard": "CENTER_MIC: whole-chain ring vector equals the MIC vector and lies strictly inside half the box",
        "window_ps": report["window_ps"], "site_grid_ps": SAMPLE_PS, "box_grid_ps": FRAME_PS,
        "ring_arrays": "per peptide and slot: centre (nm, whole-molecule image) and unit normal of the ring heavy atoms (slot 0: nine indole atoms of Trp; slot 1: six phenyl atoms of Phe); normal sign is arbitrary",
        "run_directory": str(Path(run_dir).resolve()) if run_dir else None,
        "inputs": {**report["files"],
                   "run_directory_files_sha256": optional(run_dir, ("md.tpr", "npt.gro", "md.gro", "SOURCE_MANIFEST.json",
                                                                    "PREPARATION_COMPLETE.json", "TECHNICAL_COMPLETE.json")),
                   "package_input_files_sha256": optional(inputs, ("BUILD.json", "ions.gro", "topol.top"))},
        "reader_sha256": {n: sha(HERE / n) for n in ("read_hetaa.py", "hetero_adapter.py", "SOURCE_LOCK.json")},
        "frozen_source_pins": reader.source_pins,
        "contents": "raw arrays only; no mean, proportion, count table or histogram",
    }


def execute(args, H, XTCFile, record):
    row = run_row(H, args.runs_json, args.run_id)
    run_dir = Path(args.run_dir)
    gro = next((run_dir / n for n in ("npt.gro", "md.gro") if (run_dir / n).is_file()), None)
    xtc = Path(args.xtc) if args.xtc else run_dir / "md.xtc"
    until = args.until_ns is not None
    end_ps = None if args.mode == "canary" and not until else round(
        1000. * (args.until_ns if until else row.get("expected_ns", math.nan)), 6)
    first_time_max = BEGIN_PS if args.mode == "canary" else 0.
    package_inputs = Path(args.runs_json).resolve().parent.parent / "aa" / "inputs" / args.run_id
    report, reader, stat = validate(H, XTCFile, row, gro, [xtc], end_ps, exact_end=not (until or args.mode == "canary"),
                                    first_time_max=first_time_max, package_inputs=package_inputs)
    record["validate"] = report
    if args.mode == "validate":
        return
    record["stage"] = "analysis"
    arrays, technical = read_window(H, XTCFile, reader, [xtc], report["window_ps"][1], first_time_max, stat)
    record.update(technical)
    if args.mode == "canary":
        return
    import numpy as np
    science = Path(args.out) / "SCIENCE"
    identity = science_identity(H, row, reader, report, run_dir, args.runs_json)
    # packing identity travels inside the array file too
    arrays["sites"].update(
        run_id=np.asarray(row["run_id"]), composition=np.asarray(str(row.get("composition", ""))),
        label_gro_sha256=np.asarray(report["files"]["label_gro"]["sha256"]),
        xtc_sha256=np.asarray(report["files"]["xtc"][0]["sha256"]),
        package_build_sha256=np.asarray(identity["inputs"]["package_input_files_sha256"].get("BUILD.json", "")))
    save_npz(science / SITE_ARRAYS, arrays["sites"])
    save_npz(science / BOX_ARRAYS, arrays["box"])
    identity["arrays_sha256"] = {n: sha(science / n) for n in (SITE_ARRAYS, BOX_ARRAYS)}
    identity["engineering_partial_window"] = until
    save_json(science / IDENTITY, identity)
    record["outputs_sha256"] = {"SCIENCE/" + n: sha(science / n) for n in (SITE_ARRAYS, BOX_ARRAYS, IDENTITY)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--runs-json", required=True)
    parser.add_argument("--mode", required=True, choices=sorted(REPORT))
    parser.add_argument("--out", required=True)
    parser.add_argument("--xtc")
    parser.add_argument("--until-ns", type=float)
    args = parser.parse_args(argv)
    out, started = Path(args.out), time.time()
    out.mkdir(parents=True, exist_ok=True)
    record = {"schema": "hetaa-reader-v1", "mode": args.mode, "run_id": args.run_id, "UTC_start": utc(), "stage": "libraries"}

    def finish(code, klass, **extra):
        record.update(extra)
        if code and record["stage"] in ("libraries", "validate"):
            record["validate"] = {"pass": False}
        record.update(status="PASS" if code == 0 else "FAILED", exit_code=code, UTC_end=utc(),
                      seconds_total=time.time() - started)
        record["class"] = klass
        save_json(out / REPORT[args.mode], record)
        print(json.dumps({k: record[k] for k in ("run_id", "mode", "status", "exit_code", "class")}))
        return code

    stale = out / "GUARD.json"
    if stale.exists():
        stale.rename(out / f"GUARD.stale_{time.time_ns()}.json")
    try:
        H, XTCFile = libraries()
    except BaseException as failure:
        if isinstance(failure, (KeyboardInterrupt, SystemExit)):
            raise
        return finish(R_LIB, "R_LIB", error={"type": type(failure).__name__, "message": str(failure)[:300]})
    record["stage"] = "validate"
    try:
        execute(args, H, XTCFile, record)
    except H.GuardError as guard:
        event = {"schema": "hetaa-guard-v1", "run_id": args.run_id, "mode": args.mode, "UTC": utc(), **guard.detail}
        save_json(out / "GUARD.json", event)
        return finish(guard.exit_code, guard.klass,
                      guard={"triggered_frames": 1, "guard": guard.check, "guard_file": "GUARD.json",
                             "time_ps": guard.detail.get("time_ps"), "peptides": guard.detail.get("peptides")})
    except H.ReaderError as failure:
        return finish(failure.exit_code, failure.klass, failed_check=failure.check, detail=failure.detail)
    except Exception as failure:
        # after the input checks an unclassified exception is the analysis code's own (42);
        # during them its cause is not yet known (47, the driver treats it as M_UNCLEAR)
        code, klass = (R_ANALYSIS, "R_ANALYSIS") if record["stage"] == "analysis" else (M_UNCLEAR, "M_UNCLEAR")
        return finish(code, klass, error={"type": type(failure).__name__, "message": str(failure)[:300]})
    return finish(0, None)


if __name__ == "__main__":
    sys.exit(main())
