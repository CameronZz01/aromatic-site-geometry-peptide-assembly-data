#!/usr/bin/env python3
"""G4 AA-assembly observation adapter candidate; no MD or statistical PASS.

Coordinates in nm, times in ps. Fixed 73-atom peptide blocks are completed in the
actual cubic box, then projected with the accepted heavy-atom M2/M3 definitions.
The CG contact operation at 0.60 nm is a comparison proposal, not an AA physical
contact certification. Optional 0.55/0.65-nm outputs reuse the same frame/kernel.

CLI writes bounded-size NPZ chunks and one metadata JSON to a new directory.
It intentionally does not choose scientific windows, sample sufficiency,
association graph support, R lag times, production parameters, or launch work.
"""
from __future__ import annotations

import argparse
import ast
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

import build_inputs as build
import check_multipeptide_mapping as mapped

HERE = Path(__file__).resolve().parent
DER = HERE.parent
MONO = DER / "MONO_AA_CG"
MATH_REL = "SMALLBOX_CG32_20261017/SCIENCE_READ_20261018/BUNDLE/frozen_math.py"
CHEM_REL = "MONO_AA_CG/production_candidate_v0_1_20261007/mono_read_before_v2_consumer_v0_1.py"
ALIAS_REL = "AAF_SCIENCE_READ_20261017/TERMINAL_ALIAS_RECOVERY/terminal_resname_alias.py"
EXTRA_PINS = {
    MATH_REL: "84303d0b313c6169ebf549a344c2e1220455059acaf1d8190b98f489f992793c",
    "SMALLBOX_CG32_20261017/SCIENCE_READ_20261018/BUNDLE/reader.py": "41f58efe4af6180a52e3ea27df4b35b3f61c359a5e35bd48ee5ffe9a14d64939",
    CHEM_REL: "67ef9d702cfccfc96b9957811321fde38b72b2e736c89d6e4c5714ebb4a5dddc",
    ALIAS_REL: "be12102ca3351783fe543fa3a29224d74c92b08eefa4b77cf485be3c07e9358c",
}
GEOMETRY_FIELDS = ["d_nm", "phi_a_deg", "phi_b_deg", "theta_BBB_deg"]
SITE_FIELDS = ["n1", "n2", "I_site", "U", "A", "O", "random_E_Jaccard"]
CHEMICAL_FIELDS = ["r_cc_nm", "theta_pp_deg"]
require = build.require


def sha(path):
    return build.sha(path)


@lru_cache(maxsize=1)
def dependencies():
    """Only initialization reads mappings, identities and fixed source files."""
    pins = {str(MONO / rel): value for rel, value in mapped.SOURCE_PINS.items()}
    pins.update({str(mapped.CG / rel): value for rel, value in mapped.ITP_PINS.items()})
    pins.update({str(DER / rel): value for rel, value in EXTRA_PINS.items()})
    for path, expected in pins.items():
        require(sha(path) == expected, "source_changed:" + path)
    projection = mapped.load("g4aa_projection", MONO / "readiness_v0_1_20261007/mono_native_projection_v0_1.py")
    pbc = mapped.load("g4aa_pbc", MONO / "readiness_v0_1_20261007/mono_physical_pbc_v0_1.py")
    frozen = mapped.load("g4aa_frozen_site_math", DER / MATH_REL)
    alias = mapped.load("g4aa_terminal_alias", DER / ALIAS_REL)
    projection.bound_modules = lru_cache(maxsize=1)(projection.bound_modules)
    mapper, identity = projection.bound_modules()
    identity.native_identity_for = lru_cache(maxsize=4)(identity.native_identity_for)
    mapper.m2_rules = lru_cache(maxsize=1)(mapper.m2_rules)
    mapper.m3_rules = lru_cache(maxsize=2)(mapper.m3_rules)
    mapper.parse_itp = lru_cache(maxsize=4)(mapper.parse_itp)
    # Reuse the unchanged pure-array chemical function, without importing its
    # unrelated production/statistics contracts or opening any trajectory.
    tree = ast.parse((DER / CHEM_REL).read_text())
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "aa_chemical"]
    require(len(nodes) == 1, "chemical_function_not_unique")
    namespace = {"np": np, "math": math, "require": require, "PROJECTION": projection}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(DER / CHEM_REL), "exec"), namespace)
    pins.update({str(projection.BASE / rel): value for rel, value in projection.PINS.items()})
    return projection, pbc, frozen, alias, namespace["aa_chemical"], pins


@lru_cache(maxsize=None)
def random_jaccard(n1, n2, pool):
    """Exact N32 hypergeometric expectation, generalized only to pool=N-1.

Two independent uniformly drawn partner sets conditional on their observed
sizes. This is E[I/U], not E[I]/E[U], and is not subtracted from observed O.
    """
    require(0 <= n1 <= pool and 0 <= n2 <= pool, "random_partner_pool_domain")
    if n1 + n2 == 0:
        return None
    denominator = math.comb(pool, n2)
    return sum(math.comb(n1, shared) * math.comb(pool - n1, n2 - shared) / denominator
               * shared / (n1 + n2 - shared)
               for shared in range(max(0, n1 + n2 - pool), min(n1, n2) + 1))


def site_values(sites, box, n, site_counts, cutoff_nm=0.60):
    """Reuse the frozen residue-pair and partner-set kernel, including <=."""
    require(cutoff_nm in (0.55, 0.60, 0.65), "cutoff_outside_candidate_set")
    xyz = np.asarray(sites, dtype=float)
    box = np.asarray(box, dtype=float)
    require(box.shape == (3,) and (box > 2 * cutoff_nm).all(), "contact_box_invalid")
    require(xyz.shape == (n * sum(site_counts), 3) and np.isfinite(xyz).all(), "site_shape_or_finite")
    frozen = dependencies()[2]
    _, _, partners, keys = frozen.site_partner_sets_with_residue_keys(xyz, box, n, site_counts, cutoff_nm)
    totals, reconstructed, _, _ = frozen.partner_counts_from_residue_keys(n, keys.tolist())
    require(partners == reconstructed, "partner_reconstruction_mismatch")
    A = np.zeros(n, dtype=np.int64)
    for key in keys:
        left, right = divmod(int(key), 2 * n)
        A[left // 2] += 1
        A[right // 2] += 1
    values = np.zeros((n, len(SITE_FIELDS)), dtype=float)
    for i, (first, second) in enumerate(partners):
        n1, n2, shared, union = len(first), len(second), len(first & second), len(first | second)
        expected = random_jaccard(n1, n2, n - 1)
        values[i] = [n1, n2, shared, union, A[i], shared / union if union else np.nan,
                     expected if expected is not None else np.nan]
    require(np.array_equal(values[:, 3], values[:, 0] + values[:, 1] - values[:, 2]), "union_identity")
    covered = values[:, 3] > 0
    summary = {
        "n_molecules": n, "cutoff_nm": cutoff_nm,
        "n1_mean_all": float(values[:, 0].mean()), "n2_mean_all": float(values[:, 1].mean()),
        "I_site_mean_all": float(values[:, 2].mean()), "U_mean_all": float(values[:, 3].mean()),
        "A_mean_all": float(values[:, 4].mean()),
        "O_mean_covered": float(values[covered, 5].mean()) if covered.any() else None,
        "random_E_Jaccard_mean_covered": float(values[covered, 6].mean()) if covered.any() else None,
        "O_covered_peptides": int(covered.sum()), "O_coverage_fraction": float(covered.mean()),
        "residue_pair_count": len(keys), "union_identity_residual_sum": totals["union_identity_residual_sum"],
    }
    if cutoff_nm == 0.60:
        legacy = frozen.compute_sites_frame(xyz, box, n, site_counts)
        require(legacy["O_mean_covered_peptides"] == summary["O_mean_covered"], "original_O_regression")
        require(legacy["aromatic_partner_degree_all_peptides"] == summary["U_mean_all"], "original_U_regression")
        require(legacy["residue_contact_degree_all_peptides"] == summary["A_mean_all"], "original_A_regression")
    return values, keys, summary


class FrameReader:
    """One fixed topology/identity context; no per-peptide filesystem access."""

    def __init__(self, gro, peptide_itp, sequence, configuration, n_peptides, models=("M2", "M3")):
        require(sequence in ("KWW", "WKW") and configuration in ("AA-C", "AA-F"), "candidate_scope")
        require(type(n_peptides) is int and n_peptides > 0, "N_invalid")
        require(models and len(set(models)) == len(models) and set(models) <= {"M2", "M3"}, "models_invalid")
        self.sequence, self.configuration, self.n = sequence, configuration, n_peptides
        self.models = tuple(models)
        self.projection, self.pbc, self.frozen, self.alias, self.chemical, source_pins = dependencies()
        self.gro, self.itp = Path(gro), Path(peptide_itp)
        self.atoms, self.initial_box = self.pbc.read_gro(self.gro.read_bytes())
        expected, self.edges = self.pbc.peptide_graph(self.itp.read_bytes())
        require(len(expected) == 73 and len(self.atoms) >= 73 * self.n, "peptide_block_count")
        self.total_atoms = len(self.atoms)
        self.peptide_atoms = 73 * self.n
        expected_identity = [(a["resid"], a["resname"], a["name"]) for a in expected]
        self.native = []
        for mi in range(self.n):
            block = self.atoms[mi * 73:(mi + 1) * 73]
            offset = block[0]["resid"] - 1
            native = [{"id": i + 1, "resid": a["resid"] - offset, "resname": a["resname"], "name": a["name"]}
                      for i, a in enumerate(block)]
            require([(a["resid"], a["resname"], a["name"]) for a in native] == expected_identity, "native_block_identity")
            self.native.append(native)
        self.chemical_atoms = self.alias.normalize_atoms(self.native[0], sequence)[0] if configuration == "AA-F" else self.native[0]
        first = [a["position_nm"] for a in self.atoms[:73]]
        whole, _ = self.pbc.whole_molecule(first, self.edges, self.initial_box)
        self.contexts = {}
        for model in models:
            cg = mapped.CG / model / (sequence + ".itp")
            itp = cg.read_bytes()
            template = self.projection.project_native_frame(self.native[0], whole, itp, sequence, configuration, model)
            mapped.virtual_check(template)
            # The matrix is compiled from the original projector's declared
            # atom indices, weights and masses; no new mapping groups invented.
            matrix = np.zeros((len(template["beads"]), 73))
            for i, bead in enumerate(template["beads"]):
                rows = bead["native_contributors"]
                denominator = math.fsum(r["weight"] * r["mass"] for r in rows)
                for r in rows:
                    matrix[i, r["native_atom_index"] - 1] = r["weight"] * r["mass"] / denominator
            for v in template["virtual_sites"]:
                parents = [p - 1 for p in v["constructors"]]
                weights = [template["beads"][p]["mass"] for p in parents]
                matrix[v["site"] - 1] = np.average(matrix[parents], axis=0, weights=weights)
            counts, select = [], []
            for residue in sorted({a["resid"] for a in template["beads"] if a["resname"] == "TRP"}):
                ids = [i for i, a in enumerate(template["beads"]) if a["resid"] == residue and a["name"].startswith("SC")]
                counts.append(len(ids))
                select.extend(ids)
            require(len(counts) == 2, "two_aromatic_sites_required")
            self.contexts[model] = {"template": template, "matrix": matrix, "select": select, "counts": counts, "itp": itp}
        self.source_pins = {**source_pins, str(self.gro): sha(self.gro), str(self.itp): sha(self.itp)}

    def mapped_frame(self, coordinates_nm, box_nm):
        xyz = np.asarray(coordinates_nm, dtype=float)
        require(xyz.shape in ((self.total_atoms, 3), (self.peptide_atoms, 3))
                and np.isfinite(xyz).all(), "frame_requires_full_system_or_peptide_only_layout")
        box = np.asarray(box_nm, dtype=float)
        self.pbc.cubic_length(box.tolist())
        whole = []
        residual = 0.
        for mi in range(self.n):
            block, error = self.pbc.whole_molecule(xyz[mi * 73:(mi + 1) * 73].tolist(), self.edges, box.tolist())
            whole.append(block)
            residual = max(residual, error)
        whole = np.asarray(whole)
        projected = {model: np.einsum("ba,nac->nbc", ctx["matrix"], whole) for model, ctx in self.contexts.items()}
        return whole, projected, residual

    def frame(self, coordinates_nm, box_nm, cutoffs=(0.60,)):
        require(cutoffs and len(set(cutoffs)) == len(cutoffs), "cutoff_list_empty_or_duplicate")
        whole, projected, residual = self.mapped_frame(coordinates_nm, box_nm)
        chemical = np.asarray([[v["r_cc"], v["theta_pp"]] for v in
                               (self.chemical(self.chemical_atoms, molecule) for molecule in whole)])
        result = {"chemical": chemical, "mappings": {}, "whole_max_residual_nm": residual}
        for model, ctx in self.contexts.items():
            beads = projected[model]
            geometry = []
            for molecule in beads:
                record = {"beads": [dict(a, evaluated_position_nm=p.tolist()) for a, p in zip(ctx["template"]["beads"], molecule)]}
                obs = self.frozen.local_observables(record)
                geometry.append([obs[k] for k in ("d", "phi_a", "phi_b", "theta_BBB")])
            geometry = np.asarray(geometry)
            sites = beads[:, ctx["select"]].reshape(-1, 3)
            legacy_d = self.frozen.site_center_distances(sites, box_nm, self.n, ctx["counts"])
            require(np.max(np.abs(geometry[:, 0] - legacy_d)) < 1e-10, "local_d_ne_site_d")
            contacts = {f"{cutoff:.2f}": site_values(sites, box_nm, self.n, ctx["counts"], cutoff) for cutoff in cutoffs}
            result["mappings"][model] = {"geometry": geometry, "contacts": contacts}
        return result


def sequential_read(reader, xtc, out, *, stride=1, begin_ps=None, end_ps=None,
                    cutoffs=(0.60,), chunk_frames=128, max_frames=None):
    """Sequential transport; explicit caller selection, no hidden burn-in."""
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    require(stride > 0 and chunk_frames > 0 and (max_frames is None or max_frames > 0), "selection_invalid")
    require(begin_ps is None or end_ps is None or begin_ps <= end_ps, "time_window_invalid")
    out, xtc = Path(out), Path(xtc)
    require(not out.exists(), "output_exists_no_overwrite")
    require(xtc.is_file(), "XTC_missing")
    before = xtc.stat()
    out.mkdir(parents=True)
    start = time.perf_counter()
    frame_records, chunks, selected, decoded = [], [], 0, 0
    previous_time, previous_step = None, None
    trajectory_atoms = None

    def flush():
        if not frame_records:
            return
        chunk = out / f"frames_{len(chunks):05d}.npz"
        data = {"time_ps": np.asarray([r[0] for r in frame_records]),
                "step": np.asarray([r[1] for r in frame_records]),
                "box_nm": np.asarray([r[2] for r in frame_records]),
                "chemical": np.asarray([r[3]["chemical"] for r in frame_records]),
                "geometry_fields": np.asarray(GEOMETRY_FIELDS), "site_fields": np.asarray(SITE_FIELDS),
                "chemical_fields": np.asarray(CHEMICAL_FIELDS)}
        for model in reader.models:
            data[model + "_geometry"] = np.asarray([r[3]["mappings"][model]["geometry"] for r in frame_records])
            for cutoff in cutoffs:
                key = f"{cutoff:.2f}"
                stem = model + "_r" + key.replace(".", "p")
                records = [r[3]["mappings"][model]["contacts"][key] for r in frame_records]
                data[stem + "_sites"] = np.asarray([r[0] for r in records])
                offsets = np.cumsum([0] + [len(r[1]) for r in records])
                data[stem + "_residue_key_offsets"] = offsets
                data[stem + "_residue_keys"] = np.concatenate([r[1] for r in records])
        np.savez_compressed(chunk, **data)
        chunks.append({"path": chunk.name, "sha256": sha(chunk), "frames": len(frame_records),
                       "first_time_ps": frame_records[0][0], "last_time_ps": frame_records[-1][0]})
        frame_records.clear()

    with XTCFile(str(xtc), "r") as stream:
        for index, frame in enumerate(stream):
            decoded += 1
            t, step = float(frame.time), int(frame.step)
            require(math.isfinite(t) and (previous_time is None or t > previous_time), "XTC_times_not_strictly_increasing")
            require(previous_step is None or step > previous_step, "XTC_steps_not_strictly_increasing")
            previous_time, previous_step = t, step
            require(frame.x.shape in ((reader.total_atoms, 3), (reader.peptide_atoms, 3)), "XTC_atom_count")
            if trajectory_atoms is None:
                trajectory_atoms = len(frame.x)
            require(len(frame.x) == trajectory_atoms, "XTC_atom_layout_changed")
            if end_ps is not None and t > end_ps:
                break
            if index % stride or (begin_ps is not None and t < begin_ps):
                continue
            box = np.asarray(frame.box, dtype=float)
            require(np.max(np.abs(box - np.diag(np.diag(box)))) < 1e-7, "triclinic_box_unsupported")
            lengths = np.diag(box)
            value = reader.frame(frame.x, lengths, cutoffs)
            frame_records.append((t, step, lengths.copy(), value))
            selected += 1
            if len(frame_records) >= chunk_frames:
                flush()
            if max_frames is not None and selected >= max_frames:
                break
    flush()
    require(selected > 0, "no_selected_frames")
    after = xtc.stat()
    require((before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns), "XTC_changed_during_read")
    result = {
        "status": "AA_BRIDGE_READER_CANDIDATE_OUTPUT_NOT_SCIENTIFIC_ACCEPTANCE",
        "UTC": datetime.now(timezone.utc).isoformat(), "configuration": reader.configuration,
        "sequence": reader.sequence, "n_peptides": reader.n, "GRO_atom_count": reader.total_atoms,
        "XTC_atom_count": trajectory_atoms,
        "XTC_layout": ("peptide_only_first_Nx73_atoms" if trajectory_atoms == reader.peptide_atoms
                       else "full_system_peptides_first_Nx73_atoms"),
        "peptide_selection": "first N contiguous 73-atom blocks, individually identity-checked against peptide ITP",
        "mapping_models": reader.models, "decoded_frames": decoded, "selected_frames": selected,
        "selection": {"stride_from_file_start": stride, "begin_ps_inclusive": begin_ps,
                      "end_ps_inclusive": end_ps, "max_selected_frames": max_frames, "no_implicit_burnin": True},
        "units": {"coordinates": "nm", "time": "ps", "angles": "degree"},
        "fields": {"geometry": GEOMETRY_FIELDS, "site": SITE_FIELDS, "chemical": CHEMICAL_FIELDS},
        "O_definition": "I_site/U per peptide for U>0; NaN for U=0, never zero imputed",
        "random_expectation_definition": "exact hypergeometric E[I/U] for two independent uniform subsets of N-1 partners, conditional on actual n1,n2; diagnostic only, no subtraction",
        "A_definition": "unique aromatic residue-pair contacts incident on each peptide, not bead pairs",
        "site_definition": "all TRP SC beads, equal-weight centers, native ITP virtual sites evaluated",
        "contact_cutoffs_nm": list(cutoffs), "cutoff_status": "operational_comparison_candidates_not_AA_physical_validation",
        "source_pins": reader.source_pins, "reader_sha256": sha(Path(__file__)),
        "XTC_source": str(xtc.resolve()), "XTC_stat": {"size": before.st_size, "mtime_ns": before.st_mtime_ns},
        "XTC_digest": "not_computed_by_stream_adapter; upstream transport identity required",
        "chunks": chunks, "wall_seconds": time.perf_counter() - start,
        "not_implemented": ["sampling_PASS", "AA_CG_compatibility", "association_graph", "R", "LENS"],
        "production_authorization": False,
    }
    (out / "READ_RESULT.json").write_text(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--peptide-itp", type=Path, required=True)
    parser.add_argument("--xtc", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sequence", choices=["KWW", "WKW"], required=True)
    parser.add_argument("--configuration", choices=["AA-C", "AA-F"], required=True)
    parser.add_argument("--n-peptides", type=int, required=True)
    parser.add_argument("--models", nargs="+", choices=["M2", "M3"], default=["M2", "M3"])
    parser.add_argument("--cutoffs", nargs="+", type=float, choices=[0.55, 0.60, 0.65], default=[0.60])
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--begin-ps", type=float)
    parser.add_argument("--end-ps", type=float)
    parser.add_argument("--max-frames", type=int)
    parser.add_argument("--chunk-frames", type=int, default=128)
    args = parser.parse_args()
    reader = FrameReader(args.gro, args.peptide_itp, args.sequence, args.configuration, args.n_peptides, tuple(args.models))
    result = sequential_read(reader, args.xtc, args.out, stride=args.stride, begin_ps=args.begin_ps,
                             end_ps=args.end_ps, cutoffs=tuple(args.cutoffs),
                             chunk_frames=args.chunk_frames, max_frames=args.max_frames)
    print(json.dumps({k: result[k] for k in ("status", "selected_frames", "wall_seconds")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
