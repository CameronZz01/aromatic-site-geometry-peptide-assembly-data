"""Per-molecule derivative of the signed G4 AA bridge adapter, for mixed KWW/WKW boxes.

Derived from frozen/source_tree/G4_AA_BRIDGE_PREPARATION_20261019/aa_bridge_read.py
(FrameReader.__init__, mapped_frame, frame; L144-231) and loaded on top of the signed
CENTER_MIC derivative in frozen/center_mic/ (unique minimum image inside half the box,
agreement of the whole-chain ring vector with the MIC vector). What changes:

* every peptide uses the identity, bond graph, chemical atom table, projection matrix
  and aromatic site beads of ITS OWN sequence (the frozen reader used peptide 0 for all);
* the adapter's per-frame summary dict and the legacy mean regression of site_values
  (frozen L122-137) are not built: no frame-level or run-level mean, proportion, count
  table or histogram of a contact quantity is formed here. The per-peptide arithmetic
  (frozen L101-121: n1, n2, I, U, A, O = I/U per peptide) is kept; the integer sums the
  frozen kernel forms for its own identity checks are discarded on return;
* the centre and normal of each aromatic ring are returned (the same heavy atoms and SVD
  as the frozen aa_chemical, regressed against its r_cc and theta_pp every frame).

Unchanged and called as-is from the byte-identical copies: whole-molecule reconstruction,
heavy-atom M2/M3 projection, local_observables, aa_chemical, the contact/partner kernel
(site_partner_sets_with_residue_keys, partner_counts_from_residue_keys), the 0.60 nm
cutoff with <=, random_jaccard, and the CENTER_MIC guard function.

Units: nm, ps, degree. One run per process (the frozen modules are process-global).
"""
import ast
from functools import lru_cache
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LOCK = HERE / "SOURCE_LOCK.json"
ORIGINAL = HERE / "frozen/source_tree/G4_AA_BRIDGE_PREPARATION_20261019/aa_bridge_read.py"
CENTER_MIC = HERE / "frozen/center_mic/G4_AA_BRIDGE_PREPARATION_20261019/aa_bridge_read.py"
KERNELS = HERE / "frozen/kernels"
PEPTIDE_ITP = HERE / "frozen/peptide_itp"
SITE_RESIDUES = {"KWW": (2, 3), "WKW": (1, 3)}      # RUNS.json site_residues; slot 0, slot 1
ATOMS_PER_PEPTIDE = 73
TRP_RING = ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2")   # frozen aa_chemical L76
SITE_FIELDS = ("n1", "n2", "I_site", "U", "A", "O", "random_E_Jaccard")
# Geometric domain guards (exit 43). Names are the frozen messages, unchanged.
WHOLE_GUARDS = ("minimum_image_half_box_ambiguous", "non_tree_edge_closure_residual")
CENTER_GUARDS = ("aromatic_site_group_diameter_ge_1nm", "aromatic_site_group_not_small_relative_to_box",
                 "aromatic_center_distance_ge_3nm", "whole_center_vector_not_equal_to_MIC",
                 "whole_center_at_or_beyond_half_box")
LOCAL_GUARD = "local_d_ne_site_d"
BOX_GUARD = "contact_box_invalid"


class ReaderError(Exception):
    """Classified reader failure; text and detail carry technical values only."""
    exit_code, klass = 47, "M_UNCLEAR"

    def __init__(self, check, **detail):
        super().__init__(check)
        self.check, self.detail = check, detail


class LibraryError(ReaderError):
    exit_code, klass = 41, "R_LIB"


class GuardError(ReaderError):
    exit_code, klass = 43, "GUARD"


class IdentityError(ReaderError):
    exit_code, klass = 44, "M_IDENTITY"


class FramesError(ReaderError):
    exit_code, klass = 45, "M_FRAMES"


class NumericError(ReaderError):
    exit_code, klass = 46, "M_NUMERIC"


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _functions(path, names, namespace):
    """Compile only the named top-level functions of a frozen file; nothing else in it can run."""
    tree = ast.parse(Path(path).read_text())
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    require(sorted(n.name for n in nodes) == sorted(names), "frozen_function_set:" + Path(path).name)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), namespace)
    return namespace


@lru_cache(maxsize=1)
def load():
    """Pin every frozen byte, then load the signed CENTER_MIC derivative of the original adapter."""
    lock = json.loads(LOCK.read_text())
    for rel, row in lock["files"].items():
        require(sha(HERE / rel) == row["sha256"], "frozen_source_changed:" + rel)
    os.environ["G4AA_ORIGINAL_ADAPTER"] = str(ORIGINAL)
    spec = importlib.util.spec_from_file_location("hetaa_center_mic_adapter", CENTER_MIC)
    adapter = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(adapter)
    frozen = adapter.dependencies()[2]
    require(frozen.site_center_distances is adapter.site_center_distances_whole, "center_mic_guard_not_installed")
    return adapter


def kernels(n):
    """Integer recheck functions of the signed chain, extracted without their summary code."""
    successor = _functions(KERNELS / "science_successor.py", ("independent_random_expectation", "independent_sites"),
                           {"np": np, "math": math, "N": n, "lru_cache": lru_cache, "require": require})
    events = _functions(KERNELS / "neighbor_events.py", ("need", "from_keys"), {"np": np, "N": n})
    return successor["independent_sites"], events["from_keys"]


class MixedFrameReader:
    """One fixed topology/identity context per sequence; each peptide reads with its own."""

    def __init__(self, gro, species, configuration, models=("M3",), peptide_itp=None):
        self.adapter = load()
        original = self.adapter.original
        self.mapped, self.build = original.mapped, original.build
        require(configuration in ("AA-C", "AA-F"), "candidate_scope")
        require(models and len(set(models)) == len(models) and set(models) <= {"M2", "M3"}, "models_invalid")
        self.species, self.configuration, self.n = tuple(species), configuration, len(species)
        self.models = tuple(models)
        if self.n < 1 or not set(self.species) <= set(SITE_RESIDUES):
            raise IdentityError("species_not_supported")
        self.projection, self.pbc, self.frozen, self.alias, self.chemical, source_pins = self.adapter.dependencies()
        self.gro = Path(gro)
        self.atoms, self.initial_box = self.pbc.read_gro(self.gro.read_bytes())
        self.total_atoms = len(self.atoms)
        self.peptide_atoms = ATOMS_PER_PEPTIDE * self.n
        if self.total_atoms < self.peptide_atoms:
            raise IdentityError("peptide_block_count", gro_atoms=self.total_atoms, required=self.peptide_atoms)
        present = sorted(set(self.species))
        self.itp = {s: Path((peptide_itp or {}).get(s, PEPTIDE_ITP / f"{configuration}__{s}.itp")) for s in present}
        expected, edges = {}, {}
        for s in present:
            atoms, edges[s] = self.pbc.peptide_graph(self.itp[s].read_bytes())
            require(len(atoms) == ATOMS_PER_PEPTIDE, "peptide_block_count")
            expected[s] = [(a["resid"], a["resname"], a["name"]) for a in atoms]
        self.native, wrong = [], []
        for mi, s in enumerate(self.species):
            block = self.atoms[mi * 73:(mi + 1) * 73]
            offset = block[0]["resid"] - 1
            native = [{"id": i + 1, "resid": a["resid"] - offset, "resname": a["resname"], "name": a["name"]}
                      for i, a in enumerate(block)]
            if [(a["resid"], a["resname"], a["name"]) for a in native] != expected[s]:
                wrong.append(mi)
            self.native.append(native)
        if wrong:
            other = sum(any([(a["resid"], a["resname"], a["name"]) for a in self.native[mi]] == expected[s]
                            for s in present if s != self.species[mi]) for mi in wrong)
            raise IdentityError("native_block_identity", first_peptide=wrong[0], peptides_not_matching=len(wrong),
                                of_which_match_another_declared_species=other)
        self.edges = [edges[s] for s in self.species]
        self.context = {}
        for s in present:
            first = self.species.index(s)
            native = self.native[first]
            chemical_atoms = self.alias.normalize_atoms(native, s)[0] if configuration == "AA-F" else native
            residues = {a["resid"]: a["resname"] for a in chemical_atoms}
            aromatic = sorted(r for r in residues if residues[r] in ("PHE", "TRP"))
            if tuple(aromatic) != SITE_RESIDUES[s] or any(residues[r] != "TRP" for r in aromatic):
                raise IdentityError("aromatic_residues_ne_contract", species=s)
            position = {(a["resid"], a["name"]): i for i, a in enumerate(chemical_atoms)}
            rings = [[position[r, name] for name in TRP_RING] for r in aromatic]
            coordinates = [a["position_nm"] for a in self.atoms[first * 73:(first + 1) * 73]]
            whole, _ = self.pbc.whole_molecule(coordinates, edges[s], self.initial_box)
            per_model = {}
            for model in self.models:
                itp = (self.mapped.CG / model / (s + ".itp")).read_bytes()
                template = self.projection.project_native_frame(native, whole, itp, s, configuration, model)
                self.mapped.virtual_check(template)
                # Compiled from the original projector's declared atom indices,
                # weights and masses (frozen L175-186); no new mapping group.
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
                site_residues = sorted({a["resid"] for a in template["beads"] if a["resname"] == "TRP"})
                for residue in site_residues:
                    ids = [i for i, a in enumerate(template["beads"]) if a["resid"] == residue and a["name"].startswith("SC")]
                    counts.append(len(ids))
                    select.extend(ids)
                require(len(counts) == 2, "two_aromatic_sites_required")
                if tuple(site_residues) != SITE_RESIDUES[s]:
                    raise IdentityError("site_residues_ne_contract", species=s, model=model)
                per_model[model] = {"template": template, "matrix": matrix, "select": select, "counts": counts}
            self.context[s] = {"chemical_atoms": chemical_atoms, "rings": rings, "models": per_model}
        self.counts = {}
        for model in self.models:
            found = {tuple(self.context[s]["models"][model]["counts"]) for s in present}
            # The frozen kernel's site_layout takes one (s0, s1) for the whole box.
            require(len(found) == 1, "site_bead_counts_differ_between_species")
            self.counts[model] = list(found.pop())
        self.members = {s: [i for i, x in enumerate(self.species) if x == s] for s in present}
        self.source_pins = {**source_pins, str(self.gro): sha(self.gro), **{str(p): sha(p) for p in self.itp.values()},
                            str(Path(__file__).resolve()): sha(__file__), str(LOCK): sha(LOCK)}

    def mapped_frame(self, coordinates_nm, box_nm):
        xyz = np.asarray(coordinates_nm, dtype=float)
        if xyz.shape not in ((self.total_atoms, 3), (self.peptide_atoms, 3)):
            raise IdentityError("frame_requires_full_system_or_peptide_only_layout", atoms=int(xyz.shape[0]))
        if not np.isfinite(xyz).all():
            raise NumericError("coordinates_nonfinite")
        box = np.asarray(box_nm, dtype=float)
        if box.shape != (3,) or not np.isfinite(box).all():
            raise NumericError("box_nonfinite")
        self.pbc.cubic_length(box.tolist())
        whole = []
        residual = 0.
        for mi in range(self.n):
            try:
                block, error = self.pbc.whole_molecule(xyz[mi * 73:(mi + 1) * 73].tolist(), self.edges[mi], box.tolist())
            except ValueError as failure:
                if str(failure) in WHOLE_GUARDS:
                    raise GuardError(str(failure), guard=str(failure), stage="whole_molecule", peptides=[mi]) from None
                raise
            whole.append(block)
            residual = max(residual, error)
        whole = np.asarray(whole)
        projected = {}
        for model in self.models:
            beads = None
            for s, members in self.members.items():
                part = np.einsum("ba,nac->nbc", self.context[s]["models"][model]["matrix"], whole[members])
                if beads is None:
                    beads = np.empty((self.n,) + part.shape[1:])
                require(part.shape[1:] == beads.shape[1:], "bead_count_differs_between_species")
                beads[members] = part
            projected[model] = beads
        return whole, projected, residual

    def rings(self, whole):
        """Ring centre and unit normal per peptide and slot: the frozen aa_chemical L77-81 operations."""
        centers = np.empty((self.n, 2, 3))
        normals = np.empty((self.n, 2, 3))
        for mi, molecule in enumerate(whole):
            for k, index in enumerate(self.context[self.species[mi]]["rings"]):
                points = molecule[index]
                center = np.mean(points, axis=0)
                _, singular, vh = np.linalg.svd(points - center)
                require(singular[1] > 1e-12, "aromatic_plane_degenerate")
                centers[mi, k], normals[mi, k] = center, vh[-1]
        return centers, normals

    def site_values(self, sites, box, model, cutoff_nm):
        """Frozen adapter site_values L101-121: per-peptide n1, n2, I, U, A, O and the residue-pair keys."""
        n, site_counts = self.n, self.counts[model]
        require(cutoff_nm in (0.55, 0.60, 0.65), "cutoff_outside_candidate_set")
        xyz = np.asarray(sites, dtype=float)
        box = np.asarray(box, dtype=float)
        if not (box.shape == (3,) and (box > 2 * cutoff_nm).all()):
            raise GuardError(BOX_GUARD, guard=BOX_GUARD, stage="contact_kernel", model=model, peptides=[])
        require(xyz.shape == (n * sum(site_counts), 3) and np.isfinite(xyz).all(), "site_shape_or_finite")
        _, _, partners, keys = self.frozen.site_partner_sets_with_residue_keys(xyz, box, n, site_counts, cutoff_nm)
        _, reconstructed, _, _ = self.frozen.partner_counts_from_residue_keys(n, keys.tolist())
        require(partners == reconstructed, "partner_reconstruction_mismatch")
        A = np.zeros(n, dtype=np.int64)
        for key in keys:
            left, right = divmod(int(key), 2 * n)
            A[left // 2] += 1
            A[right // 2] += 1
        values = np.zeros((n, len(SITE_FIELDS)), dtype=float)
        for i, (first, second) in enumerate(partners):
            n1, n2, shared, union = len(first), len(second), len(first & second), len(first | second)
            expected = self.adapter.random_jaccard(n1, n2, n - 1)
            values[i] = [n1, n2, shared, union, A[i], shared / union if union else np.nan,
                         expected if expected is not None else np.nan]
        require(np.array_equal(values[:, 3], values[:, 0] + values[:, 1] - values[:, 2]), "union_identity")
        return values, keys

    def frame(self, coordinates_nm, box_nm, cutoffs=(0.60,)):
        require(cutoffs and len(set(cutoffs)) == len(cutoffs), "cutoff_list_empty_or_duplicate")
        whole, projected, residual = self.mapped_frame(coordinates_nm, box_nm)
        chemical = np.asarray([[v["r_cc"], v["theta_pp"]] for v in
                               (self.chemical(self.context[s]["chemical_atoms"], molecule)
                                for s, molecule in zip(self.species, whole))])
        centers, normals = self.rings(whole)
        ring_error = 0.
        for mi in range(self.n):
            r_cc = float(np.linalg.norm(centers[mi, 0] - centers[mi, 1]))
            theta = math.degrees(math.acos(min(1., abs(float(np.dot(normals[mi, 0], normals[mi, 1]))))))
            ring_error = max(ring_error, abs(r_cc - chemical[mi, 0]), abs(theta - chemical[mi, 1]))
        require(ring_error <= 1e-12, "ring_arrays_ne_frozen_chemical")
        result = {"chemical": chemical, "ring_centers": centers, "ring_normals": normals, "mappings": {},
                  "whole_max_residual_nm": residual, "ring_regression_max_abs_diff": ring_error}
        for model in self.models:
            beads = projected[model]
            geometry = []
            for s, molecule in zip(self.species, beads):
                template = self.context[s]["models"][model]["template"]
                record = {"beads": [dict(a, evaluated_position_nm=p.tolist()) for a, p in zip(template["beads"], molecule)]}
                obs = self.frozen.local_observables(record)
                geometry.append([obs[k] for k in ("d", "phi_a", "phi_b", "theta_BBB")])
            geometry = np.asarray(geometry)
            per = [beads[mi, self.context[s]["models"][model]["select"]] for mi, s in enumerate(self.species)]
            sites = np.concatenate(per).reshape(-1, 3)
            counts = self.counts[model]
            try:
                legacy_d = self.frozen.site_center_distances(sites, box_nm, self.n, counts)
            except (ValueError, RuntimeError) as failure:
                name = str(failure)
                if name not in CENTER_GUARDS:
                    raise
                hit = []
                for mi in range(self.n):
                    try:
                        self.frozen.site_center_distances(per[mi], box_nm, 1, counts)
                    except (ValueError, RuntimeError) as single:
                        if str(single) == name:
                            hit.append(mi)
                raise GuardError(name, guard=name, stage="site_center_distances", model=model, peptides=hit) from None
            difference = np.abs(geometry[:, 0] - legacy_d)
            if not np.max(difference) < 1e-10:
                raise GuardError(LOCAL_GUARD, guard=LOCAL_GUARD, stage="frame", model=model,
                                 peptides=np.flatnonzero(~(difference < 1e-10)).tolist())
            contacts = {f"{cutoff:.2f}": self.site_values(sites, box_nm, model, cutoff) for cutoff in cutoffs}
            result["mappings"][model] = {"geometry": geometry, "contacts": contacts, "beads": beads,
                                         "local_d_max_abs_diff_nm": float(np.max(difference))}
        return result
