"""WP2 adapted-M3 EXACT38 topology/mass registry (CANDIDATE v0.2.1) -- master-plan M3-2.

SUPERSEDES wp2_m3_exact38_registry_v0_1.py (which carried the v0.2 schema under a v0_1 filename). v0.2
closes the version/schema mismatch and splits the trust boundary:

  validate_synthetic_exact38_registry(registry, ff_mass_table)  -> a candidate result over a FIXTURE FF
      table (explicitly NOT cluster-bound); for synthetic qualification only.

  validate_cluster_exact38_registry(registry, ff_bytes)         -> the FINAL result: the FF mass table is
      forced through the SHA-pinned loader (no caller-supplied table), and the frozen FF SHA is recorded.

  bind_composition_to_native_itp(sequence, native_itp_bytes, native_itp_sha256, beads) -> the per-sequence
      composition is bound row-by-row to the SHA-pinned native ITP [atoms] rows; the syntax adapter's
      receipt is only a type-diff witness, never the source of truth for identity/charge.

Lane-A native ITP evidence narrows the mass policy: an explicit eighth-column ITP mass is authoritative and
is preserved across atomtype adaptation; only rows without an override inherit the adapted atomtype's
SHA-pinned FF default.  Each registry bead records its resolved model_mass, mass_source, and physical versus
virtual-site role, all rebound to the golden native ITP during final validation. Ordered particle identity
(row_ordinal 1..N, atom_nr unique). Reads no science value; runs no GROMACS; not an authorization.
"""
from __future__ import annotations

import hashlib
import json
import math
import re

import wp2_m3_bundle_plan_v0_1 as PLAN
import wp2_m3_topology_adapter_v0_1 as ADAPTER

CANONICAL_SEQUENCES = PLAN.CANONICAL_SEQUENCES
TYPE_SUBSTITUTIONS = dict(ADAPTER.TYPE_SUBSTITUTIONS)
MODEL_VARIANT_ID = PLAN.MODEL_VARIANT_ID
MASS_POLICY = "ITP_EXPLICIT_OVERRIDE_ELSE_ADAPTED_ATOMTYPE_FF_DEFAULT"
REGISTRY_SCHEMA = "wp2-adapted-m3-exact38-registry-v0.2.1"
SUPERSEDES = "wp2_m3_exact38_registry_v0_1.py"
FROZEN_FF_SHA256 = "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894"
FROZEN_FF_RELPATH = "peptide_martini/martini3/martini_v3.0.0.itp"
NOT_YET_MATERIALIZED = "NOT_YET_MATERIALIZED_FROM_CLUSTER_MARTINIZE3"
# Golden anchor for the frozen exact38 native-ITP manifest (sequence -> path/size/sha256). A real digest
# is written here when the cluster freezes the 38 martinized ITPs; until then it is a sentinel and the
# final validator fails closed. This is what stops a rogue ITP + recomputed SHA from self-anchoring.
EXACT38_NATIVE_ITP_MANIFEST_DIGEST = "NOT_YET_FROZEN_EXACT38_NATIVE_ITP_MANIFEST"
_ITP_MANIFEST_ENTRY_KEYS = ("path", "size", "sha256")
_BEAD_KEYS = ("row_ordinal", "atom_nr", "residue_index", "residue", "bead_name", "cgnr",
              "native_type", "adapted_type", "charge", "model_mass", "mass_source", "particle_role")
_ITP_ATOM_COLUMNS = (7, 8)                    # nr type resnr residue atom cgnr charge [explicit mass]
_MASS_SOURCES = frozenset({"itp_explicit_override", "adapted_atomtype_ff_default"})
_PARTICLE_ROLES = frozenset({"physical", "virtual_site"})


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


class Exact38RegistryError(Exception):
    """Fail-closed refusal while validating the exact38 topology/mass registry."""


def _require(cond, err):
    if not cond:
        raise Exact38RegistryError(err)


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


# ---------------------------- SHA-pinned FF mass resolution ----------------------------
def parse_ff_atomtype_masses(ff_text):
    _require(isinstance(ff_text, str), "ff_text_not_str")
    masses, in_atomtypes = {}, False
    for raw in ff_text.split("\n"):
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("["):
            in_atomtypes = stripped.replace(" ", "").lower() == "[atomtypes]"
            continue
        if not in_atomtypes:
            continue
        tokens = stripped.split()
        _require(len(tokens) >= 2, f"ff_atomtype_row_too_few_columns:{stripped!r}")
        try:
            mass = float(tokens[1])
        except ValueError as exc:
            raise Exact38RegistryError(f"ff_atomtype_mass_nonfloat:{stripped!r}") from exc
        _require(not (tokens[0] in masses and masses[tokens[0]] != mass),
                 f"ff_atomtype_mass_conflict:{tokens[0]}")
        masses[tokens[0]] = mass
    _require(masses, "ff_atomtypes_empty")
    return masses


def load_frozen_ff_mass_table(ff_bytes):
    _require(isinstance(ff_bytes, (bytes, bytearray)), "ff_bytes_not_bytes")
    _require(hashlib.sha256(bytes(ff_bytes)).hexdigest() == FROZEN_FF_SHA256, "ff_bytes_sha_ne_frozen")
    return parse_ff_atomtype_masses(bytes(ff_bytes).decode("utf-8"))


def validate_ff_mass_table(ff_mass_table):
    _require(isinstance(ff_mass_table, dict) and ff_mass_table, "ff_mass_table_invalid")
    for atomtype, mass in ff_mass_table.items():
        _require(isinstance(atomtype, str) and atomtype and type(mass) in (int, float)
                 and math.isfinite(mass) and mass > 0, f"ff_mass_entry_invalid:{atomtype!r}")
    return ff_mass_table


# ---------------------------- per-bead / per-sequence validation ----------------------------
def _resolve_bead(bead, ff_mass_table, where):
    _require(isinstance(bead, dict) and set(bead) == set(_BEAD_KEYS), f"{where}_bead_keys_invalid")
    for key in ("row_ordinal", "atom_nr", "residue_index", "cgnr"):
        _require(type(bead[key]) is int and bead[key] >= 1, f"{where}_{key}_not_positive_int")
    for key in ("residue", "bead_name", "native_type", "adapted_type", "mass_source", "particle_role"):
        _require(isinstance(bead[key], str) and bead[key], f"{where}_{key}_not_nonempty_str")
    _require(type(bead["charge"]) in (int, float) and math.isfinite(bead["charge"]), f"{where}_charge_not_finite")
    _require(type(bead["model_mass"]) in (int, float) and math.isfinite(bead["model_mass"])
             and bead["model_mass"] >= 0, f"{where}_model_mass_not_finite_nonnegative")
    _require(bead["mass_source"] in _MASS_SOURCES, f"{where}_mass_source_invalid")
    _require(bead["particle_role"] in _PARTICLE_ROLES, f"{where}_particle_role_invalid")
    native_type, adapted_type = bead["native_type"], bead["adapted_type"]
    if native_type in TYPE_SUBSTITUTIONS:
        _require(adapted_type == TYPE_SUBSTITUTIONS[native_type],
                 f"{where}_substitution_ne_expected:{native_type}->{adapted_type}")
    else:
        _require(adapted_type == native_type, f"{where}_unexpected_type_change:{native_type}->{adapted_type}")
    _require(native_type in ff_mass_table and adapted_type in ff_mass_table,
             f"{where}_type_not_in_ff:{native_type}/{adapted_type}")
    native_default, adapted_default = ff_mass_table[native_type], ff_mass_table[adapted_type]
    model_mass = float(bead["model_mass"])
    if bead["mass_source"] == "adapted_atomtype_ff_default":
        _require(model_mass == float(adapted_default), f"{where}_model_mass_ne_adapted_ff_default")
        native_mass, adapted_mass = float(native_default), model_mass
    else:
        native_mass = adapted_mass = model_mass
    if bead["particle_role"] == "virtual_site":
        _require(bead["mass_source"] == "itp_explicit_override" and model_mass == 0.0,
                 f"{where}_virtual_site_mass_policy_invalid")
    else:
        _require(model_mass > 0.0, f"{where}_physical_model_mass_not_positive")
    return {"row_ordinal": bead["row_ordinal"], "atom_nr": bead["atom_nr"], "bead_name": bead["bead_name"],
            "native_type": native_type, "adapted_type": adapted_type, "charge": bead["charge"],
            "native_mass": native_mass, "adapted_mass": adapted_mass,
            "model_mass": model_mass, "mass_source": bead["mass_source"],
            "particle_role": bead["particle_role"], "mass_delta": adapted_mass - native_mass,
            "substituted": native_type in TYPE_SUBSTITUTIONS}


def _validate_sequence(sequence, entry, ff_mass_table):
    _require(isinstance(entry, dict) and set(entry) == {"beads"}, f"registry_entry_keys_invalid:{sequence}")
    beads = entry["beads"]
    _require(isinstance(beads, list) and beads, f"registry_no_beads:{sequence}")
    resolved = [_resolve_bead(b, ff_mass_table, sequence) for b in beads]
    # ORIGINAL list order must be 1..N item-by-item (NO sort tolerance) -- a misordered [3,2,1] in ANY of the
    # 38 sequences must STOP, so composition/topology/coords/identity all consume one canonical ordered list.
    _require([r["row_ordinal"] for r in resolved] == list(range(1, len(resolved) + 1)),
             f"{sequence}_row_ordinal_not_1_to_n")
    _require(len({r["atom_nr"] for r in resolved}) == len(resolved), f"{sequence}_atom_nr_not_unique")
    by_ordinal = resolved
    native_total = sum(r["native_mass"] for r in by_ordinal)
    adapted_total = sum(r["adapted_mass"] for r in by_ordinal)
    subs = [r for r in by_ordinal if r["substituted"]]
    return {"sequence": sequence, "n_beads": len(by_ordinal), "n_substituted": len(subs),
            "native_total_mass": native_total, "adapted_total_mass": adapted_total,
            "total_mass_delta": adapted_total - native_total,
            "substituted": [{"sequence": sequence, **r} for r in subs]}


def _validate_registry(registry, ff, source, extra):
    _require(registry != NOT_YET_MATERIALIZED and isinstance(registry, dict), "registry_not_materialized")
    _require(set(registry) == set(CANONICAL_SEQUENCES), f"registry_coverage_ne_38:{len(registry)}")
    per_sequence, surface = [], []
    for sequence in CANONICAL_SEQUENCES:
        seq_result = _validate_sequence(sequence, registry[sequence], ff)
        surface.extend(seq_result.pop("substituted"))
        per_sequence.append(seq_result)
    result = {"schema": REGISTRY_SCHEMA, "model_variant": MODEL_VARIANT_ID, "mass_policy": MASS_POLICY,
              "ff_source": source, "coverage": len(CANONICAL_SEQUENCES), "n_substituted_beads": len(surface),
              "mass_delta_surface": surface, "per_sequence": per_sequence,
              "ff_mass_table_digest": _digest(ff), "registry_digest": _digest(registry)}
    result.update(extra)
    return result


def validate_synthetic_exact38_registry(registry, ff_mass_table):
    """Synthetic qualification over a FIXTURE FF table -- explicitly NOT cluster-bound."""
    ff = validate_ff_mass_table(ff_mass_table)
    return _validate_registry(registry, ff, "SYNTHETIC_FIXTURE_NOT_CLUSTER_BOUND",
                              {"mass_binding_state": "REGISTRY_DECLARED_NOT_ITP_BOUND",
                               "cluster_bound": False})


def validate_ff_bound_composition_unbound(registry, ff_bytes):
    """FF trust only: the FF table is forced through the SHA-pinned loader (no caller-supplied table) and
    the frozen FF SHA is recorded. The per-sequence COMPOSITION is NOT yet bound to the native ITPs, so
    this is explicitly NOT cluster-bound -- use validate_final_exact38_registry for the final closure."""
    ff = load_frozen_ff_mass_table(ff_bytes)
    return _validate_registry(registry, ff, "CLUSTER_SHA_PINNED_FF",
                              {"binding_state": "FF_BOUND_COMPOSITION_UNBOUND", "cluster_bound": False,
                               "mass_binding_state": "REGISTRY_DECLARED_NOT_ITP_BOUND",
                               "frozen_ff_sha256": FROZEN_FF_SHA256})


# ---------------------------- adapter / native-ITP binding ----------------------------
def assert_adapter_matches_registry(sequence, native_itp_text, registry):
    """ORDERED tie: the adapter's substituted rows (row order) EXACTLY equal the registry's substituted
    beads (row order). Duplicate identical beads cannot collapse (no set). Type-diff evidence only."""
    _require(sequence in registry, f"sequence_not_in_registry:{sequence}")
    out = ADAPTER.adapt_peptide_itp(native_itp_text)
    ADAPTER.verify_only_types_changed(native_itp_text, out["adapted_text"])
    adapter_ordered = [(r["row_ordinal"], r["bead_name"], r["from_type"], r["to_type"])
                       for r in sorted(out["receipt"], key=lambda r: r["row_ordinal"])]
    registry_ordered = [(b["row_ordinal"], b["bead_name"], b["native_type"], b["adapted_type"])
                        for b in sorted(registry[sequence]["beads"], key=lambda b: b["row_ordinal"])
                        if b["native_type"] in TYPE_SUBSTITUTIONS]
    _require(adapter_ordered == registry_ordered,
             f"adapter_receipt_ne_registry:{sequence}:{len(adapter_ordered)}vs{len(registry_ordered)}")
    return out


def _native_itp_atom_rows(itp_text):
    section, rows = None, []
    for line in itp_text.split("\n"):
        content = line.split(";", 1)[0]
        header = content.strip()
        if header.startswith("[") and header.endswith("]"):
            section = header[1:-1].strip().lower()
            continue
        if section == "atoms" and content.strip():
            _require(not content.strip().startswith("#"), "native_itp_cpp_directive_in_atoms")
            tokens = content.split()
            _require(len(tokens) in _ITP_ATOM_COLUMNS, f"native_itp_atom_columns_ne_7_or_8:{tokens}")
            rows.append(tokens)
    return rows


def _native_itp_virtual_site_nrs(itp_text, atom_nrs):
    """Return the site atom numbers from unconditional function-2 ``[virtual_sitesn]`` rows."""
    section, sites, section_count = None, [], 0
    known = set(atom_nrs)
    for raw in itp_text.split("\n"):
        content = raw.split(";", 1)[0].strip()
        if not content:
            continue
        if content.startswith("[") and content.endswith("]"):
            section = content[1:-1].strip().lower()
            if section.startswith("virtual_sites"):
                _require(section == "virtual_sitesn", f"native_itp_virtual_site_section_unsupported:{section}")
                section_count += 1
            continue
        if content.startswith("#"):
            _require(section != "virtual_sitesn", "native_itp_cpp_directive_in_virtual_sitesn")
            continue
        if section != "virtual_sitesn":
            continue
        fields = content.split()
        _require(len(fields) == 6, f"native_itp_virtual_sitesn_fields:{fields}")
        try:
            site, function = int(fields[0]), int(fields[1])
            constructors = [int(v) for v in fields[2:]]
        except ValueError as exc:
            raise Exact38RegistryError(f"native_itp_virtual_sitesn_noninteger:{fields}") from exc
        _require(function == 2, f"native_itp_virtual_sitesn_function_ne_2:{function}")
        _require(site in known and all(v in known for v in constructors),
                 "native_itp_virtual_sitesn_atom_unknown")
        _require(site not in constructors and len(set(constructors)) == 4,
                 "native_itp_virtual_sitesn_constructor_identity_invalid")
        _require(site not in sites, f"native_itp_virtual_sitesn_site_duplicate:{site}")
        sites.append(site)
    _require(section_count <= 1, f"native_itp_virtual_sitesn_section_ne_at_most_one:{section_count}")
    return set(sites)


def _bind_composition_to_native_itp(sequence, native_itp_bytes, expected_size, expected_sha256, beads,
                                    ff_mass_table):
    """Bind each registry bead row-by-row to the native ITP [atoms] rows. The expected size + SHA come
    from the golden-anchored manifest (NOT a caller assertion), so a rogue ITP cannot self-anchor."""
    _require(isinstance(native_itp_bytes, (bytes, bytearray)), f"{sequence}_native_itp_not_bytes")
    raw = bytes(native_itp_bytes)
    _require(len(raw) == expected_size, f"{sequence}_native_itp_size_ne")
    _require(hashlib.sha256(raw).hexdigest() == expected_sha256, f"{sequence}_native_itp_sha_ne")
    rows = _native_itp_atom_rows(raw.decode("utf-8"))
    _require(len(rows) == len(beads), f"{sequence}_bead_count_ne_itp:{len(beads)}vs{len(rows)}")
    site_nrs = _native_itp_virtual_site_nrs(raw.decode("utf-8"), [int(row[0]) for row in rows])
    by_ordinal = beads                                          # consume ORIGINAL order (no sort tolerance)
    _require([b["row_ordinal"] for b in by_ordinal] == list(range(1, len(rows) + 1)),
             f"{sequence}_row_ordinal_not_1_to_n")
    n_overrides = 0
    for bead, row in zip(by_ordinal, rows):
        nr, atype, resnr, residue, atom, cgnr, charge = row[:7]
        _require(bead["atom_nr"] == int(nr) and bead["residue_index"] == int(resnr)
                 and bead["cgnr"] == int(cgnr), f"{sequence}_row_int_fields_ne_itp:{nr}")
        _require(bead["native_type"] == atype and bead["residue"] == residue and bead["bead_name"] == atom,
                 f"{sequence}_row_str_fields_ne_itp:{nr}")
        _require(float(bead["charge"]) == float(charge), f"{sequence}_charge_ne_itp:{nr}")
        if len(row) == 8:
            try:
                override = float(row[7])
            except ValueError as exc:
                raise Exact38RegistryError(f"{sequence}_itp_mass_nonfloat:{nr}") from exc
            _require(math.isfinite(override) and override >= 0.0,
                     f"{sequence}_itp_mass_not_finite_nonnegative:{nr}")
            expected_mass, expected_source = override, "itp_explicit_override"
            n_overrides += 1
        else:
            _require(bead["adapted_type"] in ff_mass_table, f"{sequence}_adapted_type_not_in_ff:{nr}")
            expected_mass = float(ff_mass_table[bead["adapted_type"]])
            expected_source = "adapted_atomtype_ff_default"
        expected_role = "virtual_site" if int(nr) in site_nrs else "physical"
        _require(float(bead["model_mass"]) == expected_mass,
                 f"{sequence}_model_mass_ne_itp_effective:{nr}")
        _require(bead["mass_source"] == expected_source, f"{sequence}_mass_source_ne_itp:{nr}")
        _require(bead["particle_role"] == expected_role, f"{sequence}_particle_role_ne_itp:{nr}")
    return {"sequence": sequence, "native_itp_sha256": expected_sha256, "n_rows": len(rows),
            "n_mass_overrides": n_overrides, "n_virtual_sites": len(site_nrs)}


def _validate_native_itp_manifest(manifest):
    """The frozen exact38 native-ITP manifest: sequence -> {path, size, sha256}, covering all 38, whose
    OWN digest must equal the golden constant. The golden anchor prevents a caller from rebuilding the
    manifest against rogue ITPs."""
    _require(isinstance(manifest, dict) and set(manifest) == set(CANONICAL_SEQUENCES),
             f"itp_manifest_coverage_ne_38:{len(manifest)}")
    for seq in CANONICAL_SEQUENCES:
        entry = manifest[seq]
        _require(isinstance(entry, dict) and set(entry) == set(_ITP_MANIFEST_ENTRY_KEYS),
                 f"itp_manifest_entry_keys_invalid:{seq}")
        _require(isinstance(entry["path"], str) and entry["path"], f"itp_manifest_path_invalid:{seq}")
        _require(_is_sha(entry["sha256"]) and type(entry["size"]) is int and entry["size"] > 0,
                 f"itp_manifest_size_or_sha_invalid:{seq}")
    _require(_is_sha(EXACT38_NATIVE_ITP_MANIFEST_DIGEST), "itp_manifest_golden_not_frozen")
    canonical = {seq: {k: manifest[seq][k] for k in _ITP_MANIFEST_ENTRY_KEYS} for seq in CANONICAL_SEQUENCES}
    _require(_digest(canonical) == EXACT38_NATIVE_ITP_MANIFEST_DIGEST, "itp_manifest_digest_ne_golden")
    return canonical


def validate_final_exact38_registry(registry, ff_bytes, native_itp_manifest, itp_reader):
    """FINAL closure: FF forced through the SHA loader AND the per-sequence composition bound row-by-row
    to the 38 native ITPs named by the golden-anchored manifest. The validator reads each ITP via
    `itp_reader(path)` and rehashes it against the MANIFEST's size/SHA -- the caller passes no expected
    SHA, so a rogue ITP cannot self-anchor. Returns FF_BOUND_COMPOSITION_BOUND / cluster_bound=True."""
    ff = load_frozen_ff_mass_table(ff_bytes)
    base = _validate_registry(registry, ff, "CLUSTER_SHA_PINNED_FF", {})
    manifest = _validate_native_itp_manifest(native_itp_manifest)
    _require(callable(itp_reader), "itp_reader_not_callable")
    bound = []
    for seq in CANONICAL_SEQUENCES:
        entry = manifest[seq]
        itp_bytes = itp_reader(entry["path"])
        bound.append(_bind_composition_to_native_itp(seq, itp_bytes, entry["size"], entry["sha256"],
                                                      registry[seq]["beads"], ff))
    return {**base, "binding_state": "FF_BOUND_COMPOSITION_BOUND", "cluster_bound": True,
            "mass_binding_state": "ITP_EXPLICIT_OVERRIDE_BOUND",
            "frozen_ff_sha256": FROZEN_FF_SHA256,
            "native_itp_manifest_digest": EXACT38_NATIVE_ITP_MANIFEST_DIGEST, "n_bound_sequences": len(bound),
            "n_mass_overrides": sum(row["n_mass_overrides"] for row in bound),
            "n_virtual_sites": sum(row["n_virtual_sites"] for row in bound)}
