"""WP2 adapted-M3 Stage-2 ASSET DERIVATION (CANDIDATE v0.1) -- the pure functions that turn the freshly
materialized 38 ITP + 38 cg_mono into every artifact the control/native trees must physically carry:

  * `parse_itp_atoms`      -- ordered [atoms] identity (row_ordinal, atom_nr, native_type, residue_index,
                              residue, bead_name, cgnr, charge)
  * `validate_backbone_posres` -- prove the selected molecule ITP contains exactly the formal pathway's
                              backbone POSRES rows at force 1000
  * `parse_cg_mono_pdb`    -- ordered CG identity + coordinates (nm) from the martinize2 `-x` PDB
  * `cross_derive_bead_domain` -- the packing-radii domain (resname, beadname) CROSS-DERIVED from the ITP
                              atoms AND the cg_mono ordered identity (they must agree row-for-row), plus the
                              explicitly declared solvent bead (W/W) that the null's insert-molecules run uses
  * `build_registry_from_itps` -- registry.json (native_type from the ITP, adapted_type from the frozen
                              substitution table) -- the exact shape validate_final_exact38_registry consumes
  * `build_file_manifest`  -- {seq: {path, size, sha256}} with ROOT-RELATIVE canonical paths (an absolute path
                              would fail the coordinator's `_is_canonical_relpath` reader)
  * `build_resolver`/`build_coverage_receipt` -- the M3 packing resolver over the cross-derived domain with
                              exact coverage (`fallback_hits == 0`)
  * `build_source_closure` -- {entries, payload_digest, closure_digest} in the exact shape
                              gates.verify_source_closure re-reads and re-hashes

No I/O policy, no authority, no gmx: callers hand in bytes and get canonical structures back. Fail-closed.
"""
from __future__ import annotations

import hashlib
import math
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_exact38_registry_v0_2 as registry_mod   # noqa: E402
import wp2_m3_reconstruction_gates_v0_1 as gates      # noqa: E402

SOLVENT_DOMAIN = ("W", "W")            # the solvent bead the null's insert-molecules packing also resolves
RADIUS_NM_EXACT = 0.210                # every entry of the frozen exact-0.21 asset


class Stage2AssetError(Exception):
    """Fail-closed refusal in Stage-2 asset derivation."""


def _require(cond, err):
    if not cond:
        raise Stage2AssetError(err)


def _sha(b):
    return hashlib.sha256(bytes(b)).hexdigest()


def bead_domain_key(resname, beadname):
    return "%s\t%s" % (resname, beadname)


# ---------------------------------------------------------------- ITP / cg_mono parsing
def parse_itp_atoms(itp_bytes):
    """Ordered native ``[atoms]`` rows, including an optional explicit dynamics-mass override."""
    sections, current = {}, None
    for raw in itp_bytes.decode("utf-8", "replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            current = line.strip("[] ").strip().lower()
            sections.setdefault(current, [])
            continue
        if line.startswith("#"):
            # A GROMACS preprocessor directive. Real martinize2 emits a `#ifndef/#define/#endif POSRES_FC`
            # preamble BEFORE the first section, and `#ifdef` guards around conditional topology. Those are
            # legitimate and must not be refused. But inside [atoms] a directive would mean the atom list
            # itself is conditional -- silently dropping it would fabricate a topology that never existed,
            # so that STOPs. This is deliberately NOT an unconditional skip.
            _require(current != "atoms", "itp_cpp_directive_in_atoms")
            continue
        _require(current is not None, "itp_data_before_section")
        sections[current].append(line)
    _require(sections.get("atoms"), "itp_no_atoms")
    atoms = []
    for idx, line in enumerate(sections["atoms"]):
        f = line.split()
        _require(len(f) in (7, 8), "itp_atom_fields")
        mass_override = None
        if len(f) == 8:
            try:
                mass_override = float(f[7])
            except ValueError as exc:
                raise Stage2AssetError("itp_atom_mass_nonfloat:%s" % f[7]) from exc
            _require(math.isfinite(mass_override) and mass_override >= 0.0,
                     "itp_atom_mass_not_finite_nonnegative:%s" % f[7])
        atoms.append({"row_ordinal": idx + 1, "atom_nr": int(f[0]), "native_type": f[1],
                      "residue_index": int(f[2]), "residue": f[3], "bead_name": f[4],
                      "cgnr": int(f[5]), "charge": float(f[6]), "mass_override": mass_override})
    return atoms


_VSITE_KEYS = frozenset({"site", "function", "constructors", "site_mass", "constructor_masses", "weights"})
_TRP_CONSTRUCTOR_ORDER = ("SC5", "SC4", "SC2", "SC1")


def parse_exact_virtual_sitesn(itp_bytes, atoms, sequence):
    """Parse the pinned Martini-3 TRP virtual-site closure from one native molecule ITP.

    The deployed vermouth-0.15.0 mapping emits exactly one function-2 row per TRP: the massless SC3 site
    followed by the same-residue SC5/SC4/SC2/SC1 physical constructors, each with explicit mass 36.  The
    returned indices are zero based so they can be consumed directly beside coordinate rows.
    """
    _require(isinstance(sequence, str) and sequence, "vsite_sequence_invalid")
    _require(isinstance(atoms, list) and atoms, "vsite_atoms_empty:%s" % sequence)
    expected_positions = [i + 1 for i, aa in enumerate(sequence) if aa == "W"]
    by_nr = {}
    for idx, atom in enumerate(atoms):
        nr = atom["atom_nr"]
        _require(nr not in by_nr, "vsite_atom_nr_duplicate:%s:%d" % (sequence, nr))
        by_nr[nr] = (idx, atom)

    current, section_count, rows = None, 0, []
    for raw in bytes(itp_bytes).decode("utf-8", "replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            current = line.strip("[] ").strip().lower()
            if current.startswith("virtual_sites"):
                _require(current == "virtual_sitesn", "vsite_section_unsupported:%s:%s" % (sequence, current))
                section_count += 1
            continue
        if line.startswith("#"):
            _require(current != "virtual_sitesn", "vsite_cpp_directive:%s:%s" % (sequence, line))
            continue
        if current == "virtual_sitesn":
            rows.append(line)

    _require(section_count == (1 if expected_positions else 0),
             "vsite_section_count_ne_expected:%s:%d/%d" %
             (sequence, section_count, 1 if expected_positions else 0))
    _require(len(rows) == len(expected_positions),
             "vsite_row_count_ne_W_count:%s:%d/%d" % (sequence, len(rows), len(expected_positions)))
    out, seen_sites = [], set()
    for row in rows:
        f = row.split()
        _require(len(f) == 6, "vsite_row_fields:%s:%s" % (sequence, row))
        try:
            site_nr, function = int(f[0]), int(f[1])
            constructor_nrs = [int(v) for v in f[2:]]
        except ValueError as exc:
            raise Stage2AssetError("vsite_row_noninteger:%s:%s" % (sequence, row)) from exc
        _require(function == 2, "vsite_function_ne_2:%s:%d" % (sequence, function))
        _require(site_nr in by_nr and all(nr in by_nr for nr in constructor_nrs),
                 "vsite_atom_nr_unknown:%s" % sequence)
        _require(site_nr not in seen_sites, "vsite_site_duplicate:%s:%d" % (sequence, site_nr))
        _require(len(set(constructor_nrs)) == 4 and site_nr not in constructor_nrs,
                 "vsite_constructor_identity_invalid:%s:%d" % (sequence, site_nr))
        seen_sites.add(site_nr)
        site_idx, site = by_nr[site_nr]
        constructors = [by_nr[nr] for nr in constructor_nrs]
        _require(site["residue"] == "TRP" and site["bead_name"] == "SC3",
                 "vsite_site_not_TRP_SC3:%s:%d" % (sequence, site_nr))
        _require(site["residue_index"] in expected_positions,
                 "vsite_site_residue_ne_sequence_W:%s:%d" % (sequence, site["residue_index"]))
        _require(site["mass_override"] == 0.0, "vsite_site_mass_ne_0:%s:%d" % (sequence, site_nr))
        _require([a[1]["bead_name"] for a in constructors] == list(_TRP_CONSTRUCTOR_ORDER),
                 "vsite_constructor_order_ne_mapping:%s:%d" % (sequence, site_nr))
        _require(all(a[1]["residue"] == "TRP" and a[1]["residue_index"] == site["residue_index"]
                     for a in constructors), "vsite_constructor_cross_residue:%s:%d" % (sequence, site_nr))
        masses = [a[1]["mass_override"] for a in constructors]
        _require(masses == [36.0, 36.0, 36.0, 36.0],
                 "vsite_constructor_masses_ne_36:%s:%d" % (sequence, site_nr))
        out.append({"site": site_idx, "function": 2,
                    "constructors": [a[0] for a in constructors], "site_mass": 0.0,
                    "constructor_masses": masses, "weights": [0.25, 0.25, 0.25, 0.25]})

    _require(sorted(atoms[v["site"]]["residue_index"] for v in out) == expected_positions,
             "vsite_W_residue_coverage_ne:%s" % sequence)
    return out


def validate_exact38_virtual_site_panel(itp_bytes_by_sequence, atoms_by_sequence):
    """All-38 pre-placement gate: exact 19 W-containing files and 25 function-2 rows."""
    canon = sorted(registry_mod.CANONICAL_SEQUENCES)
    _require(set(itp_bytes_by_sequence) == set(canon), "vsite_itp_coverage_ne_38")
    _require(set(atoms_by_sequence) == set(canon), "vsite_atoms_coverage_ne_38")
    definitions, with_sites, n_rows = {}, [], 0
    for sequence in canon:
        parsed = parse_exact_virtual_sitesn(itp_bytes_by_sequence[sequence], atoms_by_sequence[sequence], sequence)
        definitions[sequence] = parsed
        if parsed:
            with_sites.append(sequence)
            n_rows += len(parsed)
    expected_files = [s for s in canon if "W" in s]
    expected_rows = sum(s.count("W") for s in canon)
    _require(with_sites == expected_files and len(with_sites) == 19,
             "vsite_files_ne_exact19:%d" % len(with_sites))
    _require(n_rows == expected_rows == 25, "vsite_rows_ne_exact25:%d" % n_rows)
    return {"definitions": definitions, "files_with_virtual_sites": 19, "virtual_site_rows": 25,
            "sequences_with_virtual_sites": with_sites}


_POSRES_MACRO = "POSRES_FC"


def _posres_force_macro(itp_text, expected_force):
    """Real `-pf 1000` output states the force ONCE as `#define POSRES_FC 1000.0` and then references the
    SYMBOL in every restraint row. The macro is the authority: it must be present exactly once, finite, and
    exactly the expected force. Missing / duplicated / wrong-valued / non-finite all STOP -- otherwise a
    restraint block could claim `POSRES_FC` while the macro silently said something other than 1000."""
    found = []
    pre_section_directives = []
    before_first_section = True
    for raw in itp_text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("["):
            before_first_section = False
        if before_first_section and line.startswith("#"):
            pre_section_directives.append(line)
        if not line.startswith("#define"):
            continue
        parts = line.split()
        if len(parts) < 2 or parts[1] != _POSRES_MACRO:
            continue
        _require(len(parts) == 3, "posres_macro_malformed:%s" % line)
        try:
            value = float(parts[2])
        except ValueError as exc:
            raise Stage2AssetError("posres_macro_value_invalid:%s" % parts[2]) from exc
        _require(value == value and value not in (float("inf"), float("-inf")), "posres_macro_not_finite")
        found.append(value)
    _require(len(found) == 1, "posres_macro_ne_exactly_one:%d" % len(found))
    _require(abs(found[0] - float(expected_force)) < 1e-12, "posres_macro_ne_expected_force:%r" % found[0])
    macro_define_lines = [line for line in pre_section_directives
                          if line.startswith("#define %s " % _POSRES_MACRO)]
    _require(len(macro_define_lines) == 1, "posres_macro_guard_invalid")
    expected_preamble = ["#ifndef %s" % _POSRES_MACRO, macro_define_lines[0], "#endif"]
    _require(pre_section_directives == expected_preamble, "posres_macro_guard_invalid")
    return found[0]


def _resolve_posres_token(token, macro_value):
    """A restraint force column is either the POSRES_FC symbol or a literal. Any OTHER symbol STOPs -- an
    unresolved macro must never be read as a number, nor silently ignored."""
    if token == _POSRES_MACRO:
        return macro_value
    try:
        return float(token)
    except ValueError as exc:
        raise Stage2AssetError("posres_unknown_symbol:%s" % token) from exc


def validate_backbone_posres(itp_bytes, atoms, expected_force=1000.0):
    """Validate the materialized result of `-p backbone -pf 1000`, not merely the recipe argv.

    Real martinize2 states the force once as `#define POSRES_FC 1000.0` and references the SYMBOL in each
    restraint row; both the macro and every resolved row must equal the expected force."""
    _require(isinstance(itp_bytes, (bytes, bytearray)) and itp_bytes, "posres_itp_bytes_empty")
    _require(isinstance(atoms, list) and atoms, "posres_atoms_empty")
    sections, current = {}, None
    posres_section_count = 0
    posres_guard_open = False
    posres_guard_closed = False
    for raw in bytes(itp_bytes).decode("utf-8", "replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            current = line.strip("[] ").strip().lower()
            sections.setdefault(current, [])
            if current == "position_restraints":
                posres_section_count += 1
            continue
        if current == "position_restraints" and line.startswith("#"):
            if line == "#ifdef POSRES" and not posres_guard_open and not posres_guard_closed:
                posres_guard_open = True
            elif line == "#endif" and posres_guard_open and not posres_guard_closed:
                posres_guard_closed = True
            else:
                raise Stage2AssetError("posres_guard_invalid:%s" % line)
            continue
        if line.startswith("#"):
            continue
        if current is not None:
            if current == "position_restraints":
                _require(posres_guard_open and not posres_guard_closed, "posres_row_outside_guard")
            sections[current].append(line)
    macro = _posres_force_macro(bytes(itp_bytes).decode("utf-8", "replace"), expected_force)
    _require(posres_section_count == 1, "posres_section_ne_exactly_one:%d" % posres_section_count)
    rows = sections.get("position_restraints") or []
    _require(rows, "posres_section_missing_or_empty")
    _require(posres_guard_open and posres_guard_closed, "posres_guard_missing")
    parsed = []
    for line in rows:
        fields = line.split()
        _require(len(fields) == 5, "posres_row_fields")
        try:
            atom_nr, funct = int(fields[0]), int(fields[1])
        except ValueError as exc:
            raise Stage2AssetError("posres_row_value_invalid") from exc
        forces = tuple(_resolve_posres_token(v, macro) for v in fields[2:5])
        _require(funct == 1, "posres_funct_ne_1:%d" % atom_nr)
        _require(all(abs(v - float(expected_force)) < 1e-12 for v in forces),
                 "posres_force_ne_1000:%d" % atom_nr)
        parsed.append(atom_nr)
    bb_ids = [a["atom_nr"] for a in atoms if a["bead_name"] == "BB"]
    _require(bb_ids, "posres_no_bb_atoms")
    _require(len(parsed) == len(set(parsed)), "posres_duplicate_atom")
    _require(parsed == bb_ids, "posres_atoms_ne_backbone")
    return {"selection": "backbone", "force": float(expected_force), "atom_ids": parsed}


def parse_cg_mono_pdb(pdb_bytes):
    """Ordered CG rows from a martinize2 `-x` PDB: {resname, beadname, xyz_nm} (PDB Angstrom -> nm)."""
    rows = []
    for raw in pdb_bytes.decode("utf-8", "replace").splitlines():
        if not (raw.startswith("ATOM") or raw.startswith("HETATM")):
            continue
        _require(len(raw) >= 54, "pdb_atom_line_too_short")
        beadname = raw[12:16].strip()
        resname = raw[17:20].strip()
        try:
            x, y, z = float(raw[30:38]), float(raw[38:46]), float(raw[46:54])
        except ValueError as exc:                                   # noqa: BLE001
            raise Stage2AssetError("pdb_coord_not_float") from exc
        _require(beadname and resname, "pdb_name_empty")
        rows.append({"resname": resname, "beadname": beadname, "xyz_nm": [x / 10.0, y / 10.0, z / 10.0]})
    _require(rows, "pdb_no_atoms")
    return rows


def cross_derive_bead_domain(itp_atoms, cg_rows, include_solvent=True):
    """The packing-radii lookup domain, CROSS-DERIVED: the ITP [atoms] identity and the cg_mono ordered
    identity must agree row-for-row on (residue, bead_name); only then is the (resname, beadname) pair a
    domain member. The solvent bead (W/W) is added EXPLICITLY when declared covered."""
    _require(len(itp_atoms) == len(cg_rows), "itp_cg_row_count_ne:%d/%d" % (len(itp_atoms), len(cg_rows)))
    domain = []
    for i, (a, c) in enumerate(zip(itp_atoms, cg_rows)):
        _require(a["residue"] == c["resname"],
                 "itp_cg_resname_ne:row%d:%s/%s" % (i + 1, a["residue"], c["resname"]))
        _require(a["bead_name"] == c["beadname"],
                 "itp_cg_beadname_ne:row%d:%s/%s" % (i + 1, a["bead_name"], c["beadname"]))
        domain.append(bead_domain_key(a["residue"], a["bead_name"]))
    if include_solvent:
        domain.append(bead_domain_key(*SOLVENT_DOMAIN))            # W/W declared, therefore required
    return domain


# ---------------------------------------------------------------- registry.json
def build_registry_from_itps(itp_atoms_by_sequence, virtual_sites_by_sequence, ff_bytes):
    """Build the adapted registry with topology-effective dynamics masses.

    An eighth-column ITP mass is authoritative and survives atomtype adaptation; otherwise the adapted
    atomtype's SHA-pinned FF default is used.  Particle role is independently derived from the validated
    ``virtual_sitesn`` closure, never guessed from bead name alone.
    """
    canon = sorted(registry_mod.CANONICAL_SEQUENCES)
    _require(set(itp_atoms_by_sequence) == set(canon), "itp_atoms_coverage_ne_38")
    _require(set(virtual_sites_by_sequence) == set(canon), "vsite_registry_coverage_ne_38")
    try:
        ff_masses = registry_mod.load_frozen_ff_mass_table(ff_bytes)
    except registry_mod.Exact38RegistryError as exc:
        raise Stage2AssetError("registry_ff_mass_table_invalid:%s" % exc) from exc
    registry = {}
    for seq in canon:
        virtual_sites = virtual_sites_by_sequence[seq]
        _require(isinstance(virtual_sites, list)
                 and all(isinstance(v, dict) and frozenset(v) == _VSITE_KEYS for v in virtual_sites),
                 "vsite_registry_shape_invalid:%s" % seq)
        site_indices = {v["site"] for v in virtual_sites}
        beads = []
        for idx, a in enumerate(itp_atoms_by_sequence[seq]):
            native = a["native_type"]
            adapted = registry_mod.TYPE_SUBSTITUTIONS.get(native, native)
            _require(adapted in ff_masses, "adapted_type_not_in_ff:%s:%s" % (seq, adapted))
            if a["mass_override"] is None:
                model_mass = float(ff_masses[adapted])
                mass_source = "adapted_atomtype_ff_default"
            else:
                model_mass = float(a["mass_override"])
                mass_source = "itp_explicit_override"
            particle_role = "virtual_site" if idx in site_indices else "physical"
            if particle_role == "virtual_site":
                _require(mass_source == "itp_explicit_override" and model_mass == 0.0,
                         "virtual_site_mass_policy_invalid:%s:%d" % (seq, a["atom_nr"]))
            else:
                _require(model_mass > 0.0, "physical_particle_mass_not_positive:%s:%d" % (seq, a["atom_nr"]))
            beads.append({"row_ordinal": a["row_ordinal"], "atom_nr": a["atom_nr"],
                          "residue_index": a["residue_index"], "residue": a["residue"],
                          "bead_name": a["bead_name"], "cgnr": a["cgnr"],
                          "native_type": native, "adapted_type": adapted, "charge": a["charge"],
                          "model_mass": model_mass, "mass_source": mass_source,
                          "particle_role": particle_role})
        _require([b["row_ordinal"] for b in beads] == list(range(1, len(beads) + 1)),
                 "registry_row_ordinal_not_1_to_n:%s" % seq)
        registry[seq] = {"beads": beads}
    return registry


# ---------------------------------------------------------------- manifests / resolver / coverage
def build_file_manifest(bytes_by_sequence, relpath_template):
    """{seq: {path, size, sha256}} with ROOT-RELATIVE canonical paths (absolute paths are refused: the
    coordinator's reader resolves manifest paths under a fixed root)."""
    canon = sorted(registry_mod.CANONICAL_SEQUENCES)
    _require(set(bytes_by_sequence) == set(canon), "manifest_coverage_ne_38")
    manifest = {}
    for seq in canon:
        blob = bytes_by_sequence[seq]
        _require(isinstance(blob, (bytes, bytearray)) and blob, "manifest_bytes_empty:%s" % seq)
        relpath = relpath_template % seq
        _require(gates._is_canonical_relpath(relpath), "manifest_path_not_canonical:%s" % relpath)
        manifest[seq] = {"path": relpath, "size": len(blob), "sha256": _sha(blob)}
    return manifest


def native_itp_manifest_golden(itp_manifest):
    """The golden EXACTLY as validate_final_exact38_registry recomputes it (key subset + registry digest)."""
    canon = sorted(registry_mod.CANONICAL_SEQUENCES)
    canonical = {s: {k: itp_manifest[s][k] for k in registry_mod._ITP_MANIFEST_ENTRY_KEYS} for s in canon}
    return registry_mod._digest(canonical)


def build_resolver(domain, radii_source):
    """M3 packing resolver over the cross-derived (resname,beadname) domain; EXACT coverage, fallback 0."""
    _require(isinstance(radii_source, dict) and radii_source, "radii_source_empty")
    resolver, missing = {}, []
    for key in sorted(set(domain)):
        if key not in radii_source:
            missing.append(key)
            continue
        r = radii_source[key]
        _require(type(r) in (int, float) and r > 0, "radius_not_positive:%s" % key)
        resolver[key] = float(r)
    _require(not missing, "exact_coverage_fallback_hits:%d:%s" % (len(missing), ",".join(sorted(missing))))
    _require(set(resolver) == set(domain), "resolver_coverage_ne")
    return resolver


def build_coverage_receipt(domain, resolver, radii_file_sha256, radii_relpath):
    """The coverage receipt that enters the outer receipt: raw-file SHA + semantic resolver digest + the
    explicit fallback_hits=0 evidence and the solvent-bead declaration."""
    _require(gates._is_sha(radii_file_sha256), "radii_file_sha_invalid")
    solvent = bead_domain_key(*SOLVENT_DOMAIN)
    receipt = {"schema": "adapted-m3-packing-coverage-receipt-v0.1",
               "radii_relpath": radii_relpath, "radii_file_sha256": radii_file_sha256,
               "radius_nm_uniform": RADIUS_NM_EXACT,
               "domain_size": len(set(domain)), "resolved": len(resolver), "fallback_hits": 0,
               "solvent_bead_included": solvent in resolver,
               "resolver_digest": registry_mod._digest(resolver)}
    _require(receipt["solvent_bead_included"] is True, "solvent_bead_not_covered")
    _require(all(abs(v - RADIUS_NM_EXACT) < 1e-12 for v in resolver.values()), "radius_ne_exact_0_210")
    receipt["coverage_receipt_digest"] = registry_mod._digest(
        {k: v for k, v in receipt.items() if k != "coverage_receipt_digest"})
    return receipt


# ---------------------------------------------------------------- source closure
def build_source_closure(entries_bytes_by_relpath, exclude_relpaths=()):
    """{entries, payload_digest, closure_digest} in gates.verify_source_closure's exact shape: canonical
    relpaths, sorted, unique, and the golden-declaring path EXCLUDED (anti self-reference)."""
    excl = set(exclude_relpaths)
    entries = []
    for relpath in sorted(entries_bytes_by_relpath):
        if relpath in excl:
            continue
        _require(gates._is_canonical_relpath(relpath), "closure_relpath_not_canonical:%s" % relpath)
        blob = entries_bytes_by_relpath[relpath]
        _require(isinstance(blob, (bytes, bytearray)), "closure_bytes_invalid:%s" % relpath)
        entries.append({"relpath": relpath, "size": len(blob), "sha256": _sha(blob)})
    _require(entries, "closure_entries_empty")
    payload_digest = gates._digest(entries)
    closure_digest = gates._digest({"entries": entries, "payload_digest": payload_digest})
    return {"entries": entries, "payload_digest": payload_digest, "closure_digest": closure_digest}


def artifact_manifest_digest(itp_manifest, cg_manifest, resolver, coverage_receipt, registry, closure):
    """The single artifact digest that (with capture+intent) forms the attempt id."""
    return registry_mod._digest({"itp": itp_manifest, "cg": cg_manifest, "resolver": resolver,
                                 "coverage": coverage_receipt,
                                 "registry_digest": registry_mod._digest(registry),
                                 "closure_digest": closure["closure_digest"]})
