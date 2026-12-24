"""Derive atoms, masses and virtual sites from the 38 native ITP files."""
from __future__ import annotations

import hashlib
import math
import os

_ATOMS_ID_KEYS = ("row_ordinal", "atom_nr", "residue_index", "residue", "bead_name", "cgnr", "native_type")
_VIRTUAL_SITE_KEYS = frozenset({"site", "function", "constructors", "site_mass", "constructor_masses", "weights"})
_CPP_CONDITION_MACROS = frozenset({"POSRES_FC", "POSRES", "FLEXIBLE"})


class Exact38ItpClosureError(Exception):
    pass


def _require(cond, err):
    if not cond:
        raise Exact38ItpClosureError(err)


def _is_canonical_relpath(p):
    if not (isinstance(p, str) and p) or p.startswith("/") or "\\" in p or "\x00" in p:
        return False
    return all(part and part not in (".", "..") for part in p.split("/"))


def parse_native_itp(itp_bytes):
    """Split the molecule ITP into its *default-preprocessed* sections."""
    _require(isinstance(itp_bytes, (bytes, bytearray)), "itp_not_bytes")
    sections, current, defined, frames = {}, None, set(), []

    def active():
        return True if not frames else frames[-1]["active"]

    for raw in bytes(itp_bytes).decode("utf-8").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("#"):
            _require(current not in ("atoms", "virtual_sitesn"),
                     "itp_cpp_directive_in_%s" % current)
            fields = line.split()
            directive = fields[0]
            if directive in ("#ifdef", "#ifndef"):
                _require(len(fields) == 2, "itp_cpp_condition_invalid")
                _require(fields[1] in _CPP_CONDITION_MACROS, "itp_cpp_macro_unsupported:%s" % fields[1])
                parent_active = active()
                condition = fields[1] in defined
                if directive == "#ifndef":
                    condition = not condition
                frames.append({"parent_active": parent_active, "condition": condition,
                               "else_seen": False, "active": parent_active and condition})
            elif directive == "#else":
                _require(len(fields) == 1 and frames and not frames[-1]["else_seen"],
                         "itp_cpp_else_invalid")
                frames[-1]["else_seen"] = True
                frames[-1]["active"] = frames[-1]["parent_active"] and not frames[-1]["condition"]
            elif directive == "#endif":
                _require(len(fields) == 1 and frames, "itp_cpp_endif_invalid")
                frames.pop()
            elif directive == "#define":
                _require(len(fields) == 3 and fields[1] == "POSRES_FC", "itp_cpp_define_invalid")
                if active():
                    defined.add(fields[1])
            else:
                _require(False, "itp_cpp_directive_unsupported:%s" % directive)
            continue
        if not active():
            continue
        if line.startswith("[") and line.endswith("]"):
            current = line[1:-1].strip().lower()
            sections.setdefault(current, [])
        else:
            _require(current is not None, "itp_data_before_section")
            sections[current].append(line)
    _require(not frames, "itp_cpp_unclosed_condition")
    return sections


def derive_itp_topology(itp_bytes, registry_beads):
    sections = parse_native_itp(itp_bytes)
    for name in sections:
        _require(not name.startswith("virtual_sites") or name == "virtual_sitesn",
                 "virtual_site_kind_unsupported:%s" % name)
    _require("atoms" in sections and sections["atoms"], "itp_no_atoms")

    atoms = []
    for idx, line in enumerate(sections["atoms"]):
        f = line.split()
        _require(len(f) in (7, 8), "itp_atom_fields")
        explicit_mass = None if len(f) == 7 else float(f[7])
        _require(explicit_mass is None or (math.isfinite(explicit_mass) and explicit_mass >= 0.0),
                 "itp_atom_explicit_mass_invalid")
        atoms.append({"row_ordinal": idx + 1, "atom_nr": int(f[0]), "native_type": f[1],
                      "residue_index": int(f[2]), "residue": f[3], "bead_name": f[4],
                      "cgnr": int(f[5]), "charge": float(f[6]), "explicit_mass": explicit_mass})
    n = len(atoms)

    _require(len(registry_beads) == n, "itp_atom_count_ne_registry")
    _require([b["row_ordinal"] for b in registry_beads] == list(range(1, n + 1)),
             "registry_beads_not_canonical_order")
    ref = registry_beads
    for a, b in zip(atoms, ref):
        for k in _ATOMS_ID_KEYS:
            _require(a[k] == b[k], f"itp_identity_ne_registry:{k}")
        _require(float(a["charge"]) == float(b["charge"]), "itp_identity_ne_registry:charge")
        _require(type(b.get("model_mass")) in (int, float) and math.isfinite(b["model_mass"])
                 and b["model_mass"] >= 0.0, "registry_model_mass_invalid")
        _require(b.get("mass_source") in ("itp_explicit_override", "adapted_atomtype_ff_default"),
                 "registry_mass_source_invalid")
        _require(b.get("particle_role") in ("physical", "virtual_site"), "registry_particle_role_invalid")
        if a["explicit_mass"] is None:
            _require(b["mass_source"] == "adapted_atomtype_ff_default", "registry_mass_source_ne_itp")
        else:
            _require(b["mass_source"] == "itp_explicit_override", "registry_mass_source_ne_itp")
            _require(float(b["model_mass"]) == a["explicit_mass"], "registry_model_mass_ne_itp")

    nr_to_idx = {}
    for i, a in enumerate(atoms):
        _require(a["atom_nr"] not in nr_to_idx, "itp_atom_nr_not_unique")
        nr_to_idx[a["atom_nr"]] = i

    virtual_sites = []
    seen_sites = set()
    for line in sections.get("virtual_sitesn", []):
        f = line.split()
        _require(len(f) == 6, "itp_virtual_sitesn_fields_ne_exact38")
        site_nr, function = int(f[0]), int(f[1])
        constructor_nrs = [int(x) for x in f[2:]]
        _require(function == 2, "itp_virtual_sitesn_function_unsupported")
        _require(site_nr in nr_to_idx, "itp_virtual_sitesn_site_unknown")
        _require(all(nr in nr_to_idx for nr in constructor_nrs), "itp_virtual_sitesn_constructor_unknown")
        site = nr_to_idx[site_nr]
        constructors = [nr_to_idx[nr] for nr in constructor_nrs]
        _require(site not in seen_sites, "itp_virtual_sitesn_site_duplicate")
        _require(site not in constructors and len(set(constructors)) == 4,
                 "itp_virtual_sitesn_constructors_invalid")
        _require(atoms[site]["explicit_mass"] == 0.0, "itp_virtual_site_mass_ne_zero")
        constructor_masses = [atoms[i]["explicit_mass"] for i in constructors]
        _require(all(type(m) is float and math.isfinite(m) and m > 0.0 for m in constructor_masses),
                 "itp_virtual_constructor_mass_not_explicit_positive")
        total_mass = math.fsum(constructor_masses)
        weights = [m / total_mass for m in constructor_masses]
        _require(ref[site]["particle_role"] == "virtual_site", "registry_virtual_site_role_ne_itp")
        for i in constructors:
            _require(ref[i]["particle_role"] == "physical", "registry_virtual_constructor_role_ne_itp")
        virtual_sites.append({"site": site, "function": function, "constructors": constructors,
                              "site_mass": 0.0, "constructor_masses": constructor_masses,
                              "weights": weights})
        seen_sites.add(site)

    for i, b in enumerate(ref):
        _require((b["particle_role"] == "virtual_site") == (i in seen_sites),
                 "registry_particle_role_ne_itp")

    edges = []
    seen_edge_pairs = set()
    for kind, sec in (("bond", "bonds"), ("constraint", "constraints")):
        for line in sections.get(sec, []):
            f = line.split()
            _require(len(f) >= 4, f"itp_{sec}_fields")
            ai, aj, b0 = int(f[0]), int(f[1]), float(f[3])
            _require(ai in nr_to_idx and aj in nr_to_idx, f"itp_{sec}_atom_nr_unknown")
            _require(b0 > 0, f"itp_{sec}_reference_length_not_positive")
            i, j = nr_to_idx[ai], nr_to_idx[aj]
            _require(i not in seen_sites and j not in seen_sites, "itp_virtual_site_in_bonded_edge")
            pair = (min(i, j), max(i, j))
            _require(pair not in seen_edge_pairs, "itp_bonded_edge_pair_duplicate")
            seen_edge_pairs.add(pair)
            edges.append({"i": i, "j": j, "reference_length_nm": b0, "kind": kind})

    adjacency = {i: set() for i in range(n)}
    for e in edges:
        adjacency[e["i"]].add(e["j"])
        adjacency[e["j"]].add(e["i"])
    bonded_graph = {i: sorted(adjacency[i]) for i in range(n)}

    row_ordinals = [b["row_ordinal"] for b in ref]
    _require(row_ordinals == list(range(1, n + 1)), "registry_row_ordinals_not_1_to_n")
    _require(all(frozenset(v) == _VIRTUAL_SITE_KEYS for v in virtual_sites), "virtual_site_keys_internal")
    return {"bonded_edges": edges, "bonded_graph": bonded_graph, "row_ordinals": row_ordinals,
            "virtual_sites": sorted(virtual_sites, key=lambda v: row_ordinals[v["site"]])}


def read_verified_itp(native_itp_manifest, sequence, itp_reader):
    _require(isinstance(native_itp_manifest, dict) and sequence in native_itp_manifest,
             "manifest_missing_sequence")
    entry = native_itp_manifest[sequence]
    _require(isinstance(entry, dict) and {"path", "size", "sha256"} <= set(entry), "manifest_entry_invalid")
    _require(_is_canonical_relpath(entry["path"]), "itp_manifest_path_not_canonical")
    raw = itp_reader(entry["path"])
    _require(isinstance(raw, (bytes, bytearray)), "itp_reader_not_bytes")
    _require(len(raw) == entry["size"], "itp_physical_size_ne")
    _require(hashlib.sha256(bytes(raw)).hexdigest() == entry["sha256"], "itp_physical_sha_ne")
    return bytes(raw)


def assert_no_symlink_components(source_root, relpath, islink=os.path.islink):
    _require(isinstance(source_root, str) and source_root, "source_root_invalid")
    parts = relpath.split("/")
    acc = source_root
    for part in parts:
        acc = os.path.join(acc, part)
        _require(not islink(acc), f"closure_symlink_component:{acc}")
    return acc
