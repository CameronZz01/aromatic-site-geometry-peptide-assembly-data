"""Future-arm TPR-authoritative masses, independent of sealed exact38 contexts.

Read-only local binding. No trajectories, MD, SSH, implicit source discovery,
native-reference mass fallback, or old source-authenticated claims. The legacy
solute-prefix contract is retained; arbitrary molecule layouts are rejected.
"""
from __future__ import annotations

import ast
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import types

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
MORPH = HERE.parents[2] / "analysis/morphology"
sys.path.insert(0, str(MORPH / "scripts"))
sys.path.insert(0, str(MORPH / "wp2"))
import pairing_registry as PAIR
import wp2_m3_exact38_registry_v0_2 as OLD_REGISTRY
import wp2_m3_topology_adapter_v0_1 as ADAPTER
import M2_effective_topology_summary_20260907 as M2_DUMP

SCHEMA = "future-tpr-mass-context-v1"
REGISTRY_SCHEMA = "future-ordered-particle-registry-v1"
AA3 = dict(zip(("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL").split(),
               "ARNDCQEGHILKMFPSTWYV"))


class MassBindingError(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise MassBindingError(reason)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
        ensure_ascii=False, allow_nan=False).encode()).hexdigest()


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _check_identity(identity):
    require(isinstance(identity, dict) and {"path", "size", "sha256"} <= set(identity), "identity_missing")
    path = Path(identity["path"])
    require(path.is_absolute() and str(path) == identity["path"] and ".." not in path.parts, "identity_path_invalid")
    require(type(identity["size"]) is int and 0 < identity["size"] <= 256 * 1024 * 1024, "identity_size_invalid")
    require(isinstance(identity["sha256"], str) and len(identity["sha256"]) == 64
            and all(c in "0123456789abcdef" for c in identity["sha256"]), "identity_sha_invalid")
    return {key: identity[key] for key in ("path", "size", "sha256")}


def _read(identity):
    identity = _check_identity(identity)
    path = Path(identity["path"])
    require(path.is_file() and not path.is_symlink(), "identity_not_regular_nonsymlink")
    before = path.stat()
    require(before.st_size == identity["size"], "identity_size_mismatch")
    raw = path.read_bytes()
    after = path.stat()
    key = lambda st: (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    require(key(before) == key(after), "identity_changed_during_read")
    require(len(raw) == identity["size"] and _sha(raw) == identity["sha256"], "identity_sha_mismatch")
    return raw


def file_identity(path):
    """Describe explicit existing bytes, not production authority."""
    path = Path(path).absolute()
    require(path.is_file() and not path.is_symlink(), "source_not_regular_nonsymlink")
    raw = path.read_bytes()
    identity = {"path": str(path), "size": len(raw), "sha256": _sha(raw)}
    _read(identity)
    return identity


def _source(source, text=None):
    if isinstance(source, (str, Path)):
        source = file_identity(source)
    identity = _check_identity(source)
    if text is None:
        text = source.get("text")
    raw = _read(identity) if text is None else text.encode("utf-8")
    require(len(raw) == identity["size"] and _sha(raw) == identity["sha256"], "source_text_identity_mismatch")
    return raw.decode("utf-8"), identity


def _seal_registry(registry):
    registry["registry_digest"] = digest(registry)
    return registry


def build_registry_from_itp(native_itp, adapted_itp, ff, *, sequence, model,
                            n_molecules, molecule_name):
    """Build identity/model cross-check metadata from explicit ITP and FF bytes.

Each source is an absolute path or {path,size,sha256[,text]}. Embedded text is
hash-checked; it is not proof of current remote-file existence. FF is required;
TPR masses never fill missing FF/ITP cross-check metadata. Only model M2/M3 is
accepted, with M3's existing Q5/TC5 adapter, not a native-reference mass model.
"""
    require(model in ("M2", "M3"), "model_invalid_or_native_reference")
    require(type(n_molecules) is int and 1 <= n_molecules <= 100000, "molecule_count_invalid")
    require(isinstance(sequence, str) and len(sequence) in (3, 4)
            and all(c in AA3.values() for c in sequence), "sequence_not_tri_or_tetrapeptide")
    native, ni = _source(native_itp)
    adapted, ai = _source(adapted_itp)
    ff_text, fi = _source(ff)
    if model == "M2":
        require(native == adapted, "M2_native_adapted_differ")
    else:
        projected = ADAPTER.adapt_peptide_itp(native)
        require(projected["adapted_text"] == adapted, "M3_adaptation_not_exact_existing_adapter")
        ADAPTER.verify_only_types_changed(native, adapted)
    # Existing parsers are reused without their sealed exact38 validation gates.
    native_info = PAIR.parse_itp_text(native, molecule_name=molecule_name)
    adapted_info = PAIR.parse_itp_text(adapted, molecule_name=molecule_name)
    native_rows = OLD_REGISTRY._native_itp_atom_rows(native)
    adapted_rows = OLD_REGISTRY._native_itp_atom_rows(adapted)
    ff_masses = OLD_REGISTRY.parse_ff_atomtype_masses(ff_text)
    n = len(native_rows)
    require(n and len(adapted_rows) == native_info["bpm"] == adapted_info["bpm"] == n, "ITP_row_count_mismatch")
    sites = OLD_REGISTRY._native_itp_virtual_site_nrs(native, set(range(1, n + 1)))
    require(sites == OLD_REGISTRY._native_itp_virtual_site_nrs(adapted, set(range(1, n + 1))), "vsite_source_mismatch")
    beads, residues = [], []
    for ordinal, (a, b) in enumerate(zip(native_rows, adapted_rows), 1):
        require(a[:1] + a[2:] == b[:1] + b[2:], "ITP_non_type_columns_differ")
        require(int(a[0]) == ordinal and int(a[5]) > 0, "ITP_atom_order_or_cgnr_invalid")
        require(a[1] in ff_masses and b[1] in ff_masses, "FF_type_missing")
        require(all(math.isfinite(ff_masses[t]) and ff_masses[t] > 0 for t in (a[1], b[1])), "FF_mass_invalid")
        explicit = len(b) == 8
        mass = float(b[7]) if explicit else ff_masses[b[1]]
        role = "virtual_site" if ordinal in sites else "physical"
        require(math.isfinite(mass) and ((role == "virtual_site" and explicit and mass == 0)
                or (role == "physical" and mass > 0)), "source_mass_role_invalid")
        charge = float(b[6])
        require(math.isfinite(charge), "source_charge_invalid")
        residue = (int(b[2]), b[3])
        if not residues or residue != residues[-1]:
            residues.append(residue)
        beads.append({"row_ordinal": ordinal, "atom_nr": int(b[0]), "residue_index": int(b[2]),
            "residue": b[3], "bead_name": b[4], "cgnr": int(b[5]), "native_type": a[1],
            "adapted_type": b[1], "charge": charge, "model_mass": float(mass),
            "mass_source": "itp_explicit_override" if explicit else "adapted_atomtype_ff_default",
            "particle_role": role})
    require([r[0] for r in residues] == list(range(1, len(sequence) + 1)), "residue_indices_not_sequence_order")
    require("".join(AA3.get(r[1], "?") for r in residues) == sequence, "source_sequence_mismatch")
    return _seal_registry({"schema": REGISTRY_SCHEMA, "sequence": sequence, "model_variant": model,
        "n_molecules": n_molecules, "molecule_name": molecule_name, "beads": beads,
        "sources": {"native_itp": ni, "adapted_itp": ai, "ff": fi},
        "source_texts": {"native_itp": native, "adapted_itp": adapted, "ff": ff_text},
        "provenance": "FUTURE_EXPLICIT_BYTE_BINDING_NOT_PRODUCTION_AUTHENTICATION"})


def validate_registry(registry):
    require(isinstance(registry, dict) and registry.get("schema") == REGISTRY_SCHEMA, "registry_schema_invalid")
    content = {k: v for k, v in registry.items() if k != "registry_digest"}
    require(digest(content) == registry.get("registry_digest"), "registry_digest_mismatch")
    src = {key: {**registry["sources"][key], "text": registry["source_texts"][key]}
           for key in ("native_itp", "adapted_itp", "ff")}
    rebuilt = build_registry_from_itp(src["native_itp"], src["adapted_itp"], src["ff"],
        sequence=registry["sequence"], model=registry["model_variant"],
        n_molecules=registry["n_molecules"], molecule_name=registry["molecule_name"])
    require(registry == rebuilt, "registry_ne_bound_source_rebuild")
    return registry


def _legacy_mass_parser():
    """Extract exactly the existing standalone function, never import its launcher."""
    path = HERE / "first_paper_m3_mass_correction.py"
    tree = ast.parse(path.read_text())
    assignment = next(node for node in tree.body if isinstance(node, ast.Assign)
        and any(isinstance(target, ast.Name) and target.id == "OVERRIDE" for target in node.targets))
    body = ast.parse(ast.literal_eval(assignment.value))
    function = next(node for node in body.body if isinstance(node, ast.FunctionDef)
                    and node.name == "_correction_masses_from_dump")
    namespace = {"require": require}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(path), "exec"), namespace)
    return namespace[function.name]


def _identity_role_gate(ok, reason):
    # The old M2 atom parser is unchanged; its Atom-only rejection is replaced
    # ONLY for this private function instance. Original ptype is retained and
    # checked strictly against Atom/VSite + actual zero mass below.
    if reason != "unexpected_particle_role":
        require(ok, reason)


_PARSE_ATOMS = types.FunctionType(M2_DUMP.parse_atoms.__code__,
    {**M2_DUMP.parse_atoms.__globals__, "require": _identity_role_gate}, "parse_atoms_with_vsites")
_PARSE_MASSES = _legacy_mass_parser()


def _expanded_layout(text):
    """Read only envelope counts; atom syntax stays in the two existing parsers."""
    blocks, current, atom_counts, names = [], None, {}, {}
    natoms = nblocks = None
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("#atoms") and line.split("=", 1)[0].strip() == "#atoms":
            require(natoms is None, "duplicate_system_natoms")
            natoms = int(line.split("=", 1)[1])
        elif line.startswith("#molblock") and "=" in line:
            require(nblocks is None, "duplicate_molblock_count")
            nblocks = int(line.split("=", 1)[1])
        elif line.startswith("molblock (") and line.endswith("):"):
            current = {"block_index": int(line.split("(", 1)[1].split(")", 1)[0])}
            blocks.append(current)
        elif line.startswith("moltype") and "=" in line and current is not None:
            value = line.split("=", 1)[1].strip().split('"')
            require(len(value) == 3 and not value[2].strip() and "moltype_index" not in current, "molblock_type_invalid")
            current.update(moltype_index=int(value[0]), molecule_name=value[1])
        elif line.startswith("#molecules") and "=" in line and current is not None:
            require("count" not in current, "duplicate_molblock_molecules")
            current["count"] = int(line.split("=", 1)[1])
    for index, block in PAIR._moltype_blocks(text):
        require(index not in atom_counts, "duplicate_moltype_index")
        lines = [line.strip() for line in block.splitlines()]
        name = next(line for line in lines if line.startswith("name="))
        names[index] = name.split('"')[1]
        headers = [int(line.split("(", 1)[1].split(")", 1)[0]) for line in lines if line.startswith("atom (")]
        require(len(headers) == 2 and headers[0] == headers[1] and headers[0] > 0, "moltype_atom_header_invalid")
        atom_counts[index] = headers[0]
    require(natoms is not None and nblocks == len(blocks) > 0, "system_layout_header_missing")
    require([b["block_index"] for b in blocks] == list(range(nblocks)), "molblock_order_invalid")
    start = 0
    for block in blocks:
        require(set(block) == {"block_index", "moltype_index", "molecule_name", "count"}, "molblock_fields_missing")
        index = block["moltype_index"]
        require(index in names and names[index] == block["molecule_name"] and block["count"] > 0, "molblock_definition_mismatch")
        block.update(first_particle_index=start, beads_per_molecule=atom_counts[index])
        start += block["count"] * atom_counts[index]
        block["stop_particle_index"] = start
    require(start == natoms, "molblock_expansion_ne_system_natoms")
    return {"system_natoms": natoms, "molecule_blocks": blocks}


def parse_tpr_mass_dump(text, registry, *, expected_particle_indices=None):
    """Pure parser/cross-check. This alone is NOT a live-TPR binding receipt."""
    validate_registry(registry)
    parsed = PAIR.parse_tpr_dump_text(text, molecule_name=registry["molecule_name"],
                                     expected_ncopies=registry["n_molecules"])
    layout = _expanded_layout(text)
    block = next(block for index, block in PAIR._moltype_blocks(text) if index == parsed["moltype_index"])
    nb, nm = len(registry["beads"]), registry["n_molecules"]
    require(parsed["bpm"] == nb, "TPR_registry_bead_count_mismatch")
    masses, ptypes = _PARSE_MASSES(block, nb, registry["molecule_name"])
    atoms = _PARSE_ATOMS(block)
    require(len(atoms) == len(masses) == nb, "TPR_atom_mass_count_mismatch")
    for atom, bound, mass, ptype in zip(atoms, registry["beads"], masses, ptypes):
        require((atom["atom_id_1based"], atom["atomname"], atom["resnr"], atom["resname"], atom["native_type"])
            == (bound["atom_nr"], bound["bead_name"], bound["residue_index"], bound["residue"], bound["adapted_type"]),
            "TPR_particle_identity_mismatch")
        require(atom["mass"] == mass and math.isfinite(mass) and mass == bound["model_mass"], "TPR_mass_ne_source_model")
        require(math.isclose(atom["charge"], bound["charge"], rel_tol=0, abs_tol=1e-6), "TPR_charge_ne_source")
        require(ptype == atom["particle_role"] and ptype in ("Atom", "VSite"), "TPR_particle_type_invalid")
        require((ptype == "VSite") == (bound["particle_role"] == "virtual_site") == (mass == 0), "TPR_vsite_mass_role_mismatch")
        require(ptype == "VSite" or mass > 0, "TPR_physical_mass_nonpositive")
        if bound["mass_source"] == "itp_explicit_override":
            require(mass == bound["model_mass"], "TPR_explicit_override_mismatch")
    indices = list(range(nm * nb))
    require(layout["molecule_blocks"][0]["molecule_name"] == registry["molecule_name"]
            and layout["molecule_blocks"][0]["stop_particle_index"] == nm * nb, "solute_prefix_expansion_mismatch")
    if expected_particle_indices is not None:
        require(list(expected_particle_indices) == indices, "reader_particle_order_mismatch")
    molecule_masses = [list(masses) for _ in range(nm)]
    require(all(row == molecule_masses[0] for row in molecule_masses), "heterogeneous_molecule_masses")
    return {**layout, "schema": "future-tpr-mass-parsed-v1", "molecule_name": registry["molecule_name"],
        "n_molecules": nm, "beads_per_molecule": nb, "monomer_masses_amu": masses,
        "molecule_masses_amu": molecule_masses, "flat_masses_amu": masses * nm,
        "global_particle_indices": [indices[i * nb:(i + 1) * nb] for i in range(nm)],
        "ptypes": ptypes, "uniform_monomer_masses": True, "mass_authority": "ACTUAL_TPR",
        "native_reference_fallback": False, "parsed_dump_sha256": _sha(text.encode()),
        "registry_digest": registry["registry_digest"]}


def load_tpr_mass_context(tpr_identity, registry, *, native_itp_identity=None,
                         gmx_identity=None, dump_text=None, dump_identity=None,
                         native_itp_text=None, expected_particle_indices=None,
                         execution_env=None, timeout_seconds=60):
    """Bind existing TPR bytes to live gmx dump or an explicitly captured dump.

Supplied dump_identity must contain tpr/gmx identities, argv, returncode,
stdout_size and stdout_sha256. It binds a caller's capture, not proof of a new
subprocess execution. Live mode hashes both files before and after `gmx dump`.
"""
    validate_registry(registry)
    tpr = _check_identity(tpr_identity)
    _read(tpr)
    require(gmx_identity is not None, "gmx_identity_required")
    gmx = _check_identity(gmx_identity)
    require(type(timeout_seconds) is int and 1 <= timeout_seconds <= 120, "dump_timeout_not_bounded")
    for key in ("native_itp", "adapted_itp", "ff"):
        _read(registry["sources"][key])
    if native_itp_identity is not None:
        _, supplied = _source(native_itp_identity, native_itp_text)
        require(supplied == registry["sources"]["native_itp"], "native_ITP_identity_ne_registry")
    argv = [gmx["path"], "dump", "-s", tpr["path"]]
    if dump_text is None:
        require(dump_identity is None, "dump_identity_without_text")
        _read(gmx)
        env = dict(os.environ)
        env.update(execution_env or {})
        env.update(OMP_NUM_THREADS="1", GMX_MAXBACKUP="-1")
        result = subprocess.run(argv, cwd=Path(tpr["path"]).parent, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout_seconds)
        require(result.returncode == 0, "gmx_dump_failed:" + str(result.returncode))
        require(len(result.stdout) <= 256 * 1024 * 1024, "dump_stdout_too_large")
        dump_text = result.stdout.decode("utf-8")
        dump_identity = {"tpr": tpr, "gmx": gmx, "argv": argv, "returncode": 0,
            "stdout_size": len(result.stdout), "stdout_sha256": _sha(result.stdout),
            "stderr_sha256": _sha(result.stderr)}
        _read(gmx)
        mode = "LIVE_READ_ONLY_GMX_DUMP"
    else:
        require(isinstance(dump_text, str) and isinstance(dump_identity, dict), "bound_dump_receipt_required")
        require(dump_identity.get("tpr") == tpr and dump_identity.get("gmx") == gmx, "dump_input_identity_mismatch")
        require(dump_identity.get("argv") in (argv, argv + ["-param"])
                and dump_identity.get("returncode") == 0, "dump_command_mismatch")
        raw = dump_text.encode()
        require(dump_identity.get("stdout_size") == len(raw)
                and dump_identity.get("stdout_sha256") == _sha(raw), "dump_stdout_identity_mismatch")
        mode = "CALLER_CAPTURE_BOUND_TO_REVERIFIED_TPR_BYTES"
    parsed = parse_tpr_mass_dump(dump_text, registry, expected_particle_indices=expected_particle_indices)
    _read(tpr)
    for key in ("native_itp", "adapted_itp", "ff"):
        _read(registry["sources"][key])
    result = {**parsed, "schema": SCHEMA, "tpr": tpr, "gmx": gmx, "dump": dump_identity,
        "binding_mode": mode, "source_bindings": registry["sources"], "sequence": registry["sequence"],
        "model_variant": registry["model_variant"], "registry_beads": registry["beads"],
        "provenance": "FUTURE_TPR_BYTES_AND_ORDER_BOUND_NOT_OLD_AUTHENTICATION",
        "formal_science_admitted": False}
    result["context_digest"] = digest(result)
    return result
