#!<node-conda>/bin/python3
"""Bound non-GROMACS packing helper for adapted-M3 formal preparation.

The public supervisor invokes this file directly in three explicit modes.  ``prepare`` authenticates and
copies the frozen physical inputs and writes the two deterministic topology files; ``promote`` copies the
post-genion GRO to the sole system coordinate name; ``finalize`` validates that physical GRO and writes the
canonical packing receipt with O_EXCL+fsync+readback.  Every GROMACS command remains a
separate manifest ledger row -- this helper never calls subprocess, a shell, martinize2, or GROMACS.
"""
from __future__ import annotations

import hashlib
import json
import os
import stat
import sys

import wp2_m3_prep_physical_formats_v0_1 as physical
import wp2_m3_topology_adapter_v0_1 as topology_adapter


class PrepPackError(Exception):
    """Fail-closed packing-helper refusal."""


CONFIG_SCHEMA = "adapted-m3-preparation-packing-config-v0.1"
RECEIPT_SCHEMA = "adapted-m3-preparation-packing-receipt-v0.2"
RECEIPT_STATUS = "M3_PREP_PACKING_PASS"
N_PEPTIDES = 1200
ASSET_KEYS = ("native_itp", "martini_ff", "ions_itp", "solvents_itp", "water_gro",
              "radii", "resolver", "coverage_receipt", "monomer_em_mdp")
FROZEN_ASSET_SHA256 = {
    "martini_ff": "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894",
    "ions_itp": "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f",
    "solvents_itp": "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e",
    "water_gro": "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24",
    "radii": "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7",
    "resolver": "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec",
    "coverage_receipt": "c4ffcc8ad9a24c2542124543957e0ae7b33410689d00ab3fba583b72eeacd048",
}
FILE_ROW_KEYS = frozenset({"path", "size", "sha256"})
CONFIG_KEYS = frozenset({"schema", "work_root", "execution_run_id", "sequence", "replicate",
                         "six_seeds", "n_peptides", "cg_mono", "packing_assets",
                         "topology_includes", "mdp_files", "peptide_atom_facts", "config_digest"})


def _require(condition, reason):
    if not condition:
        raise PrepPackError(reason)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise PrepPackError("canonical_json_invalid:%s" % exc) from exc


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _digest(value):
    return _sha(_canonical_bytes(value))


def derive_adapted_itp(native_raw, expected_adapted_types):
    """Deterministically derive the actual simulated peptide ITP.

    Stage-2 freezes the native martinize2 bytes and the adapted registry.  The
    preparation work tree must contain the adapter output, not a native copy
    described by an adapted receipt.
    """
    _require(type(native_raw) is bytes and native_raw
             and not native_raw.startswith(b"\xef\xbb\xbf")
             and b"\r" not in native_raw,
             "packing_native_itp_bytes_invalid")
    try:
        native_text = native_raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise PrepPackError("packing_native_itp_not_utf8") from exc
    try:
        result = topology_adapter.adapt_peptide_itp(native_text)
        changed = topology_adapter.verify_only_types_changed(
            native_text, result["adapted_text"])
    except topology_adapter.AdapterError as exc:
        raise PrepPackError("packing_itp_adaptation_invalid:%s" % exc) from exc
    _require(result.get("idempotent") is True
             and len(changed) == result.get("n_changed")
             and all(topology_adapter.TYPE_SUBSTITUTIONS.get(old) == new
                     for _line, old, new in changed),
             "packing_itp_adapter_not_idempotent")
    adapted_text = result["adapted_text"]
    types, section = [], None
    for line in adapted_text.split("\n"):
        body = line.split(";", 1)[0].strip()
        if body.startswith("[") and body.endswith("]"):
            section = body[1:-1].strip().lower()
            continue
        if section == "atoms" and body:
            _require(not body.startswith("#"),
                     "packing_adapted_itp_cpp_in_atoms")
            fields = body.split()
            _require(len(fields) in (7, 8),
                     "packing_adapted_itp_atom_columns_ne_7_or_8")
            types.append(fields[1])
    _require(isinstance(expected_adapted_types, list)
             and types == expected_adapted_types,
             "packing_adapted_itp_types_ne_registry")
    adapted_raw = adapted_text.encode("utf-8")
    evidence = {
        "native_itp_sha256": _sha(native_raw),
        "n_changed": result["n_changed"],
        "change_receipt": result["receipt"],
        "change_receipt_digest": result["receipt_digest"],
    }
    _require(evidence["change_receipt_digest"] ==
             _digest(evidence["change_receipt"]),
             "packing_itp_change_receipt_digest_ne")
    return adapted_raw, evidence


def _read_nofollow(path):
    _require(isinstance(path, str) and path.startswith("/") and os.path.normpath(path) == path,
             "read_path_not_canonical_absolute")
    try:
        info = os.lstat(path)
    except OSError as exc:
        raise PrepPackError("read_path_missing:%s" % path) from exc
    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
             "read_path_not_regular:%s" % path)
    descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    chunks = []
    try:
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    return b"".join(chunks)


def _fsync_dir(path):
    descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _write_o_excl(path, raw, mode=0o600):
    _require(os.path.dirname(path) == os.path.realpath(os.path.dirname(path)),
             "write_parent_realpath_ne")
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags, mode)
    except FileExistsError as exc:
        raise PrepPackError("write_target_exists:%s" % os.path.basename(path)) from exc
    try:
        view = memoryview(bytes(raw))
        while view:
            written = os.write(descriptor, view)
            _require(written > 0, "write_short:%s" % os.path.basename(path))
            view = view[written:]
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    _require(_read_nofollow(path) == bytes(raw), "write_readback_ne:%s" % os.path.basename(path))
    _fsync_dir(os.path.dirname(path))


def _file_row(value, where):
    _require(isinstance(value, dict) and frozenset(value) == FILE_ROW_KEYS,
             "%s_file_row_keys_ne" % where)
    raw = _read_nofollow(value["path"])
    _require(type(value["size"]) is int and value["size"] > 0 and len(raw) == value["size"],
             "%s_size_ne" % where)
    _require(isinstance(value["sha256"], str) and len(value["sha256"]) == 64
             and _sha(raw) == value["sha256"], "%s_sha_ne" % where)
    return raw


def load_config(path, *, rehash_physical=True):
    raw = _read_nofollow(path)
    _require(raw and not raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf"),
             "packing_config_byte_shape_ne")
    try:
        value = json.loads(raw.decode("utf-8"), object_pairs_hook=lambda pairs: _pairs(pairs))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise PrepPackError("packing_config_json_invalid:%s" % exc) from exc
    _require(_canonical_bytes(value) == raw, "packing_config_not_exact_canonical")
    validate_config(value, rehash_physical=rehash_physical)
    return value


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        _require(key not in result, "packing_config_duplicate_key:%s" % key)
        result[key] = value
    return result


def validate_config(value, *, rehash_physical=True):
    _require(isinstance(value, dict) and frozenset(value) == CONFIG_KEYS,
             "packing_config_keys_ne")
    _require(value["schema"] == CONFIG_SCHEMA and value["n_peptides"] == N_PEPTIDES,
             "packing_config_identity_ne")
    _require(value["config_digest"] == _digest({k: v for k, v in value.items()
                                                  if k != "config_digest"}),
             "packing_config_digest_ne")
    root = value["work_root"]
    _require(isinstance(root, str) and root.startswith("/") and os.path.normpath(root) == root,
             "packing_work_root_not_canonical")
    _require(isinstance(value["execution_run_id"], str) and value["execution_run_id"]
             and isinstance(value["sequence"], str) and value["sequence"]
             and isinstance(value["replicate"], str) and value["replicate"].startswith("s"),
             "packing_config_run_identity_invalid")
    seeds = value["six_seeds"]
    expected_seed_keys = {"insert_seed", "genion_seed", "velocity_seed", "nvt_ld_seed",
                          "npt_ld_seed", "production_ld_seed"}
    _require(isinstance(seeds, dict) and set(seeds) == expected_seed_keys
             and all(type(seed) is int and 1 <= seed < (1 << 31) for seed in seeds.values()),
             "packing_config_six_seeds_invalid")
    _require(isinstance(value["cg_mono"], dict) and frozenset(value["cg_mono"]) == FILE_ROW_KEYS,
             "cg_mono_file_row_keys_ne")
    if rehash_physical:
        _file_row(value["cg_mono"], "cg_mono")
    assets = value["packing_assets"]
    _require(isinstance(assets, dict) and tuple(sorted(assets)) == tuple(sorted(ASSET_KEYS)),
             "packing_asset_roster_ne")
    for role in ASSET_KEYS:
        _require(isinstance(assets[role], dict) and frozenset(assets[role]) == FILE_ROW_KEYS,
                 "packing_asset_file_row_keys_ne:%s" % role)
        if rehash_physical:
            _file_row(assets[role], "packing_asset:%s" % role)
    _require(all(assets[role]["sha256"] == expected
                 for role, expected in FROZEN_ASSET_SHA256.items()),
             "packing_frozen_asset_sha_ne")
    includes = value["topology_includes"]
    _require(isinstance(includes, list) and len(includes) == 4,
             "packing_topology_includes_ne_4")
    include_roles = ("martini_ff", "native_itp", "solvents_itp", "ions_itp")
    for index, item in enumerate(includes):
        _require(isinstance(item, dict) and frozenset(item) == FILE_ROW_KEYS | {"relpath"},
                 "packing_include_row_keys_ne:%d" % index)
        if rehash_physical:
            _file_row({key: item[key] for key in FILE_ROW_KEYS}, "packing_include:%d" % index)
        _require(all(item[key] == assets[include_roles[index]][key]
                     for key in ("path", "size", "sha256")),
                 "packing_include_ne_exact_asset_order:%d" % index)
    mdps = value["mdp_files"]
    _require(isinstance(mdps, dict) and set(mdps) == {"em", "nvt", "npt", "production"},
             "packing_mdp_roster_ne")
    for phase, item in mdps.items():
        _require(isinstance(item, dict) and frozenset(item) == FILE_ROW_KEYS | {"relpath"},
                 "packing_mdp_row_keys_ne:%s" % phase)
        if rehash_physical:
            _file_row({key: item[key] for key in FILE_ROW_KEYS}, "packing_mdp:%s" % phase)
    facts = value["peptide_atom_facts"]
    expected_fact_keys = {"n_atoms", "atom_names", "adapted_types", "charges", "masses",
                          "bead_order", "particle_roles", "facts_digest"}
    _require(isinstance(facts, dict) and set(facts) == expected_fact_keys,
             "packing_peptide_facts_keys_ne")
    n_atoms = facts["n_atoms"]
    _require(type(n_atoms) is int and n_atoms > 0 and facts["bead_order"] == list(range(1, n_atoms + 1))
             and all(isinstance(facts[key], list) and len(facts[key]) == n_atoms
                     for key in ("atom_names", "adapted_types", "charges", "masses", "particle_roles")),
             "packing_peptide_facts_shape_ne")
    _require(facts["facts_digest"] == _digest({k: v for k, v in facts.items()
                                                if k != "facts_digest"}),
             "packing_peptide_facts_digest_ne")
    return True


def _assert_cli_seeds(config, insert_seed, genion_seed):
    _require(str(config["six_seeds"]["insert_seed"]) == insert_seed,
             "packing_cli_insert_seed_ne_config")
    _require(str(config["six_seeds"]["genion_seed"]) == genion_seed,
             "packing_cli_genion_seed_ne_config")


def prepare(config):
    validate_config(config, rehash_physical=False)
    root = config["work_root"]
    _require(os.path.isdir(root) and not os.path.islink(root) and os.path.realpath(root) == root
             and os.getcwd() == root, "packing_prepare_cwd_ne_bound")
    _require(os.listdir(root) == [], "packing_prepare_cwd_not_empty")
    assets = config["packing_assets"]
    copies = {
        "raw_cg_mono.pdb": config["cg_mono"],
        "martini_v3.0.0.itp": assets["martini_ff"],
        "martini_v3.0.0_ions_v1.itp": assets["ions_itp"],
        "martini_v3.0.0_solvents_v1.itp": assets["solvents_itp"],
        "vdwradii.dat": assets["radii"],
    }
    for relpath, row in copies.items():
        _write_o_excl(os.path.join(root, relpath), _file_row(row, "prepare:%s" % relpath))
    native_raw = _file_row(assets["native_itp"], "prepare:native_itp")
    adapted_raw, _adaptation = derive_adapted_itp(
        native_raw, config["peptide_atom_facts"]["adapted_types"])
    _write_o_excl(os.path.join(root, "PEP_0.itp"), adapted_raw)
    monomer = ("#include \"martini_v3.0.0.itp\"\n#include \"PEP_0.itp\"\n"
               "#include \"martini_v3.0.0_solvents_v1.itp\"\n"
               "#include \"martini_v3.0.0_ions_v1.itp\"\n\n[ system ]\n"
               "adapted-M3 formal-prep monomer\n\n[ molecules ]\nPEP_0 1\n").encode("ascii")
    full = ("#include \"martini_v3.0.0.itp\"\n#include \"PEP_0.itp\"\n"
            "#include \"martini_v3.0.0_solvents_v1.itp\"\n"
            "#include \"martini_v3.0.0_ions_v1.itp\"\n\n[ system ]\n"
            "adapted-M3 formal prep: 1200 peptides, 20 nm, 0.15 M\n\n[ molecules ]\n"
            "PEP_0 1200\n").encode("ascii")
    _write_o_excl(os.path.join(root, "monomer.top"), monomer)
    _write_o_excl(os.path.join(root, "topol.top"), full)
    return True


def promote(config):
    validate_config(config, rehash_physical=False)
    root = config["work_root"]
    _require(os.getcwd() == root and os.path.realpath(root) == root, "packing_promote_cwd_ne_bound")
    _write_o_excl(os.path.join(root, "system.gro"), _read_nofollow(os.path.join(root, "ions.gro")))
    return True


def finalize(config):
    validate_config(config, rehash_physical=False)
    root = config["work_root"]
    _require(os.getcwd() == root and os.path.realpath(root) == root, "packing_finalize_cwd_ne_bound")
    gro_raw = _read_nofollow(os.path.join(root, "system.gro"))
    try:
        gro = physical.parse_gro(gro_raw)
    except physical.PrepPhysicalFormatError as exc:
        raise PrepPackError(str(exc)) from exc
    peptide = config["peptide_atom_facts"]
    native_raw = _file_row(
        config["packing_assets"]["native_itp"], "finalize:native_itp")
    expected_itp, adaptation = derive_adapted_itp(
        native_raw, peptide["adapted_types"])
    physical_itp = _read_nofollow(os.path.join(root, "PEP_0.itp"))
    _require(physical_itp == expected_itp,
             "packing_physical_adapted_itp_ne_derivation")
    adapted_itp = {
        "relpath": "PEP_0.itp", "size": len(physical_itp),
        "sha256": _sha(physical_itp), **adaptation,
    }
    width = peptide["n_atoms"]
    _require(gro["n_atoms"] >= N_PEPTIDES * width, "packing_system_lt_1200_peptides")
    gro_names = [identity[2] for identity in gro["identities"]]
    for copy_index in range(N_PEPTIDES):
        start, stop = copy_index * width, (copy_index + 1) * width
        _require(gro_names[start:stop] == peptide["atom_names"],
                 "packing_peptide_atom_names_ne:%d" % copy_index)
    system = {"n_peptides": N_PEPTIDES, "peptide_atoms": width,
              "atom_names_digest": _digest(peptide["atom_names"]),
              "atom_types_digest": _digest(peptide["adapted_types"]),
              "charges_digest": _digest(peptide["charges"]),
              "masses_digest": _digest(peptide["masses"]),
              "order_digest": _digest(list(zip(peptide["atom_names"],
                                                  peptide["adapted_types"],
                                                  peptide["charges"], peptide["masses"])))}
    initial = {"relpath": "system.gro", "size": len(gro_raw), "sha256": _sha(gro_raw),
               "n_atoms": gro["n_atoms"], "identity_digest": _digest(gro["identities"]),
               "coordinates_digest": _digest(gro["coordinates"]),
               "box_matrix_digest": _digest(gro["box_matrix_nm"])}
    receipt = {"schema": RECEIPT_SCHEMA, "status": RECEIPT_STATUS,
               "execution_run_id": config["execution_run_id"], "sequence": config["sequence"],
               "replicate": config["replicate"], "six_seeds": config["six_seeds"],
               "cg_mono": config["cg_mono"], "packing_assets": config["packing_assets"],
               "topology_includes": config["topology_includes"],
               "mdp_files": config["mdp_files"], "adapted_itp": adapted_itp,
               "system_atoms": system,
               "initial_coordinates": initial}
    receipt["packing_receipt_digest"] = _digest(receipt)
    _write_o_excl(os.path.join(root, "packing_receipt.json"), _canonical_bytes(receipt))
    return receipt


def _parse_cli(argv):
    _require(len(argv) == 7 and argv[0] in ("prepare", "promote", "finalize")
             and argv[1] == "--config" and argv[3] == "--insert-seed"
             and argv[5] == "--genion-seed", "packing_cli_ne_exact")
    return argv[0], argv[2], argv[4], argv[6]


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    try:
        mode, path, insert_seed, genion_seed = _parse_cli(list(argv))
        config = load_config(path, rehash_physical=(mode == "prepare"))
        _assert_cli_seeds(config, insert_seed, genion_seed)
        {"prepare": prepare, "promote": promote, "finalize": finalize}[mode](config)
    except (PrepPackError, physical.PrepPhysicalFormatError) as exc:
        print("M3_PREP_PACK_STOP:%s" % exc, file=sys.stderr)
        return 2
    print("M3_PREP_PACK_%s_PASS:%s" % (mode.upper(), config["execution_run_id"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
