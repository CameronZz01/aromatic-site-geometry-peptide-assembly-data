"""Bound mechanics for the adapted-M3 actual-null cluster generator.

This module closes the gap between the accepted streaming/statistical layer and a real
``gmx insert-molecules`` invocation.  It does not grant authority and it has no remote
entrypoint.  A future B2-prep/common-null final bind must provide the physical paths,
toolchain record, manifests and one-shot authorization before constructing the private
``_BoundGenerator`` below.

The implementation is deliberately narrow:

* one deterministic normalized PDB template is serialized per sequence;
* every item uses one exact direct argv, a fresh output path and the bound environment;
* the physical GRO is re-read, ordered, box-checked and reduced immediately;
* primary and backup consume the same normalized frame and the same complete MIC contact
  set; the backup is the contract's residue-disjoint bipartite matching, not a callback;
* only canonical command/output/normalization digests survive after a successful item.

No statistical formula is implemented here.  The accepted stream runner and final
evaluator remain the only common-null statistical kernel.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import stat
import subprocess
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_actual_null_stream_runner_v0_1 as stream       # noqa: E402
import wp2_m3_component_ruler_v0_1 as component              # noqa: E402
import wp2_m3_exact38_itp_closure_adapter_v0_1 as adapter    # noqa: E402
import wp2_m3_graph_ruler_v0_2 as graph                      # noqa: E402
import wp2_m3_prep_physical_formats_v0_1 as physical         # noqa: E402
import wp2_m3_stage2_assets_v0_1 as assets                   # noqa: E402

GENERATOR_BINDING_SCHEMA = "adapted-m3-actual-null-cluster-generator-binding-v0.1"
TEMPLATE_SERIALIZATION_SCHEMA = "adapted-m3-null-normalized-template-serialization-v0.1"
GENERATION_RECEIPT_SCHEMA = "adapted-m3-actual-null-generation-item-v0.2"
ASSOCIATION_RECEIPT_SCHEMA = "adapted-m3-actual-null-dual-rule-association-v0.1"
COORDINATE_WRAP_SCHEMA = "adapted-m3-actual-null-coordinate-wrap-v0.1"
W_AUDIT_EVIDENCE_SCHEMA = "adapted-m3-actual-null-w-audit-evidence-v0.1"
COORDINATE_WRAP_RULE = "componentwise_canonical_modulo_into_[0,L);x_equal_L_maps_to_0"
GROMACS_VERSION_EXACT = "2026.0-conda_forge"
# B3 parameterization: the molecule count is no longer a module constant; it is passed in at construction (_BoundGenerator) or at call time
# (_validate_inserted_gro / _persist_w_audit_evidence). Below, only the default for the 0.15 M arm
# is kept for callers to reference; nothing inside the module reads it any more.
DEFAULT_N_MOLECULES = 600
RADIUS_NM = 0.21
SCALE = 1.0
BOX_TOLERANCE_NM = 1e-4
W_AUDIT_ITEM = ("DWW", 0)
W_AUDIT_SLICE_RELNAME = "actual_null_DWW_000_first_molecule_audit_slice.json"
FROZEN_RADII_SHA256 = "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7"
FROZEN_RESOLVER_DIGEST = "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec"
FROZEN_COVERAGE_RECEIPT_DIGEST = "0075685de423486c15b8528cfb8691dd82f3a1fbc557ce5e47164d12fd133a05"
FROZEN_REGISTRY_JSON_SHA256 = "d2400f1e4d9e52a3477a42cb704065d06070aeff593bd204369695ea5de4697b"
FROZEN_NATIVE_ITP_MANIFEST_SHA256 = "ca3068aeb6feed7ec5b456e563230256753a4489b82693827fadfd608c358f34"
FROZEN_CG_MONO_MANIFEST_SHA256 = "074e21a107828b2930ffe790ed1e4c695dddf4e7c702b6afa5452f2f29d6feed"
FROZEN_STAGE2_SOURCE_CLOSURE_DIGEST = "b043f36e1443d61cd29d80af2f2e9a3c6a87fe7e8684c0044d26df2e3882b3db"
FROZEN_NORMALIZER_SOURCE_SHA256 = "a74bc21000ab291281b2033c4b683b311cc0fe1f00da4258d7215d9ebaa3fdae"
_FILE_KEYS = frozenset({"path", "size", "sha256"})
_ASSET_KEYS = frozenset({"registry_json_sha256", "native_itp_sha256", "cg_mono_sha256",
                         "normalizer_source_sha256"})
_TEMPLATE_RECEIPT_KEYS = frozenset({
    "schema", "sequence", "raw_cg_mono", "native_itp", "registry_json_sha256",
    "asset_binding", "topology_digest", "template_normalization", "serialized_template",
    "serialized_coordinate_digest", "serialized_virtual_site_residual_max_nm",
    "raw_stage2_asset_rewritten", "template_serialization_digest"})


class ActualNullClusterGeneratorError(Exception):
    """Fail-closed refusal in the physical actual-null generator mechanics."""


def _require(condition, reason):
    if not condition:
        raise ActualNullClusterGeneratorError(reason)


def _delegate(fn, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except (stream.ActualNullStreamError, component.ComponentRulerError,
            adapter.Exact38ItpClosureError, graph.GraphRulerError,
            physical.PrepPhysicalFormatError, assets.Stage2AssetError) as exc:
        raise ActualNullClusterGeneratorError(str(exc)) from exc
    except stream.contract.ExecutionContractError as exc:
        raise ActualNullClusterGeneratorError(str(exc)) from exc


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise ActualNullClusterGeneratorError("canonical_json_invalid:%s" % exc) from exc


def _digest(value):
    return hashlib.sha256(_canonical_bytes(value)).hexdigest()


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _is_sha(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _read_nofollow(path):
    try:
        info = os.lstat(path)
    except OSError as exc:
        raise ActualNullClusterGeneratorError("physical_file_missing:%s:%s" % (path, exc)) from exc
    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
             "physical_file_not_regular:%s" % path)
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


def _persist_o_excl(path, raw, mode=0o400):
    _require(isinstance(raw, (bytes, bytearray)), "persist_body_not_bytes")
    parent = os.path.dirname(path)
    _require(os.path.isdir(parent) and not os.path.islink(parent),
             "persist_parent_not_plain_directory:%s" % parent)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags, mode)
    except FileExistsError as exc:
        raise ActualNullClusterGeneratorError("persist_target_exists:%s" % path) from exc
    try:
        view = memoryview(bytes(raw))
        while view:
            written = os.write(descriptor, view)
            _require(written > 0, "persist_short_write:%s" % path)
            view = view[written:]
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    _require(_read_nofollow(path) == bytes(raw), "persist_readback_ne:%s" % path)
    _fsync_dir(parent)
    return {"path": path, "size": len(raw), "sha256": _sha(raw)}


def _validated_row_bytes(row, reader, where):
    _require(isinstance(row, dict) and frozenset(row) == _FILE_KEYS,
             "%s_file_row_keys_ne" % where)
    _require(isinstance(row["path"], str) and row["path"], "%s_path_invalid" % where)
    _require(type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"]),
             "%s_file_row_invalid" % where)
    raw = reader(row["path"])
    _require(isinstance(raw, (bytes, bytearray)), "%s_reader_not_bytes" % where)
    raw = bytes(raw)
    _require(len(raw) == row["size"], "%s_size_ne" % where)
    _require(_sha(raw) == row["sha256"], "%s_sha_ne" % where)
    return raw


def _pdb_atom_line(serial, bead_name, residue, residue_index, xyz_nm):
    _require(type(serial) is int and 1 <= serial <= 99999, "pdb_serial_invalid")
    _require(isinstance(bead_name, str) and 1 <= len(bead_name) <= 4,
             "pdb_bead_name_invalid")
    _require(isinstance(residue, str) and 1 <= len(residue) <= 3, "pdb_residue_invalid")
    _require(type(residue_index) is int and 1 <= residue_index <= 9999, "pdb_residue_index_invalid")
    values = []
    for value in xyz_nm:
        _require(type(value) in (int, float) and math.isfinite(value), "pdb_coordinate_invalid")
        angstrom = float(value) * 10.0
        _require(-999.9995 < angstrom < 9999.9995, "pdb_coordinate_out_of_width")
        values.append(angstrom)
    return ("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00\n" %
            (serial, bead_name, residue, residue_index, *values))


def serialize_normalized_template_pdb(sequence, registry_beads, normalized_coords):
    """Canonical PDB bytes for one normalized insertion template.

    Coordinates are stored at PDB's 0.001-A precision.  The readback is checked against
    the exact ordered registry identity and the accepted virtual-site tolerance later.
    """
    _require(isinstance(sequence, str) and sequence, "template_sequence_invalid")
    _require(isinstance(registry_beads, list) and registry_beads,
             "template_registry_beads_empty")
    _require(isinstance(normalized_coords, list) and len(normalized_coords) == len(registry_beads),
             "template_coordinate_count_ne_registry")
    lines = []
    for index, (bead, xyz) in enumerate(zip(registry_beads, normalized_coords), 1):
        _require(isinstance(bead, dict), "template_registry_bead_not_object")
        lines.append(_pdb_atom_line(index, bead.get("bead_name"), bead.get("residue"),
                                    bead.get("residue_index"), xyz))
    lines.extend(("TER\n", "END\n"))
    raw = "".join(lines).encode("ascii")
    parsed = _delegate(assets.parse_cg_mono_pdb, raw)
    _require(len(parsed) == len(registry_beads), "serialized_template_rows_ne_registry")
    for index, (row, bead) in enumerate(zip(parsed, registry_beads)):
        _require((row["resname"], row["beadname"]) == (bead["residue"], bead["bead_name"]),
                 "serialized_template_identity_ne_registry:%d" % index)
        _require(all(abs(row["xyz_nm"][axis] - float(normalized_coords[index][axis])) <= 0.000051
                     for axis in range(3)), "serialized_template_coordinate_roundtrip_ne:%d" % index)
    return raw


def _rigid_translate_serialized_for_gate(serialized_coords, box_nm):
    """Place one no-box PDB molecule in the helper box without changing geometry."""
    _require(isinstance(serialized_coords, list) and serialized_coords,
             "serialized_template_coordinates_empty")
    _require(isinstance(box_nm, list) and len(box_nm) == 3,
             "serialized_template_helper_box_invalid")
    lo = [min(row[axis] for row in serialized_coords) for axis in range(3)]
    shift = [1.0 - lo[axis] for axis in range(3)]
    translated = [[float(row[axis]) + shift[axis] for axis in range(3)]
                  for row in serialized_coords]
    _require(all(0.0 <= row[axis] < float(box_nm[axis])
                 for row in translated for axis in range(3)),
             "serialized_template_rigid_translation_not_wrapped")
    return translated


def _render_normalized_template(sequence, cg_row, itp_row, registry_beads,
                                registry_json_sha256, reader, output_path):
    """Render the exact future template and receipt without touching ``output_path``."""
    _require(callable(reader), "template_reader_not_callable")
    _require(sequence in stream._CANON, "template_sequence_not_panel38")
    _require(registry_json_sha256 == FROZEN_REGISTRY_JSON_SHA256,
             "registry_json_sha_ne_frozen_stage2")
    _require(stream._normalizer_source_sha256() == FROZEN_NORMALIZER_SOURCE_SHA256,
             "normalizer_source_sha_ne_frozen_v0_4")
    cg_raw = _validated_row_bytes(cg_row, reader, "cg_mono:%s" % sequence)
    itp_raw = _validated_row_bytes(itp_row, reader, "native_itp:%s" % sequence)
    cg_rows = _delegate(assets.parse_cg_mono_pdb, cg_raw)
    _require(isinstance(registry_beads, list) and len(registry_beads) == len(cg_rows),
             "registry_cg_count_ne:%s" % sequence)
    for index, (cg, bead) in enumerate(zip(cg_rows, registry_beads)):
        _require((cg["resname"], cg["beadname"]) == (bead.get("residue"), bead.get("bead_name")),
                 "registry_cg_identity_ne:%s:%d" % (sequence, index))
    topology = _delegate(adapter.derive_itp_topology, itp_raw, registry_beads)
    asset_binding = {"registry_json_sha256": registry_json_sha256,
                     "native_itp_sha256": itp_row["sha256"],
                     "cg_mono_sha256": cg_row["sha256"],
                     "normalizer_source_sha256": stream._normalizer_source_sha256()}
    prepared = _delegate(stream._prepare_normalized_insert_template, sequence,
                         [row["xyz_nm"] for row in cg_rows], topology, asset_binding)
    pdb_raw = serialize_normalized_template_pdb(
        sequence, registry_beads, prepared["normalized_template_coords"])
    _require(isinstance(output_path, str) and output_path.startswith("/")
             and os.path.normpath(output_path) == output_path,
             "template_output_path_not_canonical_absolute")
    file_row = {"path": output_path, "size": len(pdb_raw), "sha256": _sha(pdb_raw)}
    parsed = _delegate(assets.parse_cg_mono_pdb, pdb_raw)
    serialized_coords = [row["xyz_nm"] for row in parsed]
    # Prove that the bytes actually handed to GROMACS, not only the unrounded in-memory
    # coordinates, satisfy the accepted function-2 reconstruction gate.  A ``-ci`` PDB
    # has no periodic box and its coherent molecule may legitimately be translated
    # outside the helper work box.  Keep those serialized bytes unchanged for GROMACS,
    # but apply one common rigid translation before the gate whose public contract
    # deliberately requires coordinates in [0,L).  Per-bead modulo is intentionally
    # forbidden here: it could hide a single bead displaced by a whole helper box.
    gate_coords = _rigid_translate_serialized_for_gate(
        serialized_coords, prepared["normalization"]["canonical_work_box_nm"])
    try:
        reconstruction = stream.recon_gates.mic_reconstruct(
            gate_coords, topology["bonded_graph"],
            prepared["normalization"]["canonical_work_box_nm"],
            topology["row_ordinals"], topology["virtual_sites"])
    except stream.recon_gates.ReconstructionGateError as exc:
        raise ActualNullClusterGeneratorError(
            "serialized_template_vsite_gate_failed:%s:%s" % (sequence, exc)) from exc
    receipt = {"schema": TEMPLATE_SERIALIZATION_SCHEMA, "sequence": sequence,
               "raw_cg_mono": dict(cg_row), "native_itp": dict(itp_row),
               "registry_json_sha256": registry_json_sha256,
               "asset_binding": asset_binding,
               "topology_digest": _digest(topology),
               "template_normalization": prepared["normalization"],
               "serialized_template": file_row,
               "serialized_coordinate_digest": _digest(serialized_coords),
               "serialized_virtual_site_residual_max_nm":
               float(reconstruction["virtual_site_residual_max_nm"]),
               "raw_stage2_asset_rewritten": False}
    receipt["template_serialization_digest"] = _digest(receipt)
    return ({"sequence": sequence, "topology": topology,
             "registry_beads": registry_beads, "asset_binding": asset_binding,
             "template_path": output_path, "template_receipt": receipt}, pdb_raw)


def preview_normalized_template(sequence, cg_row, itp_row, registry_beads,
                                registry_json_sha256, reader, output_path):
    """Pure deterministic preview used to pre-bind the one-shot combined control."""
    template, _raw = _render_normalized_template(
        sequence, cg_row, itp_row, registry_beads, registry_json_sha256,
        reader, output_path)
    _require(not os.path.lexists(output_path), "template_preview_target_not_fresh")
    return template


def prepare_normalized_template(sequence, cg_row, itp_row, registry_beads,
                                registry_json_sha256, reader, output_path):
    """Render, O_EXCL-persist and read back one pre-bound normalized template."""
    template, pdb_raw = _render_normalized_template(
        sequence, cg_row, itp_row, registry_beads, registry_json_sha256,
        reader, output_path)
    actual = _persist_o_excl(output_path, pdb_raw, mode=0o400)
    _require(actual == template["template_receipt"]["serialized_template"],
             "materialized_template_ne_preview")
    return template


def validate_exact38_template_domain(templates, *, native_itp_manifest_sha256,
                                     cg_mono_manifest_sha256, stage2_source_closure_digest):
    """Close the deferred A2 physical 38-row normalized-template manifest.

    The aggregate Stage-2 identities are the values frozen by the v0.4 ACK.  This
    function validates only mechanics; a future cluster final bind still has to re-read
    the physical aggregate manifests before calling it.
    """
    _require(isinstance(templates, dict) and set(templates) == set(stream._CANON),
             "normalized_template_domain_ne_panel38")
    _require(native_itp_manifest_sha256 == FROZEN_NATIVE_ITP_MANIFEST_SHA256,
             "native_itp_manifest_sha_ne_frozen_a2")
    _require(cg_mono_manifest_sha256 == FROZEN_CG_MONO_MANIFEST_SHA256,
             "cg_mono_manifest_sha_ne_frozen_a2")
    _require(stage2_source_closure_digest == FROZEN_STAGE2_SOURCE_CLOSURE_DIGEST,
             "stage2_source_closure_digest_ne_frozen_a2")
    rows, paths = [], []
    for sequence in stream._CANON:
        template = templates[sequence]
        _require(isinstance(template, dict) and template.get("sequence") == sequence,
                 "normalized_template_sequence_ne:%s" % sequence)
        receipt = template.get("template_receipt")
        _require(isinstance(receipt, dict) and frozenset(receipt) == _TEMPLATE_RECEIPT_KEYS
                 and receipt.get("schema") == TEMPLATE_SERIALIZATION_SCHEMA
                 and receipt.get("sequence") == sequence,
                 "normalized_template_receipt_identity_ne:%s" % sequence)
        _require(receipt["registry_json_sha256"] == FROZEN_REGISTRY_JSON_SHA256
                 and receipt["raw_stage2_asset_rewritten"] is False,
                 "normalized_template_stage2_binding_ne:%s" % sequence)
        _require(template.get("asset_binding") == receipt["asset_binding"]
                 and frozenset(receipt["asset_binding"]) == _ASSET_KEYS,
                 "normalized_template_asset_binding_ne:%s" % sequence)
        _require(template.get("topology") is not None
                 and receipt["topology_digest"] == _digest(template["topology"]),
                 "normalized_template_topology_digest_ne:%s" % sequence)
        _delegate(stream._validate_template_normalization, sequence, template["topology"],
                  template["asset_binding"], receipt["template_normalization"])
        claimed = receipt.get("template_serialization_digest")
        _require(_is_sha(claimed) and claimed == _digest(
            {key: value for key, value in receipt.items()
             if key != "template_serialization_digest"}),
            "normalized_template_receipt_digest_ne:%s" % sequence)
        row = receipt.get("serialized_template")
        _require(isinstance(row, dict) and frozenset(row) == _FILE_KEYS,
                 "normalized_template_file_row_ne:%s" % sequence)
        raw = _read_nofollow(row["path"])
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "normalized_template_file_bytes_ne:%s" % sequence)
        _require(row["path"] not in paths, "normalized_template_path_reused:%s" % sequence)
        paths.append(row["path"])
        rows.append({"sequence": sequence, "path": row["path"], "size": row["size"],
                     "sha256": row["sha256"], "template_serialization_digest": claimed})
    manifest = {"schema": "adapted-m3-null-normalized-template-manifest-v0.1",
                "native_itp_manifest_sha256": native_itp_manifest_sha256,
                "cg_mono_manifest_sha256": cg_mono_manifest_sha256,
                "stage2_source_closure_digest": stage2_source_closure_digest,
                "normalizer_source_sha256": FROZEN_NORMALIZER_SOURCE_SHA256,
                "rows": rows}
    manifest["normalized_template_manifest_digest"] = _digest(manifest)
    return manifest


def _maximum_matching(candidate_pairs):
    """Deterministic maximum bipartite matching with a canonical witness."""
    adjacency = {}
    for left, right in sorted(set(candidate_pairs)):
        adjacency.setdefault(left, []).append(right)
    match_right = {}

    def augment(left, seen):
        for right in adjacency.get(left, []):
            if right in seen:
                continue
            seen.add(right)
            if right not in match_right or augment(match_right[right], seen):
                match_right[right] = left
                return True
        return False

    for left in sorted(adjacency):
        augment(left, set())
    return sorted((left, right) for right, left in match_right.items())


def _cell_index(coord, box, counts):
    out = []
    for axis in range(3):
        value = coord[axis]
        _require(type(value) in (int, float) and math.isfinite(value)
                 and 0.0 <= value < box[axis], "association_coordinate_not_wrapped")
        out.append(min(counts[axis] - 1, int(float(value) * counts[axis] / box[axis])))
    return tuple(out)


def _complete_contact_map(frame, residue_indices):
    """All inter-molecule contacts via a periodic cell list.

    Cell widths are >= cutoff, so the 27 adjacent cells are complete.  Every bead pair
    is visited once; primary and backup therefore consume exactly the same contact map.
    """
    box, peptides = _delegate(graph._validate_frame, frame)
    pids = sorted(peptides)
    _require(isinstance(residue_indices, list) and residue_indices
             and all(type(value) is int and value > 0 for value in residue_indices),
             "association_residue_indices_invalid")
    counts = [max(2, int(math.floor(length / graph.CUTOFF_NM))) for length in box]
    cells, beads = {}, []
    for molecule, pid in enumerate(pids):
        entry = peptides[pid]
        _require(len(entry["coords"]) == len(residue_indices),
                 "association_beads_ne_residue_index:%s" % pid)
        for bead_index, (coord, offset) in enumerate(zip(entry["coords"], entry["image_offsets"])):
            global_index = len(beads)
            record = {"global": global_index, "molecule": molecule, "pid": pid,
                      "bead": bead_index, "residue": residue_indices[bead_index],
                      "coord": coord, "offset": offset}
            beads.append(record)
            cells.setdefault(_cell_index(coord, box, counts), []).append(record)

    contacts = {}
    cutoff2 = graph.CUTOFF_NM * graph.CUTOFF_NM
    for left in beads:
        cell = _cell_index(left["coord"], box, counts)
        neighbours = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbours.add(((cell[0] + dx) % counts[0],
                                    (cell[1] + dy) % counts[1],
                                    (cell[2] + dz) % counts[2]))
        for neighbour in sorted(neighbours):
            for right in cells.get(neighbour, ()):
                if right["global"] <= left["global"] or right["molecule"] == left["molecule"]:
                    continue
                if left["pid"] < right["pid"]:
                    u, v = left, right
                else:
                    u, v = right, left
                d2, shift = 0.0, []
                for axis in range(3):
                    delta = v["coord"][axis] - u["coord"][axis]
                    q = int(round(delta / box[axis]))
                    wrapped = delta - box[axis] * q
                    d2 += wrapped * wrapped
                    shift.append(u["offset"][axis] - v["offset"][axis] - q)
                if d2 <= cutoff2:
                    key = (u["pid"], v["pid"])
                    contacts.setdefault(key, []).append({
                        "bead_pair": (u["bead"], v["bead"]),
                        "residue_pair": (u["residue"], v["residue"]),
                        "shift": tuple(shift)})
    return box, pids, contacts


def _rule_edges(contacts, rule):
    _require(rule in (stream.nullv.PRIMARY_RULE, stream.nullv.BACKUP_RULE),
             "association_rule_invalid")
    edges, evidence = {}, []
    for pair in sorted(contacts):
        rows = contacts[pair]
        shifts = {row["shift"] for row in rows}
        _require(len(shifts) == 1,
                 "molecule_pair_shift_inconsistent:%s~%s:%s" %
                 (pair[0], pair[1], sorted(shifts)))
        pair_key = "bead_pair" if rule == stream.nullv.PRIMARY_RULE else "residue_pair"
        witness = _maximum_matching([row[pair_key] for row in rows])
        if len(witness) < 2:
            continue
        shift = list(next(iter(shifts)))
        edges[pair] = shift
        evidence.append({"u": pair[0], "v": pair[1], "matching_size": len(witness),
                         "witness": [list(value) for value in witness],
                         "corrected_shift": shift})
    return edges, evidence


def _rule_summary(pids, contacts, rule):
    edges, evidence = _rule_edges(contacts, rule)
    components = component._components_from_edges(pids, edges)
    analyses = [component._analyze_component(members, edges) for members in components]
    result = {"rule": rule, "n_molecules": len(pids), "n_edges": len(edges),
              "n_components": len(components),
              "largest_n": max((len(members) for members in components), default=0),
              "p_assoc": int(any(row["winding_rank"] > 0 for row in analyses)),
              "edges": evidence,
              "component_winding": [{"members": row["members"], "size": row["size"],
                                     "winding_rank": row["winding_rank"]} for row in analyses]}
    result["rule_receipt_digest"] = _digest(result)
    return result


def reduce_same_frame_dual_rule(frame, registry_beads, association_contract_bytes):
    """Return primary+backup outcomes from one complete, shared normalized frame.

    The primary result is cross-checked against the accepted graph ruler for small test
    frames; production uses the equivalent cell-list contact enumeration to avoid an
    infeasible 38,000 x O(1200^2) molecule-pair scan.
    """
    _delegate(graph.verify_association_contract, association_contract_bytes)
    _require(isinstance(registry_beads, list) and registry_beads,
             "association_registry_beads_empty")
    residue_indices = [bead.get("residue_index") for bead in registry_beads]
    box, pids, contacts = _complete_contact_map(frame, residue_indices)
    primary = _rule_summary(pids, contacts, stream.nullv.PRIMARY_RULE)
    backup = _rule_summary(pids, contacts, stream.nullv.BACKUP_RULE)
    receipt = {"schema": ASSOCIATION_RECEIPT_SCHEMA,
               "association_contract_sha256": graph.FROZEN_ASSOCIATION_CONTRACT_SHA256,
               "contact_comparator": graph.CONTACT_COMPARATOR,
               "corrected_shift_formula": graph.CORRECTED_SHIFT_FORMULA,
               "box_nm": box, "frame_digest": graph._digest(frame),
               "shared_contact_map": True,
               "contacting_molecule_pairs": len(contacts),
               "primary": primary, "backup": backup}
    receipt["association_receipt_digest"] = _digest(receipt)
    return receipt


def _box_tokens(box_nm):
    _require(isinstance(box_nm, list) and len(box_nm) == 3, "generation_box_shape_invalid")
    tokens = []
    for value in box_nm:
        _require(type(value) in (int, float) and math.isfinite(value)
                 and value > 2.0 * graph.CUTOFF_NM, "generation_box_invalid")
        token = ("%.8f" % float(value)).rstrip("0").rstrip(".")
        tokens.append(token if "." in token else token + ".0")
    return tokens


def _validate_inserted_gro(raw, box_nm, registry_beads, *, n_molecules):
    parsed = _delegate(physical.parse_gro, raw)
    n_beads = len(registry_beads)
    _require(type(n_molecules) is int and n_molecules > 0,
             "validate_n_molecules_invalid")
    _require(parsed["n_atoms"] == n_molecules * n_beads,
             "inserted_atom_count_ne_%d_times_beads" % n_molecules)
    for molecule in range(n_molecules):
        block = parsed["identities"][molecule * n_beads:(molecule + 1) * n_beads]
        _require([(row[1], row[2]) for row in block] ==
                 [(bead["residue"], bead["bead_name"]) for bead in registry_beads],
                 "inserted_identity_order_ne_template:%d" % molecule)
    expected_box = [[float(box_nm[0]), 0.0, 0.0],
                    [0.0, float(box_nm[1]), 0.0],
                    [0.0, 0.0, float(box_nm[2])]]
    _require(_delegate(physical.matrix_close, parsed["box_matrix_nm"], expected_box,
                       BOX_TOLERANCE_NM), "inserted_box_roundtrip_ne")
    wrapping = canonical_wrap_coordinates(parsed["coordinates"], box_nm)
    return {"physical": parsed, "wrapped_coordinates": wrapping["wrapped_coordinates"],
            "coordinate_wrapping": wrapping["receipt"]}


def canonical_wrap_coordinates(raw_coordinates, box_nm):
    """Canonical modulo wrap of decoded physical coordinates into ``[0,L)``.

    ``gmx insert-molecules`` is allowed to emit coordinates outside the primary box.
    The raw GRO remains the physical authority and is never rewritten.  Only its decoded
    coordinates are transformed, component by component, before virtual-site
    normalization and both graph rules.  Exact positive multiples (including ``x==L``)
    map to canonical ``+0.0``; non-finite inputs STOP.
    """
    _require(isinstance(raw_coordinates, list) and raw_coordinates,
             "wrap_raw_coordinates_empty")
    _require(isinstance(box_nm, list) and len(box_nm) == 3,
             "wrap_box_shape_invalid")
    box = []
    for axis, value in enumerate(box_nm):
        _require(type(value) in (int, float) and math.isfinite(value) and value > 0.0,
                 "wrap_box_invalid:%d" % axis)
        box.append(float(value))
    raw, wrapped, outside = [], [], 0
    for row_index, xyz in enumerate(raw_coordinates):
        _require(isinstance(xyz, (list, tuple)) and len(xyz) == 3,
                 "wrap_coordinate_shape_invalid:%d" % row_index)
        raw_row, wrapped_row = [], []
        for axis, value in enumerate(xyz):
            _require(type(value) in (int, float) and math.isfinite(value),
                     "wrap_coordinate_not_finite:%d:%d" % (row_index, axis))
            number = float(value)
            raw_row.append(number)
            if number < 0.0 or number >= box[axis]:
                outside += 1
            canonical = number % box[axis]
            # Python's finite positive-divisor modulo is already [0,L), but make
            # the equality and signed-zero convention explicit and auditable.
            if canonical == box[axis]:
                canonical = 0.0
            if canonical == 0.0:
                canonical = 0.0
            _require(0.0 <= canonical < box[axis],
                     "wrap_coordinate_not_in_half_open_box:%d:%d" % (row_index, axis))
            wrapped_row.append(canonical)
        raw.append(raw_row); wrapped.append(wrapped_row)
    receipt = {"schema": COORDINATE_WRAP_SCHEMA,
               "box_nm": box, "coordinate_rows": len(raw),
               "coordinate_components": 3 * len(raw),
               "n_components_outside_before_wrap": outside,
               "raw_coordinate_digest": _digest(raw),
               "wrapped_coordinate_digest": _digest(wrapped),
               "rule": COORDINATE_WRAP_RULE}
    receipt["coordinate_wrap_digest"] = _digest(receipt)
    return {"raw_coordinates": raw, "wrapped_coordinates": wrapped, "receipt": receipt}


def _persist_w_audit_evidence(*, work_root, item, raw_output, parsed,
                              wrapped_coordinates, coordinate_wrapping, topology,
                              first_normalized_peptide, n_molecules):
    """Retain one independently reproducible molecule slice, never a full tree.

    The complete physical GRO is already bound by size/SHA, ordered identity and box
    before this function is called, but it is not retained after success.  This manifest
    stores only molecule zero's raw, wrapped and post-vsite coordinates plus the exact
    topology slice needed to reproduce them.  One molecule is not the 1200-molecule
    coordinate tree, preserving the frozen ``full_coordinate_trees_persisted=0`` rule.
    """
    _require((item.get("sequence"), item.get("ordinal")) == W_AUDIT_ITEM,
             "w_audit_item_identity_ne_predeclared")
    _require(isinstance(parsed, dict) and parsed.get("n_atoms") > 0,
             "w_audit_parsed_gro_invalid")
    n_beads = len(topology.get("row_ordinals", ()))
    _require(type(n_molecules) is int and n_molecules > 0,
             "w_audit_n_molecules_invalid")
    _require(n_beads > 0 and parsed["n_atoms"] == n_molecules * n_beads,
             "w_audit_full_tree_shape_ne_bound_topology")
    _require(isinstance(first_normalized_peptide, dict)
             and len(first_normalized_peptide.get("coords", ())) == n_beads
             and len(first_normalized_peptide.get("image_offsets", ())) == n_beads,
             "w_audit_first_normalized_peptide_invalid")
    raw_slice = parsed["coordinates"][:n_beads]
    wrapped_slice = wrapped_coordinates[:n_beads]
    normalized_slice = first_normalized_peptide["coords"]
    slice_wrap = canonical_wrap_coordinates(raw_slice, coordinate_wrapping["box_nm"])
    _require(slice_wrap["wrapped_coordinates"] == wrapped_slice,
             "w_audit_slice_wrap_ne_full_wrap")
    try:
        reconstruction = stream.recon_gates.mic_reconstruct(
            normalized_slice, topology["bonded_graph"], coordinate_wrapping["box_nm"],
            topology["row_ordinals"], topology["virtual_sites"])
    except stream.recon_gates.ReconstructionGateError as exc:
        raise ActualNullClusterGeneratorError(
            "w_audit_slice_reconstruction_failed:%s" % exc) from exc
    manifest_path = os.path.join(work_root, W_AUDIT_SLICE_RELNAME)
    _require(not os.path.lexists(manifest_path), "w_audit_evidence_target_preexists")
    manifest = {
        "schema": W_AUDIT_EVIDENCE_SCHEMA,
        "sequence": item["sequence"], "ordinal": item["ordinal"],
        "seed": item["seed"], "box_replicate": item["box_replicate"],
        "full_raw_gro_binding": {**dict(raw_output),
                                 "n_atoms": parsed["n_atoms"],
                                 "identity_order_verified": True,
                                 "box_matrix_nm": parsed["box_matrix_nm"]},
        "full_coordinate_wrap_binding": dict(coordinate_wrapping),
        "slice_molecule_index": 0, "slice_molecules": 1,
        "full_tree_molecules": n_molecules,
        "ordered_gro_identities": parsed["identities"][:n_beads],
        "raw_coordinates": raw_slice, "wrapped_coordinates": wrapped_slice,
        "post_vsite_normalized_coordinates": normalized_slice,
        "post_vsite_image_offsets": first_normalized_peptide["image_offsets"],
        "topology_slice": {"row_ordinals": topology["row_ordinals"],
                           "bonded_graph_rows": [
                               {"index": index,
                                "neighbours": topology["bonded_graph"][index]}
                               for index in sorted(topology["bonded_graph"])],
                           "virtual_sites": topology["virtual_sites"],
                           "topology_digest": _digest(topology)},
        "slice_raw_coordinate_digest": _digest(raw_slice),
        "slice_wrapped_coordinate_digest": _digest(wrapped_slice),
        "slice_post_vsite_coordinate_digest": _digest(normalized_slice),
        "slice_coordinate_wrap_digest": slice_wrap["receipt"]["coordinate_wrap_digest"],
        "slice_constructor_residual_max_nm":
        float(reconstruction["virtual_site_residual_max_nm"]),
        "complete_raw_gro_persisted": False,
        "full_coordinate_tree_persisted": False,
        "independent_recompute":
        "wrap_raw_slice_then_normalize_and_mic_reconstruct_with_topology_slice"}
    manifest["w_audit_evidence_digest"] = _digest(manifest)
    manifest_file = _persist_o_excl(
        manifest_path, _canonical_bytes(manifest), mode=0o400)
    return {"schema": W_AUDIT_EVIDENCE_SCHEMA,
            "first_molecule_slice_manifest": manifest_file,
            "w_audit_evidence_digest": manifest["w_audit_evidence_digest"],
            "persisted_molecules": 1, "full_tree_molecules": n_molecules,
            "full_coordinate_trees_persisted": 0}


def preview_generator_binding(*, templates, gmx_realpath, gromacs_version, env,
                              work_root, radii_row, association_contract_bytes):
    """Render the exact generator binding before any combined-AUTH write.

    The radii *identity* is validated here; the materializing constructor reopens the
    physical copy and proves it is byte-identical after the one-shot claim exists.
    """
    _require(isinstance(templates, dict) and templates, "generator_templates_empty")
    _require(isinstance(gmx_realpath, str) and gmx_realpath.startswith("/")
             and os.path.normpath(gmx_realpath) == gmx_realpath,
             "generator_gmx_path_invalid")
    _require(gromacs_version == GROMACS_VERSION_EXACT,
             "generator_gromacs_version_ne_frozen")
    _require(isinstance(env, dict) and env.get("GMX_MAXBACKUP") == "-1"
             and all(isinstance(k, str) and isinstance(v, str) for k, v in env.items()),
             "generator_env_invalid")
    _delegate(stream.contract.assert_env_clean, env)
    _require(isinstance(work_root, str) and work_root.startswith("/")
             and os.path.normpath(work_root) == work_root
             and os.path.isdir(work_root) and not os.path.islink(work_root),
             "generator_work_root_not_plain_directory")
    _delegate(graph.verify_association_contract, association_contract_bytes)
    _require(isinstance(radii_row, dict) and frozenset(radii_row) == _FILE_KEYS,
             "generator_radii_row_keys_ne")
    _require(type(radii_row["size"]) is int and radii_row["size"] > 0
             and _is_sha(radii_row["sha256"])
             and radii_row["sha256"] == FROZEN_RADII_SHA256,
             "generator_radii_row_ne_frozen_identity")
    _require(os.path.basename(radii_row["path"]) == "vdwradii.dat"
             and os.path.dirname(radii_row["path"]) == work_root,
             "generator_radii_not_work_root_vdwradii")
    template_digests, template_paths = {}, []
    for sequence, value in sorted(templates.items()):
        receipt = value.get("template_receipt") if isinstance(value, dict) else None
        digest = receipt.get("template_serialization_digest") \
            if isinstance(receipt, dict) else None
        path = value.get("template_path") if isinstance(value, dict) else None
        _require(sequence in stream._CANON and _is_sha(digest),
                 "generator_template_receipt_invalid:%s" % sequence)
        _require(isinstance(path, str) and path.startswith(work_root + os.sep)
                 and os.path.normpath(path) == path,
                 "generator_template_path_outside_work_root:%s" % sequence)
        template_paths.append(path)
        template_digests[sequence] = digest
    _require(len(template_paths) == len(set(template_paths)),
             "generator_template_paths_not_unique")
    binding = {"schema": GENERATOR_BINDING_SCHEMA, "gmx_realpath": gmx_realpath,
               "gromacs_version": gromacs_version, "env": dict(env),
               "work_root": work_root, "radii": dict(radii_row),
               "resolver_digest": FROZEN_RESOLVER_DIGEST,
               "coverage_receipt_digest": FROZEN_COVERAGE_RECEIPT_DIGEST,
               "exact_domain_keys": 43, "fallback_hits": 0,
               "m2_resolver_reused": False,
               "association_contract_sha256": graph.FROZEN_ASSOCIATION_CONTRACT_SHA256,
               "templates": template_digests,
               "normalizer_source_sha256": stream._normalizer_source_sha256()}
    binding["generator_binding_digest"] = _digest(binding)
    return binding


class _BoundGenerator:
    """Sequential fixed generator used only after a combined AUTH has been consumed."""

    def __init__(self, *, templates, gmx_realpath, gromacs_version, env, work_root,
                 radii_row, association_contract_bytes, command_runner, n_molecules):
        _require(isinstance(templates, dict) and templates, "generator_templates_empty")
        _require(isinstance(gmx_realpath, str) and gmx_realpath.startswith("/"),
                 "generator_gmx_path_invalid")
        _require(gromacs_version == GROMACS_VERSION_EXACT, "generator_gromacs_version_ne_frozen")
        _require(isinstance(env, dict) and env.get("GMX_MAXBACKUP") == "-1"
                 and all(isinstance(k, str) and isinstance(v, str) for k, v in env.items()),
                 "generator_env_invalid")
        _delegate(stream.contract.assert_env_clean, env)
        _require(os.path.isdir(work_root) and not os.path.islink(work_root),
                 "generator_work_root_not_plain_directory")
        _require(callable(command_runner), "generator_command_runner_not_callable")
        _delegate(graph.verify_association_contract, association_contract_bytes)
        _require(isinstance(radii_row, dict) and frozenset(radii_row) == _FILE_KEYS,
                 "generator_radii_row_keys_ne")
        radii_raw = _read_nofollow(radii_row["path"])
        _require(len(radii_raw) == radii_row["size"] and _sha(radii_raw) == radii_row["sha256"]
                 and radii_row["sha256"] == FROZEN_RADII_SHA256,
                 "generator_radii_row_ne_frozen_physical")
        _require(os.path.basename(radii_row["path"]) == "vdwradii.dat"
                 and os.path.dirname(radii_row["path"]) == work_root,
                 "generator_radii_not_work_root_vdwradii")
        _require(type(n_molecules) is int and n_molecules > 0,
                 "generator_n_molecules_invalid")
        self.n_molecules = n_molecules
        self.templates = templates
        self.gmx_realpath = gmx_realpath
        self.gromacs_version = gromacs_version
        self.env = dict(env)
        self.work_root = work_root
        self.radii_row = dict(radii_row)
        self.association_contract_bytes = bytes(association_contract_bytes)
        self.command_runner = command_runner
        self._pending = None
        self.binding = preview_generator_binding(
            templates=templates, gmx_realpath=gmx_realpath,
            gromacs_version=gromacs_version, env=self.env, work_root=work_root,
            radii_row=self.radii_row,
            association_contract_bytes=self.association_contract_bytes)

    def _run_command(self, argv):
        return self.command_runner(argv, self.work_root, dict(self.env))

    def __call__(self, item, box_nm):
        _require(self._pending is None, "generation_receipt_not_consumed_before_next_item")
        _require(isinstance(item, dict) and set(item) ==
                 {"sequence", "ordinal", "seed", "box_replicate"}, "generation_item_keys_ne")
        sequence = item["sequence"]
        _require(sequence in self.templates, "generation_sequence_not_bound:%s" % sequence)
        template = self.templates[sequence]
        output_path = os.path.join(self.work_root, "inserted.gro")
        _require(not os.path.lexists(output_path), "generation_output_preexists")
        is_w_audit = (sequence, item["ordinal"]) == W_AUDIT_ITEM
        if is_w_audit:
            _require(not os.path.lexists(os.path.join(self.work_root, W_AUDIT_SLICE_RELNAME)),
                     "w_audit_evidence_target_preexists")
        argv = [self.gmx_realpath, "insert-molecules", "-ci", template["template_path"],
                "-nmol", str(self.n_molecules), "-box", *_box_tokens(box_nm),
                "-seed", str(item["seed"]), "-scale", "1.0", "-radius", "0.21",
                "-rot", "xyz", "-try", "10", "-o", output_path]
        _delegate(stream.contract.assert_argv_clean, argv)
        try:
            proc = self._run_command(argv)
        except OSError as exc:
            raise ActualNullClusterGeneratorError("insert_launch_failed:%s" % exc) from exc
        _require(type(proc.returncode) is int, "insert_returncode_not_int")
        stdout, stderr = bytes(proc.stdout), bytes(proc.stderr)
        _require(proc.returncode == 0, "insert_nonzero_rc:%s/%d:%d" %
                 (sequence, item["ordinal"], proc.returncode))
        raw = _read_nofollow(output_path)
        parsed = _validate_inserted_gro(raw, box_nm, template["registry_beads"],
                                        n_molecules=self.n_molecules)
        wrapping = parsed["coordinate_wrapping"]
        raw_output = {"path": output_path, "size": len(raw), "sha256": _sha(raw)}

        first_normalized_peptide = {}

        def reducer(frame):
            if is_w_audit:
                pid = "%s-null-0000" % sequence
                _require(pid in frame["peptides"], "w_audit_first_peptide_missing")
                first_normalized_peptide.update({
                    "coords": frame["peptides"][pid]["coords"],
                    "image_offsets": frame["peptides"][pid]["image_offsets"]})
            dual = reduce_same_frame_dual_rule(
                frame, template["registry_beads"], self.association_contract_bytes)
            return {"placed": self.n_molecules,
                    "primary": {key: dual["primary"][key] for key in ("p_assoc", "largest_n")},
                    "backup": {key: dual["backup"][key] for key in ("p_assoc", "largest_n")},
                    "association": dual}

        outcome = _delegate(
            stream._reduce_inserted_configuration, sequence, parsed["wrapped_coordinates"],
            [float(v) for v in box_nm], template["topology"], template["asset_binding"],
            template["template_receipt"]["template_normalization"], reducer)
        _require(outcome["normalization"]["raw_coordinate_digest"] ==
                 wrapping["wrapped_coordinate_digest"],
                 "post_vsite_normalization_input_ne_wrapped_frame")
        _require(outcome["association"].get("shared_contact_map") is True,
                 "primary_backup_did_not_share_one_post_vsite_frame")
        w_audit_evidence = None
        if is_w_audit:
            _require(outcome["normalization"]["virtual_sites_per_molecule"] > 0,
                     "w_audit_virtual_sites_missing")
            w_audit_evidence = _persist_w_audit_evidence(
                work_root=self.work_root, item=item, raw_output=raw_output,
                parsed=parsed["physical"], wrapped_coordinates=parsed["wrapped_coordinates"],
                coordinate_wrapping=wrapping, topology=template["topology"],
                first_normalized_peptide=first_normalized_peptide,
                n_molecules=self.n_molecules)
        generation = {"schema": GENERATION_RECEIPT_SCHEMA, "sequence": sequence,
                      "ordinal": item["ordinal"], "seed": item["seed"],
                      "box_replicate": item["box_replicate"],
                      "box_nm": [float(v) for v in box_nm], "argv": argv,
                      "env": dict(self.env), "cwd": self.work_root, "rc": proc.returncode,
                      "stdout_size": len(stdout), "stdout_sha256": _sha(stdout),
                      "stderr_size": len(stderr), "stderr_sha256": _sha(stderr),
                      "output": raw_output,
                      "output_atom_count": parsed["physical"]["n_atoms"],
                      "output_box_matrix_nm": parsed["physical"]["box_matrix_nm"],
                      "placed": self.n_molecules,
                      "template_serialization_digest":
                      template["template_receipt"]["template_serialization_digest"],
                      "normalization_digest": outcome["normalization"]["normalization_digest"],
                      "raw_coordinate_digest": wrapping["raw_coordinate_digest"],
                      "wrapped_coordinate_digest": wrapping["wrapped_coordinate_digest"],
                      "coordinate_wrap_digest": wrapping["coordinate_wrap_digest"],
                      "n_components_outside_before_wrap":
                      wrapping["n_components_outside_before_wrap"],
                      "normalization_input_coordinate_digest":
                      outcome["normalization"]["raw_coordinate_digest"],
                      "post_vsite_normalized_coordinate_digest":
                      outcome["normalization"]["normalized_coordinate_digest"],
                      "primary_backup_share_one_post_vsite_frame": True,
                      "association_receipt_digest":
                      outcome["association"]["association_receipt_digest"],
                      "w_audit_item": is_w_audit,
                      "w_audit_physical_evidence": w_audit_evidence,
                      "transient_output_deleted_after_validation": True,
                      "virtual_sites_per_molecule":
                      outcome["normalization"]["virtual_sites_per_molecule"],
                      "output_coordinate_order_verified": True,
                      "box_roundtrip_tolerance_nm": BOX_TOLERANCE_NM}
        generation["generation_receipt_digest"] = _digest(generation)
        # Only a completely validated item is deleted.  Any earlier failure leaves the
        # exact output for forensic sealing and consumes the one-shot outer authorization.
        info_before = os.lstat(output_path)
        _require(stat.S_ISREG(info_before.st_mode) and not stat.S_ISLNK(info_before.st_mode),
                 "generation_output_changed_before_unlink")
        os.unlink(output_path)
        _fsync_dir(self.work_root)
        _require(not os.path.lexists(output_path), "generation_output_survived_unlink")
        self._pending = generation
        return outcome

    def take_generation_receipt(self, summary_row):
        _require(self._pending is not None, "generation_receipt_missing_for_summary")
        row = self._pending
        _require((row["sequence"], row["ordinal"], row["seed"], row["box_replicate"],
                  row["normalization_digest"]) ==
                 (summary_row["sequence"], summary_row["ordinal"], summary_row["seed"],
                  summary_row["box_replicate"], summary_row["normalization_digest"]),
                 "generation_receipt_ne_summary")
        self._pending = None
        return row


def _fixed_command_runner(argv, cwd, env):
    """The future public final bind uses this no-shell, no-retry subprocess boundary."""
    return subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)

# ---- provenance note (appended by the renderer, not executed) ----------------------------------
# This file was rendered by first_paper_b3_null_render_v0_1.py from the sealed original
#   analysis/morphology/wp2/wp2_m3_actual_null_cluster_generator_v0_1.py
#   sha256 8f5872c66aa2e8ebc5cc343dfe581b60ea7350b070734591856dcaf12929ce17
# mechanically, with 13 explicit edits in total; the anchor text of each edit occurs exactly once in the original.
# Not one byte of the sealed original was changed. The change does only one thing: the molecule count is promoted from a module constant to a construction/call parameter.
# Back-substitution with the identity profile proves that the bytes outside the anchors are byte-for-byte identical to the original.
# Known external dependency: wp2_m3_actual_null_stream_runner_v0_1 still hard-codes 1200
#   (_N_MOLECULES / normalization_n_molecules_ne_1200 / outcome_placed_ne_1200),
#   so this module can issue insert-molecules at 600, but the whole M3 random-background chain
#   will fail-closed until stream runner v0_2 is released. See the driver first_paper_b3_m3_null_driver.py.
