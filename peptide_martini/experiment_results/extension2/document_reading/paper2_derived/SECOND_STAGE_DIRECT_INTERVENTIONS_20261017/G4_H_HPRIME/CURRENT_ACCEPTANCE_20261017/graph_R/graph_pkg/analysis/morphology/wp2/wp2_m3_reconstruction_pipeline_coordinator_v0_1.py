"""WP2 adapted-M3 reconstruction PIPELINE COORDINATOR (CANDIDATE v0.1) -- Lane B (local).

The ONLY component that may stamp source_authenticated=true, and only on the OUTER pipeline receipt, and only
when the exact38 registry anchor is BOUND (sentinel released) AND every gate passes. It verifies the FROZEN
reconstruction contract v0.2.4 bytes, validates a full receipt (exact envelope + peptide index + registry
binding + source closure + physical MIC + dependent-site formula), projects to a graph frame, runs the frozen
graph->component path, and stamps outer authority. Until the real exact38 closure lands it stays
REGISTRY_UNBOUND (source_authenticated=false); it is NOT frozen before that closure.

Dependencies are injected so the production registry anchor comes from actually running
validate_final_exact38_registry (via the provider), never a caller-supplied expected digest, and the source
closure is physically re-read. The inner component receipt keeps its own honest non-authoritative label; only
this outer pipeline asserts authentication.

THREAT BOUNDARY (frozen; do NOT keep chasing in-process tampering):
  - This module verifies the DATA closure (contract bytes, control snapshot, registry/native-ITP/closure
    digests, byte-exact MIC). Under a COOPERATIVE runtime, mutating the live digest globals cannot move the
    anchors, because the anchors are extracted from module SOURCE BYTES.
  - It does NOT, and cannot, prove safety against a hostile IN-PROCESS attacker: `_MODULE_FILE`,
    `registry_mod.__file__`, and the module files themselves are mutable locators/objects; replacing them (plus
    the globals) can still forge a bound result. Module self-verification is not a substitute for an
    out-of-process root of trust.
  - Production authority therefore requires an INDEPENDENT LAUNCH ENTRYPOINT that, BEFORE import, checks the
    actual file sha256 of all seven modules (coordinator/adapter/producer/gates/graph/component against the
    frozen OUTER build/freeze receipt directly; registry against the control snapshot's registry_module_sha256,
    which the outer receipt binds via control_snapshot_digest). Only after that entrypoint passes does the
    whole pipeline carry production authority. That entrypoint + outer receipt are a Lane-A deployment
    artifact; this module is the cooperative-runtime data-closure verifier.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_MODULE_FILE = os.path.abspath(__file__)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_reconstruction_gates_v0_1 as gates            # noqa: E402
import wp2_m3_graph_ruler_v0_2 as graph                     # noqa: E402
import wp2_m3_component_ruler_v0_1 as component             # noqa: E402
import wp2_m3_exact38_registry_v0_2 as registry_mod         # noqa: E402
import wp2_m3_exact38_itp_closure_adapter_v0_1 as adapter   # noqa: E402

FROZEN_CONTRACT_SHA256 = "5d643d4379a568dfb578155c671a58bf9bcdbbe72923d45c834e59e2930c61e2"
# build-time SOURCE LITERAL; a sentinel until Lane A materializes + recasts the frozen control snapshot. The
# production entry refuses to authenticate while this is a sentinel, and a runtime mutation of the registry
# module's manifest-golden attribute cannot change it.
CONTROL_SNAPSHOT_DIGEST = "NOT_YET_FROZEN_CONTROL_SNAPSHOT"
CONTROL_SNAPSHOT_RELNAME = "control_snapshot.json"
_CONTROL_SNAPSHOT_KEYS = frozenset({
    "native_itp_manifest_golden", "registry_module_relpath", "registry_module_sha256", "registry_relpath",
    "ff_relpath", "native_itp_root", "source_root", "native_itp_manifest", "source_closure_manifest",
    "producer_relpath", "golden_declaring_relpath"})
CONTRACT_VALUE = "wp2-adapted-m3-whole-molecule-reconstruction-output-v0.2.4"
SCHEMA_VERSION = "0.2.4"
CUTOFF_NM = 0.600
_IDENTITY_KEYS = ("row_ordinal", "atom_nr", "residue_index", "residue", "bead_name", "cgnr",
                  "native_type", "adapted_type", "charge", "model_mass", "mass_source", "particle_role")
_RECEIPT_KEYS = frozenset({"contract", "schema_version", "box", "peptides", "registry_digest",
                           "native_itp_manifest_digest", "producer_source_sha256", "source_closure_manifest",
                           "payload_digest", "receipt_digest"})
_PEPTIDE_KEYS = frozenset({"peptide_ordinal", "peptide_id", "sequence", "support_evidence", "beads"})
_BEAD_KEYS = frozenset(_IDENTITY_KEYS + ("wrapped_coord", "image_offset"))
_SUPPORT_EVIDENCE_KEYS = frozenset({"d_bound_nm", "half_box_nm", "support_kind", "status",
                                    "topology_digest", "n_virtual_sites"})


class ReconstructionCoordinatorError(Exception):
    """Fail-closed refusal in the reconstruction pipeline coordinator."""


def _require(cond, err):
    if not cond:
        raise ReconstructionCoordinatorError(err)


def _is_int3(value):
    return isinstance(value, (list, tuple)) and len(value) == 3 and all(type(c) is int for c in value)


_DELEGATED_ERRORS = (gates.ReconstructionGateError, graph.GraphRulerError, component.ComponentRulerError,
                     registry_mod.Exact38RegistryError, adapter.Exact38ItpClosureError)


def _delegate(fn, *args, **kwargs):
    """Run a delegated gate/graph/component check and surface any fail-closed refusal as a single uniform
    ReconstructionCoordinatorError (message preserved), so callers catch ONE exception type."""
    try:
        return fn(*args, **kwargs)
    except _DELEGATED_ERRORS as exc:
        raise ReconstructionCoordinatorError(str(exc)) from exc


def sentinel_registry_anchor_provider():
    """Production default until Lane A materializes the exact38 closure: the registry anchor is UNBOUND, so no
    fully-authenticated verdict is possible. Returns {'bound': False}."""
    return {"bound": False}


def _validate_envelope(receipt):
    _require(isinstance(receipt, dict) and frozenset(receipt) == _RECEIPT_KEYS, "receipt_keys_ne")
    _require(receipt["contract"] == CONTRACT_VALUE, "contract_value_ne")
    _require(receipt["schema_version"] == SCHEMA_VERSION, "schema_version_ne")
    box = receipt["box"]
    _require(isinstance(box, list) and len(box) == 3
             and all(type(v) in (int, float) and math.isfinite(v) and v > 2 * CUTOFF_NM for v in box),
             "box_not_positive_orthorhombic_gt_2cutoff")
    _require(isinstance(receipt["peptides"], list) and receipt["peptides"], "peptides_empty")
    _require(gates._is_sha(receipt["producer_source_sha256"]), "producer_source_sha_invalid")
    for p in receipt["peptides"]:
        _require(isinstance(p, dict) and frozenset(p) == _PEPTIDE_KEYS, "peptide_keys_ne")
        _require(isinstance(p["sequence"], str) and p["sequence"], "sequence_invalid")
        _require(isinstance(p["support_evidence"], dict)
                 and frozenset(p["support_evidence"]) == _SUPPORT_EVIDENCE_KEYS, "support_evidence_keys_ne")
        beads = p["beads"]
        _require(isinstance(beads, list) and beads, "beads_empty")
        for b in beads:
            _require(isinstance(b, dict) and frozenset(b) == _BEAD_KEYS, "bead_keys_ne")
            _require(type(b["model_mass"]) in (int, float) and math.isfinite(b["model_mass"])
                     and b["model_mass"] >= 0.0, "bead_model_mass_invalid")
            _require(b["mass_source"] in ("itp_explicit_override", "adapted_atomtype_ff_default"),
                     "bead_mass_source_invalid")
            _require(b["particle_role"] in ("physical", "virtual_site"), "bead_particle_role_invalid")
            _require((b["particle_role"] == "virtual_site") == (float(b["model_mass"]) == 0.0),
                     "bead_role_mass_inconsistent")
            xyz = b["wrapped_coord"]
            _require(isinstance(xyz, list) and len(xyz) == 3, "wrapped_coord_shape_invalid")
            for axis in range(3):
                _require(type(xyz[axis]) in (int, float) and math.isfinite(xyz[axis])
                         and 0.0 <= xyz[axis] < box[axis], "bead_coord_not_wrapped")
            _require(_is_int3(b["image_offset"]), "image_offset_not_int3")


def _project_to_graph_frame(receipt):
    peptides = {}
    for p in receipt["peptides"]:
        peptides[p["peptide_id"]] = {"coords": [list(b["wrapped_coord"]) for b in p["beads"]],
                                     "image_offsets": [list(b["image_offset"]) for b in p["beads"]]}
    return {"box": [float(v) for v in receipt["box"]],
            "reconstruction_source_sha256": receipt["producer_source_sha256"], "peptides": peptides}


def _run_pipeline_core(receipt, contract_bytes, association_contract_bytes,
                       registry_anchor_provider, itp_graph_provider, source_closure_context):
    """PRIVATE mechanics core (injectable providers) -- for unit-testing the validation chain ONLY. Production
    callers MUST use run_reconstruction_pipeline_final, which builds the providers from raw artifacts by
    actually running validate_final_exact38_registry (golden-anchored) and the exact38 ITP closure adapter, so
    nothing can self-report a bound registry or a self-consistent topology. Returns
    {"authority", "graph", "component", "frame", "qc"}."""
    # 1. frozen contract bytes
    _require(isinstance(contract_bytes, (bytes, bytearray)), "contract_bytes_not_bytes")
    _require(hashlib.sha256(bytes(contract_bytes)).hexdigest() == FROZEN_CONTRACT_SHA256,
             "reconstruction_contract_sha_ne_frozen")
    # 2. exact envelope + peptide index (int ordinals 1..N in order, unique peptide_id)
    _validate_envelope(receipt)
    _delegate(gates.validate_peptide_index, receipt["peptides"])
    box = [float(v) for v in receipt["box"]]

    # 3. registry anchor -- from actually running the final validator (provider), never a caller expected
    anchor = registry_anchor_provider()
    _require(isinstance(anchor, dict) and "bound" in anchor, "registry_anchor_shape_invalid")
    if anchor["bound"]:
        binding_state = "REGISTRY_BOUND"
        registry, ra, na = anchor["registry"], anchor["registry_anchor"], anchor["native_itp_anchor"]
        # anti-splice: the registry OBJECT's own content digest must equal the external anchor
        _require(gates._digest(registry) == ra, "registry_object_digest_ne_anchor")
        for p in receipt["peptides"]:
            identity_rows = [{k: b[k] for k in _IDENTITY_KEYS} for b in p["beads"]]
            _delegate(gates.bind_peptide_identity, p["sequence"], identity_rows, registry,
                      receipt["registry_digest"], receipt["native_itp_manifest_digest"], ra, na)
    else:
        binding_state = "REGISTRY_UNBOUND"

    # 4. source closure -- canonical paths + physical re-read + unique producer role + anti-self-reference
    scc = source_closure_context
    _delegate(gates.verify_source_closure, receipt["source_closure_manifest"], scc["golden"],
              scc["golden_declaring_relpath"], scc["reader"], scc["producer_relpath"],
              receipt["producer_source_sha256"])

    # 5. per peptide: recompute support from the frozen ITP graph + re-derive offsets; provided must equal;
    #    then execute folded_span_qc (QC only -- never a uniqueness proof) into the outer result
    folded_spans = {}
    for p in receipt["peptides"]:
        g = _delegate(itp_graph_provider, p["sequence"], len(p["beads"]))
        _delegate(gates.validate_support_evidence, p["support_evidence"], g["bonded_edges"], box,
                  len(p["beads"]), g.get("virtual_sites", []))
        wrapped = [b["wrapped_coord"] for b in p["beads"]]
        rec = _delegate(gates.mic_reconstruct, wrapped, g["bonded_graph"], box, g["row_ordinals"],
                        g.get("virtual_sites", []))
        provided = [list(b["image_offset"]) for b in p["beads"]]
        _require(provided == rec["image_offsets"], "reconstruction_image_offset_mismatch")
        folded_spans[p["peptide_id"]] = _delegate(gates.folded_span_qc, rec["unwrapped"])

    # 6. payload + receipt digests
    _require(gates._digest({"box": box, "peptides": receipt["peptides"]}) == receipt["payload_digest"],
             "payload_digest_ne")
    _require(gates._digest({k: v for k, v in receipt.items() if k != "receipt_digest"})
             == receipt["receipt_digest"], "receipt_digest_ne")

    # 7-8. project + frozen graph->component (inner component keeps its own non-authoritative label)
    frame = _project_to_graph_frame(receipt)
    graph_receipt = _delegate(graph.build_final_aggregation_graph, frame, association_contract_bytes)
    component_receipt = _delegate(component.build_component_summary, graph_receipt)

    # 9. OUTER authority -- authenticated ONLY when the registry anchor is bound (sentinel released)
    authenticated = binding_state == "REGISTRY_BOUND"
    authority = {
        "authority": "RECONSTRUCTION_PIPELINE_COORDINATOR",
        "association_authenticated": True,
        "reconstruction_authenticated": authenticated,
        "registry_binding_state": binding_state,
        "source_authenticated": authenticated,
        "note": ("full v0.2.4 reconstruction validated end-to-end and registry-bound; source_authenticated=true"
                 if authenticated else
                 "geometry/closure/support/MIC validated, but the exact38 registry anchor is UNBOUND "
                 "(sentinel not released); source_authenticated stays false until Lane A closure"),
    }
    return {"authority": authority, "graph": graph_receipt, "component": component_receipt, "frame": frame,
            "qc": {"folded_spans": folded_spans}}


def _final_registry_anchor_provider(registry, ff_bytes, native_itp_manifest, itp_reader):
    """Build a registry-anchor provider that ACTUALLY runs the golden-anchored final registry validator. While
    the exact38 manifest golden is still a sentinel the validator STOPs with itp_manifest_golden_not_frozen,
    which maps to REGISTRY_UNBOUND (not an error). Any other validator failure, or a non-final state, STOPs."""
    def provider():
        try:
            result = registry_mod.validate_final_exact38_registry(registry, ff_bytes, native_itp_manifest,
                                                                  itp_reader)
        except registry_mod.Exact38RegistryError as exc:
            if "itp_manifest_golden_not_frozen" in str(exc):
                return {"bound": False}                       # sentinel not released -> UNBOUND
            raise ReconstructionCoordinatorError(str(exc)) from exc
        _require(type(result["cluster_bound"]) is bool and result["cluster_bound"] is True,
                 "registry_not_cluster_bound")
        _require(result["binding_state"] == "FF_BOUND_COMPOSITION_BOUND", "registry_binding_state_ne_final")
        return {"bound": True, "registry": registry,
                "registry_anchor": result["registry_digest"],
                "native_itp_anchor": result["native_itp_manifest_digest"]}
    return provider


def _run_pipeline_from_artifacts(receipt, contract_bytes, association_contract_bytes,
                                 registry, ff_bytes, native_itp_manifest, itp_reader, source_closure_context):
    """PRIVATE artifact-level mechanics (injectable itp_reader / closure reader retained here) -- for
    unit-testing the validator+adapter wiring ONLY. It still runs validate_final_exact38_registry, so it can
    reach BOUND when a test releases the exact38 sentinel; that is why it is NOT public. The PUBLIC
    run_reconstruction_pipeline_final adds the frozen control-snapshot layer that closes the runtime self-pin,
    fixes the roots to real filesystem reads, and refuses caller golden/reader<node-root>/anchor."""
    _require(isinstance(contract_bytes, (bytes, bytearray))
             and hashlib.sha256(bytes(contract_bytes)).hexdigest() == FROZEN_CONTRACT_SHA256,
             "reconstruction_contract_sha_ne_frozen")

    provider = _final_registry_anchor_provider(registry, ff_bytes, native_itp_manifest, itp_reader)

    # closure reads go through a FIXED source root with per-component non-symlink resolution; the golden and
    # its declaring path are control inputs (not receipt/manifest-derived) -- fixed-control-origin.
    scc = source_closure_context
    _require(isinstance(scc, dict) and {"source_root", "reader", "golden", "golden_declaring_relpath",
                                        "producer_relpath"} <= set(scc), "source_closure_context_invalid")
    _islink = scc.get("islink", os.path.islink)
    _root, _base_reader = scc["source_root"], scc["reader"]

    def _closure_reader(relpath):
        adapter.assert_no_symlink_components(_root, relpath, _islink)
        return _base_reader(relpath)

    core_scc = {"golden": scc["golden"], "golden_declaring_relpath": scc["golden_declaring_relpath"],
                "reader": _closure_reader, "producer_relpath": scc["producer_relpath"]}

    def itp_graph_provider(sequence, n_beads):
        _require(isinstance(registry, dict) and sequence in registry
                 and isinstance(registry[sequence], dict) and "beads" in registry[sequence],
                 "registry_entry_shape_invalid")
        raw = adapter.read_verified_itp(native_itp_manifest, sequence, itp_reader)
        g = adapter.derive_itp_topology(raw, registry[sequence]["beads"])
        _require(len(g["row_ordinals"]) == n_beads, "itp_graph_size_ne_receipt")
        return g

    return _run_pipeline_core(receipt, contract_bytes, association_contract_bytes,
                              provider, itp_graph_provider, core_scc)


def _resolve_under_root(root, relpath):
    """Resolve a canonical relpath under a FIXED real root: per-component non-symlink, containment, regular
    file. Returns the resolved absolute path (which the reader then actually opens)."""
    _require(gates._is_canonical_relpath(relpath), f"path_not_canonical:{relpath}")
    real_root = os.path.realpath(root)
    _require(os.path.isdir(real_root), "fixed_root_not_dir")
    acc = real_root
    for part in relpath.split("/"):
        acc = os.path.join(acc, part)
        _require(not os.path.islink(acc), f"symlink_component:{relpath}")
    _require(os.path.isfile(acc), f"not_regular_file:{relpath}")
    real = os.path.realpath(acc)
    _require(real == real_root or real.startswith(real_root + os.sep), f"path_escapes_root:{relpath}")
    return real


def _read_under_root(root, relpath):
    with open(_resolve_under_root(root, relpath), "rb") as fh:
        return fh.read()


def _extract_source_literal(module_bytes, name):
    """Extract a top-level `NAME = "..."` string literal from a module's SOURCE BYTES. Reading the bytes (not
    the live attribute) means that, UNDER A COOPERATIVE RUNTIME, mutating the live global cannot move this
    anchor -- so a dual live-global patch (both digest globals set to self-consistent fakes) does not
    authenticate. This is NOT a defense against a hostile in-process attacker who also replaces the
    __file__ / _MODULE_FILE locators or the module files; that is out of scope for module self-verification
    (see the THREAT BOUNDARY note) and is covered only by the out-of-process launch entrypoint + outer
    build/freeze receipt."""
    matches = re.findall(rf'(?m)^{re.escape(name)} = "([^"\\]*)"', module_bytes.decode("utf-8"))
    _require(len(matches) == 1, f"source_literal_not_unique:{name}")
    return matches[0]


def run_reconstruction_pipeline_final(receipt, contract_bytes, association_contract_bytes, control_root):
    """PUBLIC authoritative entrypoint. Derives ALL trust from the ACTUAL executing module SOURCE BYTES plus a
    FROZEN control snapshot on the real filesystem; it accepts NO caller golden, producer path, source root,
    reader callback, or runtime-mutable anchor. `control_root` is a LOCATOR: it must be canonical, a real
    (non-symlink) directory. The two anchors -- the control-snapshot digest and the registry manifest-golden --
    are extracted from the coordinator's and registry's SOURCE BYTES (`__file__`), NOT their live globals, so
    under a COOPERATIVE runtime a dual live-global patch does not authenticate; both literals are sentinels
    until Lane A, so nothing authenticates locally. (Hostile in-process replacement of the __file__ locators or
    the module files is OUT of scope here -- see the module THREAT BOUNDARY note; that is covered by the
    out-of-process launch entrypoint + outer build/freeze receipt.) Every read goes through _read_under_root
    (canonical + per-component non-symlink + containment + regular file + physical bytes). Returns the
    private-core shape."""
    _require(isinstance(contract_bytes, (bytes, bytearray))
             and hashlib.sha256(bytes(contract_bytes)).hexdigest() == FROZEN_CONTRACT_SHA256,
             "reconstruction_contract_sha_ne_frozen")
    _require(isinstance(control_root, str) and control_root, "control_root_invalid")
    _require(not os.path.islink(control_root), "control_root_is_symlink")
    _require(control_root == os.path.realpath(control_root), "control_root_not_canonical_realpath")
    _require(os.path.isdir(control_root), "control_root_not_dir")

    # Anchors come from the coordinator's + registry's SOURCE BYTES (not live globals): a dual monkeypatch of
    # both globals cannot move these, and both are sentinels until Lane A edits the source literals.
    pinned_control_digest = _extract_source_literal(open(_MODULE_FILE, "rb").read(), "CONTROL_SNAPSHOT_DIGEST")
    pinned_registry_golden = _extract_source_literal(open(os.path.abspath(registry_mod.__file__), "rb").read(),
                                                     "EXACT38_NATIVE_ITP_MANIFEST_DIGEST")
    _require(gates._is_sha(pinned_control_digest), "control_snapshot_not_frozen")       # sentinel -> STOP
    _require(gates._is_sha(pinned_registry_golden), "registry_golden_not_frozen")       # sentinel -> STOP

    snap_bytes = _read_under_root(control_root, CONTROL_SNAPSHOT_RELNAME)
    _require(hashlib.sha256(snap_bytes).hexdigest() == pinned_control_digest, "control_snapshot_digest_ne_source_literal")
    snap = json.loads(snap_bytes.decode("utf-8"))
    _require(isinstance(snap, dict) and frozenset(snap) == _CONTROL_SNAPSHOT_KEYS, "control_snapshot_keys_ne")
    _require(snap["native_itp_manifest_golden"] == pinned_registry_golden,
             "snapshot_golden_ne_registry_source_literal")

    # rehash the registry MODULE bytes (fixed root) against the control-pinned SHA -- trusted validator code
    module_bytes = _read_under_root(snap["source_root"], snap["registry_module_relpath"])
    _require(hashlib.sha256(module_bytes).hexdigest() == snap["registry_module_sha256"],
             "registry_module_sha_ne_control")
    # the LIVE manifest-golden attribute must also equal the source literal: a runtime patch to a rogue value
    # STOPs; a patch to the real value is harmless (it is the real value the frozen validator would use anyway)
    _require(registry_mod.EXACT38_NATIVE_ITP_MANIFEST_DIGEST == pinned_registry_golden,
             "runtime_anchor_ne_source_literal")

    registry = json.loads(_read_under_root(control_root, snap["registry_relpath"]).decode("utf-8"))
    ff_bytes = _read_under_root(snap["source_root"], snap["ff_relpath"])
    native_itp_root, source_root = snap["native_itp_root"], snap["source_root"]

    core_scc = {"source_root": source_root, "reader": (lambda rp: _read_under_root(source_root, rp)),
                "golden": snap["source_closure_manifest"]["closure_digest"],
                "golden_declaring_relpath": snap["golden_declaring_relpath"],
                "producer_relpath": snap["producer_relpath"]}
    return _run_pipeline_from_artifacts(receipt, contract_bytes, association_contract_bytes, registry, ff_bytes,
                                        snap["native_itp_manifest"],
                                        (lambda rp: _read_under_root(native_itp_root, rp)), core_scc)
