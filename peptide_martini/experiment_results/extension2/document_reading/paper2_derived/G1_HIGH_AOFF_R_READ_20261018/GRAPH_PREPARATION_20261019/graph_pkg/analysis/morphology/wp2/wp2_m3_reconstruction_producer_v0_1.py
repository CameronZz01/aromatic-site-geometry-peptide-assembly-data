"""WP2 adapted-M3 reconstruction PRODUCER (CANDIDATE v0.1) -- Lane B (local).

Produces a canonical reconstruction receipt for contract v0.2.4
(``reconstruction_output_contract_v0.2.4.json``). It NEVER grants authority: the receipt has
no source_authenticated field -- only wp2_m3_reconstruction_pipeline_coordinator may stamp authentication, and
only on the OUTER pipeline receipt. Geometry only (uses the frozen-contract de-risk gates for the byte-exact
MIC reconstruction + the support bound); reads no GROMACS or science value. Mass values carried on identity
rows are authenticated topology metadata; no morphology mass calculation occurs here.

Each peptide input carries its identity rows, wrapped coordinates, the ITP physical bond/constraint graph and
any function-2 dependent-site definitions. The producer computes all image offsets and support evidence, then
assembles the exact v0.2.4 envelope and its payload/receipt digests.
"""
from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_reconstruction_gates_v0_1 as gates   # noqa: E402

CONTRACT_VALUE = "wp2-adapted-m3-whole-molecule-reconstruction-output-v0.2.4"
SCHEMA_VERSION = "0.2.4"
_IDENTITY_KEYS = ("row_ordinal", "atom_nr", "residue_index", "residue", "bead_name", "cgnr",
                  "native_type", "adapted_type", "charge", "model_mass", "mass_source", "particle_role")
_PEPTIDE_INPUT_KEYS = frozenset({"peptide_id", "sequence", "identity_rows", "wrapped_coords",
                                 "bonded_edges", "bonded_graph", "row_ordinals", "virtual_sites"})
_CLOSURE_INPUT_KEYS = frozenset({"registry_digest", "native_itp_manifest_digest", "producer_source_sha256",
                                 "source_closure_manifest"})


class ReconstructionProducerError(Exception):
    """Fail-closed refusal while producing a reconstruction receipt."""


def _require(cond, err):
    if not cond:
        raise ReconstructionProducerError(err)


def build_reconstruction_receipt(box, peptides, closure):
    """Return a canonical v0.2.4 reconstruction receipt. ``peptides`` is an ordered list of
    {peptide_id, sequence, identity_rows, wrapped_coords, bonded_edges, bonded_graph, row_ordinals,
    virtual_sites};
    `closure` supplies {registry_digest, native_itp_manifest_digest, producer_source_sha256,
    source_closure_manifest}. No authority is granted here."""
    _require(isinstance(box, (list, tuple)) and len(box) == 3, "box_shape_invalid")
    _require(isinstance(peptides, list) and peptides, "peptides_empty")
    _require(isinstance(closure, dict) and frozenset(closure) == _CLOSURE_INPUT_KEYS, "closure_keys_ne")
    out_box = [float(b) for b in box]

    out_peptides = []
    for idx, p in enumerate(peptides):
        _require(isinstance(p, dict) and frozenset(p) == _PEPTIDE_INPUT_KEYS, "peptide_input_keys_ne")
        wrapped, n = p["wrapped_coords"], len(p["wrapped_coords"])
        _require(isinstance(p["identity_rows"], list) and len(p["identity_rows"]) == n, "identity_rows_len_ne")
        virtual_sites = p["virtual_sites"]
        rec = gates.mic_reconstruct(wrapped, p["bonded_graph"], out_box, p["row_ordinals"], virtual_sites)
        support = gates.compute_support_from_itp(p["bonded_edges"], out_box, n,
                                                 virtual_sites=virtual_sites)
        support_evidence = {"d_bound_nm": support["d_bound_nm"], "half_box_nm": support["half_box_nm"],
                            "support_kind": support["support_kind"], "status": support["status"],
                            "topology_digest": support["topology_digest"],
                            "n_virtual_sites": support["n_virtual_sites"]}
        beads = []
        for i, ident in enumerate(p["identity_rows"]):
            _require(isinstance(ident, dict) and frozenset(ident) == frozenset(_IDENTITY_KEYS),
                     "identity_row_keys_ne")
            beads.append({**{k: ident[k] for k in _IDENTITY_KEYS},
                          "wrapped_coord": [float(c) for c in wrapped[i]],
                          "image_offset": list(rec["image_offsets"][i])})
        out_peptides.append({"peptide_ordinal": idx + 1, "peptide_id": p["peptide_id"],
                             "sequence": p["sequence"], "support_evidence": support_evidence, "beads": beads})

    payload = {"box": out_box, "peptides": out_peptides}
    receipt = {"contract": CONTRACT_VALUE, "schema_version": SCHEMA_VERSION, "box": out_box,
               "peptides": out_peptides, "registry_digest": closure["registry_digest"],
               "native_itp_manifest_digest": closure["native_itp_manifest_digest"],
               "producer_source_sha256": closure["producer_source_sha256"],
               "source_closure_manifest": closure["source_closure_manifest"],
               "payload_digest": gates._digest(payload)}
    receipt["receipt_digest"] = gates._digest({k: v for k, v in receipt.items()})
    return receipt
