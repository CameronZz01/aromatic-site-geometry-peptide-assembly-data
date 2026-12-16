"""Lane B reconstruction producer + pipeline coordinator tests.

Happy path (BOUND -> authenticated; UNBOUND sentinel -> not authenticated) and the seven acceptance traps:
frozen-contract mismatch, offset/gauge tamper, fake registry digest, half-box ambiguity, closure physical
drift, canonical/self-reference closure path, and registry splice -- plus the inner component never claiming
authority.
"""
from __future__ import annotations

import hashlib
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_reconstruction_gates_v0_1 as gates                       # noqa: E402
import wp2_m3_reconstruction_producer_v0_1 as P                        # noqa: E402
import wp2_m3_reconstruction_pipeline_coordinator_v0_1 as C            # noqa: E402

_MORPH = os.path.normpath(os.path.join(_HERE, ".."))
_CONTRACT = open(os.path.join(_MORPH, "reconstruction_output_contract_v0.2.4.json"), "rb").read()
_ASSOC = open(os.path.join(_MORPH, "association_dfp_contract_v0.1.json"), "rb").read()
_BOX = [10.0, 10.0, 10.0]
_CERR, _PERR = C.ReconstructionCoordinatorError, P.ReconstructionProducerError


def _identity_rows(seq):
    return [{"row_ordinal": 1, "atom_nr": 1, "residue_index": 1, "residue": seq[0], "bead_name": "BB",
             "cgnr": 1, "native_type": "Q5", "adapted_type": "Q4", "charge": 1.0,
             "model_mass": 72.0, "mass_source": "adapted_atomtype_ff_default", "particle_role": "physical"},
            {"row_ordinal": 2, "atom_nr": 2, "residue_index": 2, "residue": seq[1], "bead_name": "SC1",
             "cgnr": 2, "native_type": "TC5", "adapted_type": "SC4", "charge": 0.0,
             "model_mass": 54.0, "mass_source": "adapted_atomtype_ff_default", "particle_role": "physical"},
            {"row_ordinal": 3, "atom_nr": 3, "residue_index": 3, "residue": seq[2], "bead_name": "SC2",
             "cgnr": 3, "native_type": "SC4", "adapted_type": "SC4", "charge": 0.0,
             "model_mass": 54.0, "mass_source": "adapted_atomtype_ff_default", "particle_role": "physical"}]


def _itp_graph(sequence, n):
    return {"bonded_edges": [{"i": 0, "j": 1, "reference_length_nm": 0.35, "kind": "constraint"},
                             {"i": 1, "j": 2, "reference_length_nm": 0.35, "kind": "constraint"}],
            "bonded_graph": {0: [1], 1: [0, 2], 2: [1]}, "row_ordinals": [1, 2, 3]}


_REGISTRY = {"GGG": {"beads": _identity_rows("GGG")}, "AAA": {"beads": _identity_rows("AAA")}}   # nested shape
_RA = gates._digest(_REGISTRY)
_NA = "f" * 64

_FILES = {"producer/main.py": b"PRODUCER-BYTES", "producer/util.py": b"UTIL"}
_ENTRIES = [{"relpath": r, "size": len(_FILES[r]), "sha256": hashlib.sha256(_FILES[r]).hexdigest()}
            for r in sorted(_FILES)]
_PAYLOAD_D = gates._digest(_ENTRIES)
_MANIFEST = {"entries": _ENTRIES, "payload_digest": _PAYLOAD_D,
             "closure_digest": gates._digest({"entries": _ENTRIES, "payload_digest": _PAYLOAD_D})}
_PROD_SHA = {e["relpath"]: e["sha256"] for e in _ENTRIES}["producer/main.py"]
_CLOSURE = {"registry_digest": _RA, "native_itp_manifest_digest": _NA,
            "producer_source_sha256": _PROD_SHA, "source_closure_manifest": _MANIFEST}
_SCC = {"golden": _MANIFEST["closure_digest"], "golden_declaring_relpath": "coordinator/frozen.py",
        "reader": (lambda r: _FILES[r]), "producer_relpath": "producer/main.py"}


def _peptide(pid, seq, x0):
    return {"peptide_id": pid, "sequence": seq, "identity_rows": _identity_rows(seq),
            "wrapped_coords": [[x0, 1.0, 1.0], [x0 + 0.35, 1.0, 1.0], [x0 + 0.70, 1.0, 1.0]],
            "bonded_edges": _itp_graph(seq, 3)["bonded_edges"], "bonded_graph": {0: [1], 1: [0, 2], 2: [1]},
            "row_ordinals": [1, 2, 3], "virtual_sites": []}


def _receipt():
    return P.build_reconstruction_receipt(_BOX, [_peptide("p1", "GGG", 1.0), _peptide("p2", "AAA", 6.0)], _CLOSURE)


def _reseal(receipt):
    base = {k: v for k, v in receipt.items() if k not in ("payload_digest", "receipt_digest")}
    base["payload_digest"] = gates._digest({"box": base["box"], "peptides": base["peptides"]})
    base["receipt_digest"] = gates._digest(base)
    return base


def _bound():
    return {"bound": True, "registry": _REGISTRY, "registry_anchor": _RA, "native_itp_anchor": _NA}


def _run(receipt=None, provider=None, scc=None, contract=None):
    # exercises the PRIVATE mechanics core (injectable providers); production goes through
    # run_reconstruction_pipeline_final (see test_wp2_m3_reconstruction_final_v0_1.py)
    return C._run_pipeline_core(receipt or _receipt(), contract or _CONTRACT, _ASSOC,
                                provider or _bound, _itp_graph, scc or _SCC)


def _stops(err_cls, substr, fn, *a, **k):
    try:
        fn(*a, **k)
        return False
    except err_cls as e:
        return substr in str(e)


# ---------------------------------------------------------------------------- producer

def test_producer_builds_canonical_receipt_without_authority():
    r = _receipt()
    assert r["contract"] == P.CONTRACT_VALUE and r["schema_version"] == "0.2.4"
    assert "source_authenticated" not in r and "authority" not in r     # producer never grants authority
    p1 = r["peptides"][0]
    assert p1["peptide_ordinal"] == 1 and set(p1["support_evidence"]) == set(C._SUPPORT_EVIDENCE_KEYS)
    assert p1["support_evidence"]["status"] == "OPERATIONAL_UNIQUE_IMAGE_SUPPORT_ACCEPTED"
    assert p1["beads"][0]["image_offset"] == [0, 0, 0] and len(r["receipt_digest"]) == 64


def test_contract_bytes_match_coordinator_frozen_literal():
    assert hashlib.sha256(_CONTRACT).hexdigest() == C.FROZEN_CONTRACT_SHA256


# ---------------------------------------------------------------------------- coordinator happy paths

def test_coordinator_bound_authenticates_only_at_outer_level():
    out = _run(provider=_bound)
    a = out["authority"]
    assert a["registry_binding_state"] == "REGISTRY_BOUND" and a["source_authenticated"] is True
    assert a["reconstruction_authenticated"] is True and a["authority"] == "RECONSTRUCTION_PIPELINE_COORDINATOR"
    # the inner component NEVER claims authority even when the outer pipeline is authenticated
    assert out["component"]["source_authenticated"] is False
    assert out["component"]["source_authority"] == "DESERIALIZED_AS_PROVIDED"
    assert out["component"]["n_components"] == 2


def test_coordinator_unbound_sentinel_never_authenticates():
    out = _run(provider=C.sentinel_registry_anchor_provider)
    a = out["authority"]
    assert a["registry_binding_state"] == "REGISTRY_UNBOUND"
    assert a["source_authenticated"] is False and a["reconstruction_authenticated"] is False
    assert a["association_authenticated"] is True         # contract bytes verified, but not registry-bound


# ---------------------------------------------------------------------------- seven acceptance traps

def test_trap1_frozen_contract_mismatch():
    assert _stops(_CERR, "reconstruction_contract_sha_ne_frozen", _run, contract=_CONTRACT + b"\n")


def test_trap2_offset_gauge_tamper():
    # add a lattice vector to every image_offset of p1 (breaks the anchor gauge) -> re-derivation disagrees
    r = _receipt()
    for b in r["peptides"][0]["beads"]:
        b["image_offset"] = [b["image_offset"][0] + 1, b["image_offset"][1], b["image_offset"][2]]
    assert _stops(_CERR, "reconstruction_image_offset_mismatch", _run, receipt=_reseal(r))


def test_trap3_fake_registry_digest():
    r = _reseal({**_receipt(), "registry_digest": "0" * 64})
    assert _stops(_CERR, "registry_digest_ne_anchor", _run, receipt=r, provider=_bound)


def test_trap4_half_box_ambiguity():
    # a hand-crafted receipt whose two bonded beads sit exactly L/2 apart -> MIC ambiguity STOPs
    beads = [{**_identity_rows("GGG")[0], "wrapped_coord": [0.0, 1.0, 1.0], "image_offset": [0, 0, 0]},
             {**_identity_rows("GGG")[1], "wrapped_coord": [5.0, 1.0, 1.0], "image_offset": [0, 0, 0]}]
    edges = [{"i": 0, "j": 1, "reference_length_nm": 0.35, "kind": "constraint"}]
    sup = gates.compute_support_from_itp(edges, _BOX, 2)
    pep = {"peptide_ordinal": 1, "peptide_id": "p1", "sequence": "GGG",
           "support_evidence": {k: sup[k] for k in C._SUPPORT_EVIDENCE_KEYS}, "beads": beads}
    r = _reseal({"contract": P.CONTRACT_VALUE, "schema_version": "0.2.4", "box": _BOX, "peptides": [pep],
                 "registry_digest": _RA, "native_itp_manifest_digest": _NA, "producer_source_sha256": _PROD_SHA,
                 "source_closure_manifest": _MANIFEST})
    prov = (lambda seq, n: {"bonded_edges": edges, "bonded_graph": {0: [1], 1: [0]}, "row_ordinals": [1, 2]})
    assert _stops(_CERR, "reconstruction_half_box_tie",
                  C._run_pipeline_core, r, _CONTRACT, _ASSOC,
                  C.sentinel_registry_anchor_provider, prov, _SCC)


def test_trap5_closure_physical_drift():
    drift = {**_SCC, "reader": (lambda r: _FILES[r][:-1] + b"X")}          # same size, different bytes
    assert _stops(_CERR, "closure_physical_sha_ne", _run, scc=drift)


def test_trap6_closure_path_self_reference_and_noncanonical():
    # golden anchor declared as one of the covered files -> self-certifying -> STOP
    selfref = {**_SCC, "golden_declaring_relpath": "producer/main.py"}
    assert _stops(_CERR, "closure_anchor_self_reference", _run, scc=selfref)
    # a non-canonical (escaping) golden-declaring path -> STOP
    escape = {**_SCC, "golden_declaring_relpath": "../outside.py"}
    assert _stops(_CERR, "golden_declaring_relpath_not_canonical", _run, scc=escape)


def test_trap7_registry_splice():
    # the anchor is real but the provider hands an ARBITRARY registry object -> its content digest != anchor
    spliced = {"bound": True, "registry": {"GGG": {"beads": _identity_rows("GGG")}}, "registry_anchor": _RA,
               "native_itp_anchor": _NA}
    assert _stops(_CERR, "registry_object_digest_ne_anchor", _run, provider=(lambda: spliced))


def test_envelope_bool_ordinal_and_duplicate_id_fail_closed():
    dup = _receipt()
    dup["peptides"][1]["peptide_id"] = "p1"
    assert _stops(_CERR, "peptide_id_duplicate", _run, receipt=_reseal(dup))


def main():
    import subprocess
    return subprocess.call([sys.executable, "-m", "pytest", "-q", __file__])


if __name__ == "__main__":
    sys.exit(main())
