"""WP2 adapted-M3 TIER-2 PACKAGE BUILDER (CANDIDATE v0.1) -- P0-B Wave 1, module 2.

Consumes ONLY a smoke PASS receipt and binds the technical evidence into one package: the EDR / TPR / log
artefacts, the toolchain, and the source closure. It emits the FOUR EDR inner anchors and the package outer
digest that the prep snapshot is later recast against.

**The real EDR anchor values stay UNBOUND.** An anchor may only be bound from a physically read EDR artefact
at smoke time; a test fixture, a sentinel, a blank, a `TBD`, or a repeated-character digest is REFUSED as a
fake. While any anchor is unbound the package state is `TIER2_ANCHORS_UNBOUND` and `assert_frozen()` fails —
so a synthetic fixture can never become a final anchor.

Reads no scientific value: the anchors are technical reproducibility fingerprints, never physics results.
"""
from __future__ import annotations

import hashlib
import math
import os
import re
import subprocess
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract    # noqa: E402
import wp2_m3_smoke_runner_v0_1 as smoke             # noqa: E402

PACKAGE_SCHEMA = "adapted-m3-tier2-package-v0.3"
STATE_UNBOUND = "TIER2_ANCHORS_UNBOUND"
STATE_BOUND = "TIER2_PACKAGE_PASS"
EDR_ANCHORS = smoke.TIER2_REFERENCE_STAGES
_ARTEFACT_ROLES = smoke.TIER2_REFERENCE_ROLES
_TOOLCHAIN_KEYS = smoke._TOOLCHAIN_RECORD_KEYS
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
_FAKE_TOKENS = ("", contract.UNBOUND, "TBD", "tbd", "N/A", "null", "None", "FIXTURE", "fixture")


class Tier2PackageError(Exception):
    """Fail-closed refusal in the Tier-2 package builder."""


def _require(cond, err):
    if not cond:
        raise Tier2PackageError(err)


def _is_sha(s):
    return isinstance(s, str) and bool(_SHA_RE.match(s))


def _reject_fake(value, where):
    """A 'bound' value that is a sentinel / blank / TBD / repeated-character digest is a FAKE, not a binding."""
    _require(value not in _FAKE_TOKENS, "anchor_value_is_sentinel:%s" % where)
    if isinstance(value, str) and len(value) >= 8:
        _require(len(set(value)) > 2, "anchor_value_repeated_character:%s" % where)
    return value


def _validate_toolchain(toolchain):
    try:
        return smoke.validate_bound_toolchain_record(toolchain)
    except smoke.SmokeRunnerError as exc:
        raise Tier2PackageError("tier2_%s" % exc) from exc


def unbound_anchor_set():
    """The four EDR inner anchors, all unbound -- the honest pre-smoke state."""
    return {name: contract.UNBOUND for name in EDR_ANCHORS}


def build_package(smoke_receipt, artefacts, toolchain, source_closure_digest):
    """Assemble the four-stage Tier-2 package from an authenticated smoke receipt.

    ``artefacts`` is GGG/DWW x monomer_em/full_em/nvt/npt x EDR/TPR/GRO/log.  It is retained as an explicit
    input for the package builder but must equal the physical rows already emitted by the fixed smoke entry.
    """
    _require(isinstance(smoke_receipt, dict) and smoke_receipt.get("schema") == smoke.SMOKE_SCHEMA,
             "smoke_receipt_schema_ne")
    _require(smoke_receipt.get("status") == smoke.STATUS_PASS, "smoke_receipt_not_pass")
    _require(smoke_receipt.get("source_authenticated") is True, "smoke_receipt_not_authenticated")
    _require(smoke_receipt.get("enters_formal_228") is False, "smoke_receipt_claims_formal_228")
    recomputed = contract.digest({k: v for k, v in smoke_receipt.items() if k != "smoke_receipt_digest"})
    _require(recomputed == smoke_receipt.get("smoke_receipt_digest"), "smoke_receipt_digest_ne")
    for _r in smoke_receipt["runs"]:
        _require(_r.get("technical_verdict") == "TECHNICAL_PASS",
                 "smoke_run_technical_verdict_not_clean:%s" % _r.get("smoke_run_id"))
    run_ids = [r["smoke_run_id"] for r in smoke_receipt["runs"]]
    _require(len(run_ids) == 2 and len(set(run_ids)) == 2, "smoke_runs_ne_2")

    _require(isinstance(artefacts, dict) and set(artefacts) == set(run_ids), "artefact_run_set_ne")
    bound_artefacts = {}
    for rid in sorted(run_ids):
        per_run = artefacts[rid]
        _require(isinstance(per_run, dict) and frozenset(per_run) == frozenset(EDR_ANCHORS),
                 "artefact_stage_set_ne:%s" % rid)
        stage_rows = {}
        for stage in EDR_ANCHORS:
            roles = per_run[stage]
            _require(isinstance(roles, dict) and frozenset(roles) == frozenset(_ARTEFACT_ROLES),
                     "artefact_role_set_ne:%s:%s" % (rid, stage))
            rows = {}
            for role in _ARTEFACT_ROLES:
                a = roles[role]
                _require(isinstance(a, dict) and set(a) == {"relpath", "size", "sha256"},
                         "artefact_keys_ne:%s:%s:%s" % (rid, stage, role))
                _require(isinstance(a["relpath"], str) and a["relpath"]
                         and not a["relpath"].startswith("/") and ".." not in a["relpath"].split("/"),
                         "artefact_relpath_not_root_relative:%s:%s:%s" % (rid, stage, role))
                _require(type(a["size"]) is int and a["size"] > 0,
                         "artefact_size_invalid:%s:%s:%s" % (rid, stage, role))
                _require(_is_sha(a["sha256"]), "artefact_sha_invalid:%s:%s:%s" % (rid, stage, role))
                rows[role] = dict(a)
            stage_rows[stage] = rows
        bound_artefacts[rid] = stage_rows

    bound_toolchain = _validate_toolchain(toolchain)
    _require(smoke_receipt.get("gmx_toolchain_digest") == contract.digest(bound_toolchain),
             "smoke_toolchain_digest_ne")
    _require(smoke_receipt.get("gmx_toolchain") == bound_toolchain, "tier2_toolchain_ne_smoke_receipt")
    _require(_is_sha(source_closure_digest), "source_closure_digest_invalid")
    _require(source_closure_digest == smoke_receipt.get("source_closure_digest"),
             "tier2_smoke_source_closure_ne_smoke_receipt")
    stage2_source_closure_digest = smoke_receipt.get("stage2_source_closure_digest")
    _require(_is_sha(stage2_source_closure_digest), "tier2_stage2_source_closure_invalid")
    physical = smoke_receipt.get("tier2_stage_artefacts")
    _require(isinstance(physical, dict) and set(physical) == set(run_ids),
             "tier2_smoke_physical_artefacts_ne_runs")
    _require(bound_artefacts == physical, "tier2_artefacts_ne_smoke_receipt")
    energy_plan = smoke_receipt.get("tier2_energy_plan")
    _require(isinstance(energy_plan, dict) and energy_plan.get("canonical_identity") == "GGG",
             "tier2_canonical_identity_ne_preregistered_GGG")
    _require(energy_plan.get("schema") == smoke.TIER2_ENERGY_PLAN_SCHEMA
             and energy_plan.get("menu_parser") == smoke.TIER2_MENU_PARSER
             and energy_plan.get("canonicalizer") == smoke.TIER2_XVG_CANONICALIZER,
             "tier2_energy_plan_protocol_ne")
    _require(energy_plan.get("plan_digest") == contract.digest(
        {k: v for k, v in energy_plan.items() if k != "plan_digest"}), "tier2_energy_plan_digest_ne")
    for rid in run_ids:
        _require(frozenset(energy_plan["runs"][rid]["stages"]) == frozenset(EDR_ANCHORS),
                 "tier2_energy_stage_set_ne:%s" % rid)
        for stage in EDR_ANCHORS:
            planned = energy_plan["runs"][rid]["stages"][stage]["artifact_relpaths"]
            for role in _ARTEFACT_ROLES:
                _require(bound_artefacts[rid][stage][role]["relpath"] == os.path.join(rid, planned[role]),
                         "tier2_artefact_root_relpath_ne_plan:%s:%s:%s" % (rid, stage, role))

    anchors = unbound_anchor_set()      # ALWAYS four UNBOUND anchors: there is no injection parameter

    package = {"schema": PACKAGE_SCHEMA, "smoke_receipt_digest": smoke_receipt["smoke_receipt_digest"],
               "run_ids": sorted(run_ids), "artefacts": bound_artefacts, "toolchain": bound_toolchain,
               "source_closure_digest": source_closure_digest,
               "stage2_source_closure_digest": stage2_source_closure_digest,
               "edr_anchors": anchors,
               "energy_plan": energy_plan, "edr_evidence_digest": contract.UNBOUND,
               "stage_metadata": contract.UNBOUND, "xvg_artefacts": contract.UNBOUND,
               "measured_throughput": smoke_receipt["measured_throughput"],
               "reads_scientific_value": False}
    package["state"] = STATE_UNBOUND if unbound_anchors(package) else STATE_BOUND
    package["package_outer_digest"] = contract.digest(
        {k: v for k, v in package.items() if k != "package_outer_digest"})
    return package


def unbound_anchors(package):
    return sorted(n for n, v in package["edr_anchors"].items() if v == contract.UNBOUND)


_TRANSCRIPT_KEYS = frozenset({"argv", "rc", "stdout_sha256", "stdout_text", "source_relpath",
                              "source_size", "source_sha256", "menu_argv", "menu_rc",
                              "menu_stdin_text", "menu_stdout_text", "menu_stderr_text", "extract_stdin_text",
                              "extract_stdout_text", "extract_stderr_text",
                              "menu_stdin_sha256", "menu_stdout_sha256", "menu_stderr_sha256",
                              "extract_stdin_sha256",
                              "extract_stdout_sha256", "extract_stderr_sha256",
                              "xvg_relpath", "xvg_size", "xvg_sha256"})


def _verify_transcript(transcript, edr_bytes, expected_relpath):
    """A GROMACS transcript is evidence only when it is BOUND to the physical EDR it describes: exact argv,
    rc == 0, a stdout digest that matches the recorded text, and the artefact's own size + sha256."""
    _require(isinstance(transcript, dict) and frozenset(transcript) == _TRANSCRIPT_KEYS,
             "edr_transcript_keys_ne")
    _require(isinstance(transcript["argv"], list) and transcript["argv"], "edr_transcript_argv_empty")
    _require(transcript["rc"] == 0 and type(transcript["rc"]) is int, "edr_transcript_rc_ne_zero")
    _require(transcript["source_relpath"] == expected_relpath, "edr_transcript_relpath_ne")
    _require(len(edr_bytes) == transcript["source_size"], "edr_transcript_size_ne_artifact")
    _require(hashlib.sha256(bytes(edr_bytes)).hexdigest() == transcript["source_sha256"],
             "edr_transcript_sha_ne_artifact")
    text = transcript["stdout_text"]
    _require(isinstance(text, str) and text, "edr_transcript_stdout_empty")
    _require(hashlib.sha256(text.encode("utf-8")).hexdigest() == transcript["stdout_sha256"],
             "edr_transcript_stdout_digest_ne")
    for key in ("menu_stdin_sha256", "menu_stdout_sha256", "menu_stderr_sha256", "extract_stdin_sha256",
                "extract_stdout_sha256", "extract_stderr_sha256", "xvg_sha256"):
        _require(_is_sha(transcript[key]), "edr_transcript_digest_invalid:%s" % key)
    for text_key, digest_key in (("menu_stdin_text", "menu_stdin_sha256"),
                                 ("menu_stdout_text", "menu_stdout_sha256"),
                                 ("menu_stderr_text", "menu_stderr_sha256"),
                                 ("extract_stdin_text", "extract_stdin_sha256"),
                                 ("extract_stdout_text", "extract_stdout_sha256"),
                                 ("extract_stderr_text", "extract_stderr_sha256")):
        raw_text = transcript[text_key]
        _require(isinstance(raw_text, str), "edr_transcript_raw_text_not_str:%s" % text_key)
        _require(hashlib.sha256(raw_text.encode("utf-8")).hexdigest() == transcript[digest_key],
                 "edr_transcript_raw_text_digest_ne:%s" % text_key)
    _require(type(transcript["menu_rc"]) is int and transcript["menu_rc"] == 0,
             "edr_menu_rc_ne_zero")
    _require(type(transcript["xvg_size"]) is int and transcript["xvg_size"] > 0,
             "edr_xvg_size_invalid")
    return text


def _derive_anchors_from_edr(edr_bytes, edr_text):
    """Derive per-stage technical metadata; EDR bytes are never decoded, only hashed."""
    _require(isinstance(edr_bytes, (bytes, bytearray)) and edr_bytes, "edr_bytes_empty")
    times, terms = [], []
    for line in str(edr_text).splitlines():
        t = line.strip()
        if t.startswith("time="):
            times.append(float(t.split("=", 1)[1]))
        elif t.startswith("term="):
            terms.append(t.split("=", 1)[1].strip())
    _require(times, "edr_no_time_rows")
    _require(terms, "edr_no_term_rows")
    span_mps = int(round(times[-1] * 1000)) - int(round(times[0] * 1000))
    _require(span_mps > 0, "edr_time_span_not_positive")
    return {"edr_frame_count": len(times), "edr_time_span_ps": span_mps / 1000.0,
            "edr_term_set_digest": contract.digest(sorted(terms)),
            "edr_bytes_sha256": hashlib.sha256(bytes(edr_bytes)).hexdigest()}


def _gro_identity(raw, where):
    try:
        lines = bytes(raw).decode("utf-8").splitlines()
        n_atoms = int(lines[1].strip())
    except (UnicodeDecodeError, IndexError, ValueError) as exc:
        raise Tier2PackageError("gro_identity_unreadable:%s" % where) from exc
    _require(n_atoms > 0 and len(lines) == n_atoms + 3, "gro_identity_line_count_ne:%s" % where)
    # Fixed-width residue/atom/serial columns are the ordered identity; coordinates are intentionally absent.
    order = [line[:20] for line in lines[2:2 + n_atoms]]
    return {"n_atoms": n_atoms, "atom_order_digest": contract.digest(order)}


def _bind_edr_anchors_core(package, edr_root, transcripts):
    """Bind GGG's four fresh stage EDR SHAs after authenticating all 2 x 4 stage packages."""
    toolchain = _validate_toolchain(package.get("toolchain"))
    _require(isinstance(edr_root, str) and edr_root, "edr_root_invalid")
    energy_plan = package.get("energy_plan")
    _require(isinstance(energy_plan, dict) and energy_plan.get("canonical_identity") == "GGG",
             "tier2_canonical_identity_ne_preregistered_GGG")
    _require(energy_plan.get("plan_digest") == contract.digest(
        {k: v for k, v in energy_plan.items() if k != "plan_digest"}), "tier2_energy_plan_digest_ne")
    _require(isinstance(transcripts, dict) and set(transcripts) == set(package["run_ids"]),
             "edr_transcript_set_ne_runs")
    metadata, xvg_rows = {}, {}
    for rid in package["run_ids"]:
        _require(isinstance(transcripts[rid], dict)
                 and frozenset(transcripts[rid]) == frozenset(EDR_ANCHORS),
                 "edr_transcript_stage_set_ne:%s" % rid)
        metadata[rid], xvg_rows[rid] = {}, {}
        for stage in EDR_ANCHORS:
            planned = energy_plan["runs"][rid]["stages"][stage]
            transcript = transcripts[rid][stage]
            argv = (transcript or {}).get("argv") or []
            _require(argv == planned["extract_argv"] and len(argv) >= 4
                     and argv[:2] == [toolchain["gmx_realpath"], "energy"] and argv.count("-f") == 1,
                     "edr_transcript_argv_not_role_command:%s:%s" % (rid, stage))
            _require((transcript or {}).get("menu_argv") == planned["menu_argv"],
                     "edr_menu_argv_ne_plan:%s:%s" % (rid, stage))
            _require((transcript or {}).get("menu_stdin_text") == planned["menu_stdin"],
                     "edr_menu_stdin_ne_plan:%s:%s" % (rid, stage))
            _require(argv[argv.index("-f") + 1] == planned["artifact_relpaths"]["edr"],
                     "edr_transcript_argv_target_ne_relpath:%s:%s" % (rid, stage))
            _require((transcript or {}).get("xvg_relpath") == planned["xvg_relpath"],
                     "edr_xvg_relpath_ne_plan:%s:%s" % (rid, stage))
            physical = {}
            for role in _ARTEFACT_ROLES:
                row = package["artefacts"][rid][stage][role]
                path = os.path.join(edr_root, row["relpath"])
                _require(not os.path.islink(path) and os.path.isfile(path),
                         "tier2_artefact_not_regular:%s:%s:%s" % (rid, stage, role))
                with open(path, "rb") as fh:
                    raw = fh.read()
                _require(len(raw) == row["size"] and hashlib.sha256(raw).hexdigest() == row["sha256"],
                         "tier2_artefact_bytes_ne_manifest:%s:%s:%s" % (rid, stage, role))
                physical[role] = raw
            text = _verify_transcript(transcript, physical["edr"],
                                      package["artefacts"][rid][stage]["edr"]["relpath"])
            _pairs, selected_indices = _parse_real_energy_menu(
                transcript["menu_stdout_text"] + "\n" + transcript["menu_stderr_text"],
                planned["selected_terms"])
            expected_stdin = " ".join(str(i) for i in selected_indices) + " 0\n"
            _require(transcript["extract_stdin_text"] == expected_stdin,
                     "edr_extract_stdin_ne_live_menu:%s:%s" % (rid, stage))
            xvg_rel = os.path.join(rid, planned["xvg_relpath"])
            xvg_path = os.path.join(edr_root, xvg_rel)
            _require(os.path.isfile(xvg_path) and not os.path.islink(xvg_path),
                     "tier2_xvg_not_regular:%s:%s" % (rid, stage))
            with open(xvg_path, "rb") as fh:
                xvg_raw = fh.read()
            _require(len(xvg_raw) == transcript["xvg_size"]
                     and hashlib.sha256(xvg_raw).hexdigest() == transcript["xvg_sha256"],
                     "tier2_xvg_bytes_ne_transcript:%s:%s" % (rid, stage))
            canonical = _canonicalize_xvg(xvg_raw, planned["selected_terms"])
            _require(canonical == text,
                     "tier2_xvg_canonical_projection_ne_transcript:%s:%s" % (rid, stage))
            stage_meta = _derive_anchors_from_edr(physical["edr"], canonical)
            stage_meta.update(_gro_identity(physical["gro"], "%s:%s" % (rid, stage)))
            metadata[rid][stage] = stage_meta
            xvg_rows[rid][stage] = {"relpath": xvg_rel, "size": len(xvg_raw),
                                    "sha256": hashlib.sha256(xvg_raw).hexdigest()}
    for stage in EDR_ANCHORS:
        term_digests = {metadata[rid][stage]["edr_term_set_digest"] for rid in package["run_ids"]}
        _require(len(term_digests) == 1, "edr_term_roster_drift_between_runs:%s" % stage)
        identities = {(metadata[rid][stage]["n_atoms"], metadata[rid][stage]["atom_order_digest"])
                      for rid in package["run_ids"]}
        _require(len(identities) == 2, "tier2_stage_identity_not_distinct:%s" % stage)
    canonical_rid = smoke.smoke_run_id("GGG")
    derived = {stage: metadata[canonical_rid][stage]["edr_bytes_sha256"] for stage in EDR_ANCHORS}
    out = dict(package["edr_anchors"])
    for stage in EDR_ANCHORS:
        _require(out[stage] == contract.UNBOUND, "anchor_rebind_forbidden:%s" % stage)
        value = _reject_fake(derived[stage], stage)
        _require(_is_sha(value), "edr_anchor_not_sha:%s" % stage)
        out[stage] = value
    bound = dict(package, edr_anchors=out, edr_evidence_digest=contract.digest(transcripts),
                 stage_metadata=metadata, xvg_artefacts=xvg_rows)
    bound["state"] = STATE_UNBOUND if unbound_anchors(bound) else STATE_BOUND
    bound["package_outer_digest"] = contract.digest(
        {k: v for k, v in bound.items() if k != "package_outer_digest"})
    return bound


_PACKAGE_KEYS = frozenset({"schema", "smoke_receipt_digest", "run_ids", "artefacts", "toolchain",
                           "source_closure_digest", "stage2_source_closure_digest",
                           "edr_anchors", "measured_throughput",
                           "energy_plan", "edr_evidence_digest", "stage_metadata", "xvg_artefacts",
                           "reads_scientific_value", "state", "package_outer_digest"})
_ENERGY_PLAN_KEYS = frozenset({"schema", "menu_parser", "canonicalizer", "canonical_identity",
                               "runs", "plan_digest"})
_ENERGY_STAGE_KEYS = frozenset({"artifact_relpaths", "menu_argv", "menu_stdin", "selected_terms",
                                "extract_argv", "xvg_relpath", "evidence_env"})
_STAGE_META_KEYS = frozenset({"edr_frame_count", "edr_time_span_ps", "edr_term_set_digest",
                              "edr_bytes_sha256", "n_atoms", "atom_order_digest"})
_THROUGHPUT_KEYS = frozenset({"schema", "samples", "min_ns_per_day", "max_ns_per_day",
                              "reads_scientific_value", "throughput_digest"})


def _simple_relpath(value, where):
    _require(isinstance(value, str) and value and not value.startswith("/") and "\\" not in value
             and ".." not in value.split("/") and "//" not in value,
             "tier2_relpath_not_simple:%s" % where)
    return value


def _validate_package_energy_plan(package):
    """Validate the persisted plan without relying on JSON mapping insertion order or caller state."""
    plan = package["energy_plan"]
    _require(isinstance(plan, dict) and frozenset(plan) == _ENERGY_PLAN_KEYS,
             "tier2_energy_plan_keys_ne")
    _require(plan["schema"] == smoke.TIER2_ENERGY_PLAN_SCHEMA
             and plan["menu_parser"] == smoke.TIER2_MENU_PARSER
             and plan["canonicalizer"] == smoke.TIER2_XVG_CANONICALIZER,
             "tier2_energy_plan_protocol_ne")
    _require(plan["canonical_identity"] == "GGG", "tier2_canonical_identity_ne_preregistered_GGG")
    _require(_is_sha(plan["plan_digest"]) and plan["plan_digest"] == contract.digest(
        {k: v for k, v in plan.items() if k != "plan_digest"}), "tier2_energy_plan_digest_ne")
    runs = plan["runs"]
    _require(isinstance(runs, dict) and set(runs) == set(package["run_ids"]),
             "tier2_energy_plan_run_set_ne")
    selected_by_stage = {stage: [] for stage in EDR_ANCHORS}
    for rid in package["run_ids"]:
        run = runs[rid]
        _require(isinstance(run, dict) and frozenset(run) == {"stages"},
                 "tier2_energy_run_keys_ne:%s" % rid)
        stages = run["stages"]
        _require(isinstance(stages, dict) and frozenset(stages) == frozenset(EDR_ANCHORS),
                 "tier2_energy_stage_set_ne:%s" % rid)
        xvg_paths, artefact_paths = [], set()
        for stage in EDR_ANCHORS:
            spec = stages[stage]
            where = "%s:%s" % (rid, stage)
            _require(isinstance(spec, dict) and frozenset(spec) == _ENERGY_STAGE_KEYS,
                     "tier2_energy_stage_keys_ne:%s" % where)
            roles = spec["artifact_relpaths"]
            _require(isinstance(roles, dict) and frozenset(roles) == frozenset(_ARTEFACT_ROLES),
                     "tier2_energy_role_set_ne:%s" % where)
            for role in _ARTEFACT_ROLES:
                rel = _simple_relpath(roles[role], "%s:%s" % (where, role))
                artefact_paths.add(rel)
                _require(package["artefacts"][rid][stage][role]["relpath"] == os.path.join(rid, rel),
                         "tier2_artefact_relpath_ne_plan:%s:%s" % (where, role))
            edr = roles["edr"]
            try:
                contract.assert_env_clean(spec["evidence_env"])
                contract.assert_argv_clean(spec["menu_argv"])
                contract.assert_argv_clean(spec["extract_argv"])
            except contract.ExecutionContractError as exc:
                raise Tier2PackageError("tier2_energy_command_invalid:%s:%s" % (where, exc)) from exc
            for key in ("menu_argv", "extract_argv"):
                argv = spec[key]
                _require(len(argv) >= 4 and argv[:2] == [package["toolchain"]["gmx_realpath"], "energy"]
                         and argv.count("-f") == 1 and argv[argv.index("-f") + 1] == edr,
                         "tier2_energy_argv_ne_bound_edr:%s:%s" % (where, key))
            _require(spec["menu_argv"] == [package["toolchain"]["gmx_realpath"], "energy", "-f", edr,
                                           "-o", "/dev/null"],
                     "tier2_menu_probe_argv_ne_dev_null:%s" % where)
            xvg = _simple_relpath(spec["xvg_relpath"], "%s:xvg" % where)
            _require(spec["extract_argv"].count("-o") == 1
                     and spec["extract_argv"][spec["extract_argv"].index("-o") + 1] == xvg,
                     "tier2_extract_xvg_ne_plan:%s" % where)
            terms = spec["selected_terms"]
            _require(isinstance(terms, list) and terms
                     and all(isinstance(term, str) and term and not any(c.isspace() for c in term)
                             for term in terms)
                     and len(set(terms)) == len(terms), "tier2_selected_terms_invalid:%s" % where)
            _require(terms == list(smoke.TIER2_FROZEN_SELECTED_TERMS[stage]),
                     "tier2_selected_terms_ne_frozen_roster:%s" % where)
            _require(spec["menu_stdin"] == terms[0] + "\n0\n",
                     "tier2_menu_stdin_ne_frozen_first_term:%s" % where)
            selected_by_stage[stage].append(terms)
            xvg_paths.append(xvg)
        _require(len(set(xvg_paths)) == len(EDR_ANCHORS), "tier2_xvg_relpaths_not_unique:%s" % rid)
        collisions = sorted(set(xvg_paths) & artefact_paths)
        _require(not collisions, "tier2_xvg_relpath_collides_artefact:%s:%s" %
                 (rid, ",".join(collisions)))
    for stage in EDR_ANCHORS:
        _require(all(terms == selected_by_stage[stage][0] for terms in selected_by_stage[stage][1:]),
                 "tier2_selected_terms_drift_between_runs:%s" % stage)
    return plan


def _validate_measured_throughput(row, n_runs):
    _require(isinstance(row, dict) and frozenset(row) == _THROUGHPUT_KEYS,
             "tier2_throughput_keys_ne")
    _require(row["schema"] == "adapted-m3-measured-throughput-v0.1"
             and type(row["samples"]) is int and row["samples"] == n_runs
             and row["reads_scientific_value"] is False,
             "tier2_throughput_identity_ne")
    lo, hi = row["min_ns_per_day"], row["max_ns_per_day"]
    _require(type(lo) in (int, float) and type(hi) in (int, float)
             and math.isfinite(lo) and math.isfinite(hi) and 0 < lo <= hi,
             "tier2_throughput_values_invalid")
    _require(_is_sha(row["throughput_digest"]) and row["throughput_digest"] == contract.digest(
        {k: v for k, v in row.items() if k != "throughput_digest"}),
        "tier2_throughput_digest_ne")
    return row


def assert_frozen(package):
    """Independently validate every persisted Tier-2 authority field, not merely its outer digest."""
    _require(isinstance(package, dict) and frozenset(package) == _PACKAGE_KEYS, "tier2_package_keys_ne")
    _require(package["schema"] == PACKAGE_SCHEMA, "tier2_package_schema_ne")
    expected_runs = sorted(smoke.smoke_run_id(seq) for seq in contract.SMOKE_SEQUENCES)
    _require(package["run_ids"] == expected_runs, "tier2_package_run_ids_ne_smoke")
    for key in ("smoke_receipt_digest", "source_closure_digest", "stage2_source_closure_digest"):
        _require(_is_sha(package[key]), "tier2_package_digest_invalid:%s" % key)
    _validate_toolchain(package["toolchain"])

    artefacts = package["artefacts"]
    _require(isinstance(artefacts, dict) and set(artefacts) == set(expected_runs),
             "tier2_artefact_run_set_ne")
    for rid in expected_runs:
        _require(isinstance(artefacts[rid], dict)
                 and frozenset(artefacts[rid]) == frozenset(EDR_ANCHORS),
                 "tier2_artefact_stage_set_ne:%s" % rid)
        for stage in EDR_ANCHORS:
            roles = artefacts[rid][stage]
            _require(isinstance(roles, dict) and frozenset(roles) == frozenset(_ARTEFACT_ROLES),
                     "tier2_artefact_role_set_ne:%s:%s" % (rid, stage))
            for role in _ARTEFACT_ROLES:
                row = roles[role]
                _require(isinstance(row, dict) and frozenset(row) == {"relpath", "size", "sha256"},
                         "tier2_artefact_row_keys_ne:%s:%s:%s" % (rid, stage, role))
                _simple_relpath(row["relpath"], "%s:%s:%s" % (rid, stage, role))
                _require(row["relpath"].startswith(rid + os.sep),
                         "tier2_artefact_not_under_run:%s:%s:%s" % (rid, stage, role))
                _require(type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"]),
                         "tier2_artefact_size_or_sha_invalid:%s:%s:%s" % (rid, stage, role))

    _validate_package_energy_plan(package)
    anchors = package["edr_anchors"]
    _require(isinstance(anchors, dict) and frozenset(anchors) == frozenset(EDR_ANCHORS),
             "tier2_anchor_set_ne")
    missing = unbound_anchors(package)
    _require(not missing, "tier2_anchors_unbound:%s" % ",".join(missing))
    for stage in EDR_ANCHORS:
        _require(_is_sha(_reject_fake(anchors[stage], stage)), "edr_anchor_not_sha:%s" % stage)
    _require(package["state"] == STATE_BOUND, "tier2_state_ne_pass")
    _require(_is_sha(_reject_fake(package["edr_evidence_digest"], "edr_evidence_digest")),
             "tier2_edr_evidence_digest_unbound")
    metadata, xvg_rows = package["stage_metadata"], package["xvg_artefacts"]
    _require(isinstance(metadata, dict) and set(metadata) == set(expected_runs)
             and isinstance(xvg_rows, dict) and set(xvg_rows) == set(expected_runs),
             "tier2_stage_evidence_run_set_ne")
    for rid in expected_runs:
        _require(isinstance(metadata[rid], dict)
                 and frozenset(metadata[rid]) == frozenset(EDR_ANCHORS)
                 and isinstance(xvg_rows[rid], dict)
                 and frozenset(xvg_rows[rid]) == frozenset(EDR_ANCHORS),
                 "tier2_stage_evidence_stage_set_ne:%s" % rid)
        for stage in EDR_ANCHORS:
            meta = metadata[rid][stage]
            _require(isinstance(meta, dict) and frozenset(meta) == _STAGE_META_KEYS,
                     "tier2_stage_metadata_keys_ne:%s:%s" % (rid, stage))
            _require(type(meta["edr_frame_count"]) is int and meta["edr_frame_count"] >= 2
                     and type(meta["n_atoms"]) is int and meta["n_atoms"] > 0,
                     "tier2_stage_metadata_counts_invalid:%s:%s" % (rid, stage))
            span = meta["edr_time_span_ps"]
            _require(type(span) in (int, float) and math.isfinite(span) and span > 0,
                     "tier2_stage_metadata_span_invalid:%s:%s" % (rid, stage))
            for key in ("edr_term_set_digest", "edr_bytes_sha256", "atom_order_digest"):
                _require(_is_sha(meta[key]), "tier2_stage_metadata_digest_invalid:%s:%s:%s" %
                         (rid, stage, key))
            _require(meta["edr_bytes_sha256"] == artefacts[rid][stage]["edr"]["sha256"],
                     "tier2_stage_edr_sha_ne_artefact:%s:%s" % (rid, stage))
            xvg = xvg_rows[rid][stage]
            _require(isinstance(xvg, dict) and frozenset(xvg) == {"relpath", "size", "sha256"},
                     "tier2_xvg_row_keys_ne:%s:%s" % (rid, stage))
            expected_rel = os.path.join(rid, package["energy_plan"]["runs"][rid]["stages"][stage]
                                        ["xvg_relpath"])
            _require(xvg["relpath"] == expected_rel and type(xvg["size"]) is int and xvg["size"] > 0
                     and _is_sha(xvg["sha256"]), "tier2_xvg_row_invalid:%s:%s" % (rid, stage))
    for stage in EDR_ANCHORS:
        term_digests = {metadata[rid][stage]["edr_term_set_digest"] for rid in expected_runs}
        identities = {(metadata[rid][stage]["n_atoms"], metadata[rid][stage]["atom_order_digest"])
                      for rid in expected_runs}
        _require(len(term_digests) == 1, "edr_term_roster_drift_between_runs:%s" % stage)
        _require(len(identities) == 2, "tier2_stage_identity_not_distinct:%s" % stage)
    canonical_rid = smoke.smoke_run_id("GGG")
    _require(all(anchors[stage] == metadata[canonical_rid][stage]["edr_bytes_sha256"]
                 for stage in EDR_ANCHORS), "tier2_anchors_ne_canonical_metadata")
    _validate_measured_throughput(package["measured_throughput"], len(expected_runs))
    _require(package["reads_scientific_value"] is False, "tier2_reads_scientific_value_ne_false")
    recomputed = contract.digest({k: v for k, v in package.items() if k != "package_outer_digest"})
    _require(_is_sha(package["package_outer_digest"])
             and recomputed == package["package_outer_digest"], "tier2_outer_digest_ne_recomputed")
    return True


def _decode(raw, where):
    try:
        return bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise Tier2PackageError("energy_%s_not_utf8" % where) from exc


def _run_energy(argv, cwd, env, stdin_text):
    try:
        return subprocess.run(argv, cwd=cwd, env=dict(env), input=stdin_text.encode("utf-8"),
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise Tier2PackageError("energy_command_launch_failed:%s" % exc) from exc


def _parse_real_energy_menu(text, selected_terms):
    """Map frozen term names to unique live indices; numeric indices are deliberately post-run facts."""
    marker = "Select the terms"
    _require(str(text).count(marker) == 1, "energy_menu_select_marker_ne_exactly_one")
    body = str(text).split(marker, 1)[1]
    pairs = [(int(i), term) for i, term in
             re.findall(r"(?<!\S)(\d+)\s+([A-Za-z][A-Za-z0-9_.+:/-]*)", body)]
    _require(pairs, "energy_menu_has_no_index_term_rows")
    indices = [i for i, _term in pairs]
    terms = [term for _i, term in pairs]
    _require(len(set(indices)) == len(indices), "energy_menu_duplicate_index")
    _require(len(set(terms)) == len(terms), "energy_menu_duplicate_term")
    positions, selected_indices = [], []
    for term in selected_terms:
        hits = [(pos, idx) for pos, (idx, observed) in enumerate(pairs) if observed == term]
        _require(len(hits) == 1, "energy_selected_term_ne_exactly_once:%s" % term)
        positions.append(hits[0][0]); selected_indices.append(hits[0][1])
    _require(positions == sorted(positions), "energy_selected_term_order_ne_live_menu")
    return pairs, selected_indices


def _canonicalize_xvg(raw, selected_terms):
    text = _decode(raw, "xvg")
    legends = [(int(i), term) for i, term in
               re.findall(r'(?m)^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text)]
    legends.sort()
    _require([i for i, _term in legends] == list(range(len(selected_terms))),
             "energy_xvg_legend_indices_ne_0_to_n")
    _require([term for _i, term in legends] == list(selected_terms),
             "energy_xvg_legends_ne_selected_terms")
    times = []
    for line in text.splitlines():
        body = line.strip()
        if not body or body.startswith(("#", "@")):
            continue
        try:
            values = [float(x) for x in body.split()]
        except ValueError as exc:
            raise Tier2PackageError("energy_xvg_data_not_numeric") from exc
        _require(len(values) == len(selected_terms) + 1 and all(math.isfinite(x) for x in values),
                 "energy_xvg_data_columns_or_finiteness_ne")
        times.append(values[0])
    _require(len(times) >= 2, "energy_xvg_frame_count_lt_two")
    time_mps = [int(round(t * 1000)) for t in times]
    _require(time_mps[0] >= 0 and all(b > a for a, b in zip(time_mps, time_mps[1:])),
             "energy_xvg_time_grid_not_strict_increasing")
    return "".join("term=%s\n" % term for term in selected_terms) + \
        "".join("time=%.9g\n" % value for value in times)


def _fixed_edr_transcript_producer(package, edr_root):
    """Fixed menu -> name lookup -> derived stdin -> XVG producer, with no caller text channel."""
    plan = package["energy_plan"]
    transcripts = {}
    for rid in package["run_ids"]:
        cwd = os.path.join(edr_root, rid)
        _require(os.path.isdir(cwd) and not os.path.islink(cwd) and os.path.realpath(cwd) == cwd,
                 "energy_run_root_not_canonical_directory:%s" % rid)
        transcripts[rid] = {}
        for stage in EDR_ANCHORS:
            row = plan["runs"][rid]["stages"][stage]
            menu = _run_energy(row["menu_argv"], cwd, row["evidence_env"], row["menu_stdin"])
            _require(type(menu.returncode) is int and menu.returncode == 0,
                     "energy_menu_rc_ne_zero:%s:%s" % (rid, stage))
            menu_stdout = _decode(menu.stdout, "menu_stdout:%s:%s" % (rid, stage))
            menu_stderr = _decode(menu.stderr, "menu_stderr:%s:%s" % (rid, stage))
            _pairs, indices = _parse_real_energy_menu(menu_stdout + "\n" + menu_stderr,
                                                      row["selected_terms"])
            stdin_text = " ".join(str(i) for i in indices) + " 0\n"
            extract = _run_energy(row["extract_argv"], cwd, row["evidence_env"], stdin_text)
            _require(type(extract.returncode) is int and extract.returncode == 0,
                     "energy_extract_rc_ne_zero:%s:%s" % (rid, stage))
            xvg_path = os.path.join(cwd, row["xvg_relpath"])
            _require(os.path.isfile(xvg_path) and not os.path.islink(xvg_path),
                     "energy_xvg_missing:%s:%s" % (rid, stage))
            with open(xvg_path, "rb") as fh:
                xvg = fh.read()
            canonical = _canonicalize_xvg(xvg, row["selected_terms"])
            edr_rel = package["artefacts"][rid][stage]["edr"]["relpath"]
            edr_path = os.path.join(edr_root, edr_rel)
            with open(edr_path, "rb") as fh:
                edr = fh.read()
            transcripts[rid][stage] = {
                "argv": list(row["extract_argv"]), "rc": extract.returncode,
                "stdout_text": canonical, "stdout_sha256": hashlib.sha256(canonical.encode()).hexdigest(),
                "source_relpath": edr_rel, "source_size": len(edr),
                "source_sha256": hashlib.sha256(edr).hexdigest(),
                "menu_argv": list(row["menu_argv"]), "menu_rc": menu.returncode,
                "menu_stdin_text": row["menu_stdin"],
                "menu_stdout_text": menu_stdout, "menu_stderr_text": menu_stderr,
                "extract_stdin_text": stdin_text,
                "extract_stdout_text": _decode(extract.stdout, "extract_stdout:%s:%s" % (rid, stage)),
                "extract_stderr_text": _decode(extract.stderr, "extract_stderr:%s:%s" % (rid, stage)),
                "menu_stdin_sha256": hashlib.sha256(row["menu_stdin"].encode()).hexdigest(),
                "menu_stdout_sha256": hashlib.sha256(menu.stdout).hexdigest(),
                "menu_stderr_sha256": hashlib.sha256(menu.stderr).hexdigest(),
                "extract_stdin_sha256": hashlib.sha256(stdin_text.encode()).hexdigest(),
                "extract_stdout_sha256": hashlib.sha256(extract.stdout).hexdigest(),
                "extract_stderr_sha256": hashlib.sha256(extract.stderr).hexdigest(),
                "xvg_relpath": row["xvg_relpath"], "xvg_size": len(xvg),
                "xvg_sha256": hashlib.sha256(xvg).hexdigest(),
            }
    return transcripts


def bind_edr_anchors_from_paths(package, edr_root):
    """PUBLIC binder -- package + root only. The GROMACS transcripts are produced by the FIXED internal
    producer; there is no parameter through which a caller can supply them."""
    _validate_toolchain(package.get("toolchain"))
    try:
        smoke.revalidate_cuda_toolchain_record(package["toolchain"])  # physical JIT gate before producer
    except smoke.SmokeRunnerError as exc:
        raise Tier2PackageError("tier2_%s" % exc) from exc
    transcripts = _fixed_edr_transcript_producer(package, edr_root)
    return _bind_edr_anchors_core(package, edr_root, transcripts)
