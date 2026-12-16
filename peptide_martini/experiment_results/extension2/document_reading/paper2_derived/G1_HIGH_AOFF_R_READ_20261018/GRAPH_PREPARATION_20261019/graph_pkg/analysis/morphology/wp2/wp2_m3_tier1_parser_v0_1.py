"""WP2 adapted-M3 TIER-1 TECHNICAL PARSER (CANDIDATE v0.1) -- P0-B Wave 0, module 4.

Turns a stage's captured stdout/stderr/log TEXT into a TECHNICAL verdict only: fatal errors, LINCS warnings,
NVIDIA Xid events, step/NaN blowups, and the reported performance figure. It answers "did the machine run
correctly", never "what does the physics mean" -- it extracts NO scientific value (no energies, no
observables, no morphology, no SASA/H0), and nothing it returns may enter a science decision.

Pure text in, typed verdict out: no filesystem, no subprocess, no cluster. Fail-closed on malformed input.
"""
from __future__ import annotations

import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract   # noqa: E402

PARSER_SCHEMA = "adapted-m3-tier1-technical-verdict-v0.1"
VERDICT_PASS = "TECHNICAL_PASS"
VERDICT_FAIL = "TECHNICAL_FAIL"

_FATAL = re.compile(r"^\s*-+\s*$|Fatal error|Segmentation fault|core dumped|Aborted|"
                    r"out of memory|CUDA error|cudaMalloc failed", re.IGNORECASE)
_FATAL_STRICT = re.compile(r"Fatal error|Segmentation fault|core dumped|Aborted|out of memory|"
                           r"CUDA error|cudaMalloc failed", re.IGNORECASE)
_LINCS = re.compile(r"LINCS WARNING", re.IGNORECASE)
_XID = re.compile(r"\bXid\b", re.IGNORECASE)
_NONFINITE = re.compile(r"\bnan\b|\binf(?:inity)?\b|Too many LINCS warnings|blowing up",
                        re.IGNORECASE)
_EPSILON_RF_INF_ECHO = re.compile(r"^\s*epsilon-rf\s*=\s*inf\s*$", re.IGNORECASE)
_PERF = re.compile(r"Performance:\s+([0-9]+\.?[0-9]*)\s+([0-9]+\.?[0-9]*)")
_NSDAY = re.compile(r"([0-9]+\.?[0-9]*)\s*ns/day", re.IGNORECASE)


class Tier1ParserError(Exception):
    """Fail-closed refusal in the Tier-1 technical parser."""


def _require(cond, err):
    if not cond:
        raise Tier1ParserError(err)


def _allowed_epsilon_rf_inf_echo(line):
    """The one legal non-finite token is a complete configuration echo, never a result."""
    return _EPSILON_RF_INF_ECHO.fullmatch(line) is not None


def parse_technical(text, *, stage="unknown"):
    """Technical-only extraction. Returns a typed verdict; raises only on malformed input."""
    _require(isinstance(text, str), "text_not_str")
    _require(isinstance(stage, str) and stage, "stage_invalid")
    lines = text.splitlines()
    fatal = sorted({ln.strip()[:120] for ln in lines if _FATAL_STRICT.search(ln)})
    lincs = sum(1 for ln in lines if _LINCS.search(ln))
    xid = sorted({ln.strip()[:120] for ln in lines if _XID.search(ln)})
    numeric_blowup = sorted({ln.strip()[:120] for ln in lines
                             if _NONFINITE.search(ln)
                             and not _allowed_epsilon_rf_inf_echo(ln)})

    ns_per_day = None
    for ln in lines:
        m = _PERF.search(ln)
        if m:
            ns_per_day = float(m.group(1))
            break
        m = _NSDAY.search(ln)
        if m:
            ns_per_day = float(m.group(1))
            break

    ok = not fatal and not xid and lincs == 0 and not numeric_blowup
    verdict = {"schema": PARSER_SCHEMA, "stage": stage, "verdict": VERDICT_PASS if ok else VERDICT_FAIL,
               "fatal": fatal, "lincs_warnings": lincs, "xid_events": xid,
               "numeric_blowup": numeric_blowup, "ns_per_day": ns_per_day,
               "reads_scientific_value": False, "lines_scanned": len(lines)}
    verdict["verdict_digest"] = contract.digest(verdict)
    return verdict


def require_clean(verdict):
    """The per-run PASS hook: a technical verdict must be clean for the run to count."""
    _require(isinstance(verdict, dict) and verdict.get("schema") == PARSER_SCHEMA, "verdict_schema_ne")
    _require(verdict["verdict"] == VERDICT_PASS,
             "technical_verdict_not_clean:fatal=%d,lincs=%d,xid=%d,blowup=%d"
             % (len(verdict["fatal"]), verdict["lincs_warnings"], len(verdict["xid_events"]),
                len(verdict["numeric_blowup"])))
    return True


def measured_throughput(verdicts):
    """Aggregate the reported ns/day across stages (a CAPACITY input, never a science value)."""
    _require(isinstance(verdicts, list) and verdicts, "verdicts_empty")
    values = [v["ns_per_day"] for v in verdicts if v.get("ns_per_day") is not None]
    _require(values, "no_performance_line_found")
    body = {"schema": "adapted-m3-measured-throughput-v0.1", "samples": len(values),
            "min_ns_per_day": min(values), "max_ns_per_day": max(values),
            "reads_scientific_value": False}
    body["throughput_digest"] = contract.digest(body)
    return body
