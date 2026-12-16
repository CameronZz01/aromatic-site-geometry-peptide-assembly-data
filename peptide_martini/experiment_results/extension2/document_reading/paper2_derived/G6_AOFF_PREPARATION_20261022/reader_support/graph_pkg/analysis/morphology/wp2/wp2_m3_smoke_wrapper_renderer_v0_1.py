"""Pure, result-blind renderer for the adapted-M3 GGG/DWW smoke source assets.

The module freezes only construction mechanics that were fixed before a smoke
result exists:

* the independently preregistered twelve-role seed ledger;
* one generic packing entry which consumes the activated Stage-2 cg_mono/ITP
  bytes (it never invokes build_peptide or martinize2);
* two shared EM MDPs and identity-specific seeded NVT/NPT/10-ns MDPs.

It performs no I/O, subprocess, GROMACS, HOLD/AUTH, filesystem mutation, or
scientific-value read.  A deployment builder may write the returned exact bytes
and must then place every physical file in the recursive source closure.
"""
from __future__ import annotations

from decimal import Decimal, InvalidOperation
import hashlib
import json
import re


class SmokeAssetRenderError(Exception):
    """Fail-closed refusal while deriving or validating source bytes."""


SCHEMA = "adapted-m3-smoke-wrapper-renderer-v0.1"
SEED_ROOT_HEX = "8eeda23991994411baf2326be05b9fd0626174963023c6c912983aa080bd0bf6"
SEED_DOMAIN = "wp2-adapted-m3-smoke-technical-only-v0.1"
IDENTITIES = ("GGG", "DWW")
SEED_ROLES = ("insert", "genion", "velocity", "nvt_ld", "npt_ld", "production_ld")
SIGNED31_MAX = (1 << 31) - 1

GMX_REALPATH = (
    "<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/"
    "package/bin.AVX2_256/gmx"
)
GMX_SHA256 = "41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580"

M3_RADII_SHA256 = "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7"
M3_RESOLVER_SHA256 = "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec"
M3_COVERAGE_FILE_SHA256 = "c4ffcc8ad9a24c2542124543957e0ae7b33410689d00ab3fba583b72eeacd048"
M3_COVERAGE_PAYLOAD_DIGEST = "0075685de423486c15b8528cfb8691dd82f3a1fbc557ce5e47164d12fd133a05"
M3_DOMAIN_SIZE = 43
M3_FALLBACK_HITS = 0
M2_RADII_SHA256_FORBIDDEN = "56f8dbcd3267e04f0843be3dda482636d478038ee919641eb1c864e31281d6cb"
M2_RESOLVER_SHA256_FORBIDDEN = "50c1d3919d7e614a02b7a67ef7ac0eda141827da11f7b1cd1d1cf50fc2c578ab"

FF_SHA256 = "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894"
IONS_SHA256 = "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f"
SOLVENTS_SHA256 = "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e"
WATER_SHA256 = "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24"

STAGE2_IDENTITY_SHA256 = {
    "GGG": {
        "cg_mono": "cf61d194999e74ec2b494eb97b4da1e81c3155e4b1a2c06b985d0758a0857da9",
        "native_itp": "81d525d2ac9a1ed5b1ee58db45ee3aa3adb6770010439be72a473639484a614c",
    },
    "DWW": {
        "cg_mono": "db2910454689791a1ba0e0319b983810c7649fe86fa0942ea3a32bf097d1e11d",
        "native_itp": "fca180949625d47c9d03189f1ed018dffa356a04fa144957d04fc7374827fc57",
    },
}

SHARED_MDP_RELPATHS = {
    "monomer_em": "mdp/shared/monomer_em.mdp",
    "full_em": "mdp/shared/full_em.mdp",
}
IDENTITY_MDP_RELPATHS = {
    identity: {
        role: "mdp/%s/%s.mdp" % (identity, role)
        for role in ("nvt", "npt", "production_10ns")
    }
    for identity in IDENTITIES
}
PACKING_ENTRY_RELPATH = "bin/wp2_m3_smoke_pack_v0_1.sh"
PACKING_ENV_KEYS = (
    "WP2_M3_SMOKE_CWD", "WP2_M3_CG_MONO", "WP2_M3_NATIVE_ITP",
    "WP2_M3_MARTINI_FF", "WP2_M3_IONS_ITP", "WP2_M3_SOLVENTS_ITP",
    "WP2_M3_WATER_GRO", "WP2_M3_VDWRADII", "WP2_M3_RESOLVER",
    "WP2_M3_COVERAGE_RECEIPT", "WP2_M3_MONOMER_EM_MDP", "WP2_M3_FULL_EM_MDP",
)
PACKING_EXPECTED_OUTPUTS = (
    "index.ndx", "ions.gro", "monomer_em.edr", "monomer_em.gro",
    "monomer_em.log", "monomer_em.tpr", "packed.gro", "topol.top",
)


def _require(condition, reason):
    if not condition:
        raise SmokeAssetRenderError(reason)


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise SmokeAssetRenderError("canonical_json_invalid:%s" % exc) from exc


def _strict_json(raw, where):
    def no_duplicates(pairs):
        out = {}
        for key, value in pairs:
            _require(key not in out, "%s_duplicate_key:%s" % (where, key))
            out[key] = value
        return out
    try:
        value = json.loads(bytes(raw).decode("utf-8"), object_pairs_hook=no_duplicates,
                           parse_constant=lambda token: (_ for _ in ()).throw(
                               SmokeAssetRenderError("%s_nonfinite:%s" % (where, token))))
    except SmokeAssetRenderError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SmokeAssetRenderError("%s_json_invalid:%s" % (where, exc)) from exc
    _require(isinstance(value, dict), "%s_not_object" % where)
    _require(_canonical_bytes(value) == bytes(raw), "%s_not_exact_canonical_bytes" % where)
    return value


def validate_radii_binding(radii_raw, resolver_raw, coverage_raw):
    """Independently cross-bind the future source-root radii to Stage-2 resolver/receipt bytes.

    This validator is pure and is intended to run both while constructing the
    immutable smoke source package and again before the one-shot claim.  Exact
    M3 byte SHAs are necessary but not treated as a substitute for semantic
    checks: the 43-key domain, uniform 0.210 values, receipt self-digest, zero
    fallbacks and resolver/radii cross-links are recomputed here.  The known M2
    radii/resolver identities are explicitly forbidden.
    """
    radii_raw, resolver_raw, coverage_raw = bytes(radii_raw), bytes(resolver_raw), bytes(coverage_raw)
    radii_sha, resolver_sha, coverage_sha = map(_sha, (radii_raw, resolver_raw, coverage_raw))
    _require(radii_sha != M2_RADII_SHA256_FORBIDDEN, "m2_radii_reused")
    _require(resolver_sha != M2_RESOLVER_SHA256_FORBIDDEN, "m2_resolver_reused")

    domain = {}
    try:
        text = radii_raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeAssetRenderError("m3_radii_not_utf8") from exc
    for line_no, physical in enumerate(text.splitlines(), 1):
        line = physical.split(";", 1)[0].strip()
        if not line:
            continue
        fields = line.split()
        _require(len(fields) == 3, "m3_radii_fields_ne_3:%d" % line_no)
        key = "%s\t%s" % (fields[0], fields[1])
        _require(key not in domain, "m3_radii_duplicate_key:%s" % key)
        try:
            radius = Decimal(fields[2])
        except InvalidOperation as exc:
            raise SmokeAssetRenderError("m3_radii_value_invalid:%s" % key) from exc
        _require(radius == Decimal("0.210"), "m3_radii_value_ne_0.210:%s" % key)
        domain[key] = float(radius)
    _require(len(domain) == M3_DOMAIN_SIZE and "W\tW" in domain,
             "m3_radii_domain_ne_exact43_with_solvent")

    resolver = _strict_json(resolver_raw, "m3_resolver")
    _require(resolver == {key: domain[key] for key in sorted(domain)},
             "m3_resolver_ne_exact_radii_domain")
    coverage = _strict_json(coverage_raw, "m3_coverage")
    expected_keys = {
        "schema", "radii_relpath", "radii_file_sha256", "radius_nm_uniform", "domain_size",
        "resolved", "fallback_hits", "solvent_bead_included", "resolver_digest",
        "coverage_receipt_digest",
    }
    _require(set(coverage) == expected_keys, "m3_coverage_keys_ne_exact")
    _require(coverage["schema"] == "adapted-m3-packing-coverage-receipt-v0.1"
             and coverage["radii_relpath"] == "wp2_vdwradii_exact021_m3_panel38_v0_1.dat"
             and coverage["radii_file_sha256"] == radii_sha
             and coverage["radius_nm_uniform"] == 0.21
             and coverage["domain_size"] == coverage["resolved"] == M3_DOMAIN_SIZE
             and coverage["fallback_hits"] == M3_FALLBACK_HITS
             and coverage["solvent_bead_included"] is True
             and coverage["resolver_digest"] == resolver_sha,
             "m3_coverage_semantics_or_cross_binding_ne")
    unsigned = {key: value for key, value in coverage.items() if key != "coverage_receipt_digest"}
    _require(coverage["coverage_receipt_digest"] == _sha(_canonical_bytes(unsigned))
             == M3_COVERAGE_PAYLOAD_DIGEST, "m3_coverage_payload_digest_ne")
    _require(radii_sha == M3_RADII_SHA256, "m3_radii_sha_ne")
    _require(resolver_sha == M3_RESOLVER_SHA256, "m3_resolver_sha_ne")
    _require(coverage_sha == M3_COVERAGE_FILE_SHA256, "m3_coverage_file_sha_ne")
    return {
        "domain_size": M3_DOMAIN_SIZE, "resolved": M3_DOMAIN_SIZE,
        "fallback_hits": M3_FALLBACK_HITS, "radius_nm_uniform": 0.21,
        "solvent_bead_included": True, "radii_sha256": radii_sha,
        "resolver_sha256": resolver_sha, "coverage_file_sha256": coverage_sha,
        "coverage_payload_digest": M3_COVERAGE_PAYLOAD_DIGEST,
        "m2_resolver_reused": False,
    }


def derive_seed(root_hex, identity, role):
    _require(root_hex == SEED_ROOT_HEX, "seed_root_ne_frozen")
    _require(identity in IDENTITIES, "seed_identity_ne_frozen")
    _require(role in SEED_ROLES, "seed_role_ne_frozen")
    material = "%s\0%s\0%s\0%s" % (SEED_DOMAIN, root_hex, identity, role)
    return 1 + int.from_bytes(hashlib.sha256(material.encode("ascii")).digest()[:8], "big") % SIGNED31_MAX


def render_seed_ledger():
    ledger = {
        identity: {role: derive_seed(SEED_ROOT_HEX, identity, role) for role in SEED_ROLES}
        for identity in IDENTITIES
    }
    validate_seed_ledger(ledger)
    return ledger


def validate_seed_ledger(ledger):
    _require(isinstance(ledger, dict) and set(ledger) == set(IDENTITIES),
             "seed_ledger_identity_set_ne")
    _require(all(isinstance(ledger[identity], dict)
                 and set(ledger[identity]) == set(SEED_ROLES) for identity in IDENTITIES),
             "seed_ledger_role_set_ne")
    expected = {
        identity: {role: derive_seed(SEED_ROOT_HEX, identity, role) for role in SEED_ROLES}
        for identity in IDENTITIES
    }
    _require(ledger == expected, "seed_ledger_ne_recomputed")
    flat = [ledger[identity][role] for identity in IDENTITIES for role in SEED_ROLES]
    _require(len(flat) == len(set(flat)) == 12, "seed_ledger_not_twelve_unique")
    _require(all(type(value) is int and 1 <= value <= SIGNED31_MAX for value in flat),
             "seed_ledger_value_not_positive_signed31")
    return True


_MONOMER_EM = b"""; adapted-M3 smoke shared monomer conditioner (backbone POSRES active)\nintegrator               = steep\ndefine                   = -DPOSRES\nemtol                    = 10.0\nemstep                   = 0.001\nnsteps                   = 30000\nnstlog                   = 100\nnstenergy                = 100\ncutoff-scheme            = Verlet\nnstlist                  = 20\npbc                      = xyz\nverlet-buffer-tolerance  = 0.005\ncoulombtype              = reaction-field\nrcoulomb                 = 1.1\nepsilon_r                = 15\nepsilon_rf               = 0\nvdwtype                  = cutoff\nvdw-modifier             = Potential-shift-verlet\nrvdw                     = 1.1\nconstraints              = none\nlincs-order              = 6\nlincs-iter               = 1\n"""

_FULL_EM = b"""; adapted-M3 smoke shared full-system energy minimization\nintegrator               = steep\nemtol                    = 10.0\nemstep                   = 0.001\nnsteps                   = 30000\nnstlog                   = 100\nnstenergy                = 100\ncutoff-scheme            = Verlet\nnstlist                  = 20\npbc                      = xyz\nverlet-buffer-tolerance  = 0.005\ncoulombtype              = reaction-field\nrcoulomb                 = 1.1\nepsilon_r                = 15\nepsilon_rf               = 0\nvdwtype                  = cutoff\nvdw-modifier             = Potential-shift-verlet\nrvdw                     = 1.1\nconstraints              = none\nlincs-order              = 8\nlincs-iter               = 2\n"""

_NVT_TEMPLATE = """; adapted-M3 smoke {identity} NVT (identity-specific preregistered seeds)\ndefine                   = -DPOSRES\nintegrator               = md\ndt                       = 0.01\nnsteps                   = 50000\ntinit                    = 0\nnstxout-compressed       = 5000\nnstlog                   = 5000\nnstenergy                = 1000\ncutoff-scheme            = Verlet\nnstlist                  = 20\npbc                      = xyz\nverlet-buffer-tolerance  = 0.005\ncoulombtype              = reaction-field\nrcoulomb                 = 1.1\nepsilon_r                = 15\nepsilon_rf               = 0\nvdwtype                  = cutoff\nvdw-modifier             = Potential-shift-verlet\nrvdw                     = 1.1\ntcoupl                   = v-rescale\ntc-grps                  = Solute Solvent\ntau-t                    = 1.0 1.0\nref-t                    = 303 303\npcoupl                   = no\ngen-vel                  = yes\ngen-temp                 = 303\ngen-seed                 = {velocity}\nld-seed                  = {nvt_ld}\nconstraints              = none\nconstraint-algorithm     = Lincs\ncomm-mode                = linear\nnstcomm                  = 100\n"""

_NPT_TEMPLATE = """; adapted-M3 smoke {identity} NPT (identity-specific preregistered seed)\ndefine                   = -DPOSRES\nrefcoord-scaling         = all\nintegrator               = md\ndt                       = 0.02\nnsteps                   = 50000\ntinit                    = 0\nnstxout-compressed       = 5000\nnstlog                   = 5000\nnstenergy                = 1000\ncutoff-scheme            = Verlet\nnstlist                  = 20\npbc                      = xyz\nverlet-buffer-tolerance  = 0.005\ncoulombtype              = reaction-field\nrcoulomb                 = 1.1\nepsilon_r                = 15\nepsilon_rf               = 0\nvdwtype                  = cutoff\nvdw-modifier             = Potential-shift-verlet\nrvdw                     = 1.1\ntcoupl                   = v-rescale\ntc-grps                  = Solute Solvent\ntau-t                    = 1.0 1.0\nref-t                    = 303 303\npcoupl                   = c-rescale\npcoupltype               = isotropic\ntau-p                    = 4.0\ncompressibility          = 3e-4\nref-p                    = 1.0\ngen-vel                  = no\nld-seed                  = {npt_ld}\ncontinuation             = yes\nconstraints              = none\nconstraint-algorithm     = Lincs\ncomm-mode                = linear\nnstcomm                  = 100\n"""

_PRODUCTION_TEMPLATE = """; adapted-M3 technical smoke {identity}: exactly 10 ns, 20 ps XTC and EDR\nintegrator               = md\ndt                       = 0.02\nnsteps                   = 500000\ntinit                    = 0\nnstxout-compressed       = 1000\nnstlog                   = 5000\nnstenergy                = 1000\ncutoff-scheme            = Verlet\nnstlist                  = 20\npbc                      = xyz\nverlet-buffer-tolerance  = 0.005\ncoulombtype              = reaction-field\nrcoulomb                 = 1.1\nepsilon_r                = 15\nepsilon_rf               = 0\nvdwtype                  = cutoff\nvdw-modifier             = Potential-shift-verlet\nrvdw                     = 1.1\ntcoupl                   = v-rescale\ntc-grps                  = Solute Solvent\ntau-t                    = 1.0 1.0\nref-t                    = 303 303\npcoupl                   = c-rescale\npcoupltype               = isotropic\ntau-p                    = 8.0\ncompressibility          = 3e-4\nref-p                    = 1.0\ngen-vel                  = no\nld-seed                  = {production_ld}\ncontinuation             = yes\nconstraints              = none\nconstraint-algorithm     = Lincs\ncomm-mode                = linear\nnstcomm                  = 100\n"""


def _parse_mdp(raw):
    try:
        text = bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeAssetRenderError("mdp_not_utf8") from exc
    values = {}
    for physical in text.splitlines():
        line = physical.split(";", 1)[0].strip()
        if not line:
            continue
        _require("=" in line, "mdp_line_without_equals")
        key, value = (part.strip().lower() for part in line.split("=", 1))
        _require(key and value and key not in values, "mdp_duplicate_or_empty_key:%s" % key)
        values[key] = value
    return values


def render_mdp(identity, role, seed_ledger=None):
    _require(identity in IDENTITIES, "mdp_identity_ne_frozen")
    if seed_ledger is None:
        seed_ledger = render_seed_ledger()
    validate_seed_ledger(seed_ledger)
    if role == "monomer_em":
        raw = _MONOMER_EM
    elif role == "full_em":
        raw = _FULL_EM
    elif role == "nvt":
        raw = _NVT_TEMPLATE.format(identity=identity, **seed_ledger[identity]).encode("ascii")
    elif role == "npt":
        raw = _NPT_TEMPLATE.format(identity=identity, **seed_ledger[identity]).encode("ascii")
    elif role == "production_10ns":
        raw = _PRODUCTION_TEMPLATE.format(identity=identity, **seed_ledger[identity]).encode("ascii")
    else:
        raise SmokeAssetRenderError("mdp_role_ne_frozen:%r" % (role,))
    validate_mdp(identity, role, raw, seed_ledger)
    return raw


def validate_mdp(identity, role, raw, seed_ledger=None):
    _require(identity in IDENTITIES, "validate_mdp_identity_ne_frozen")
    if seed_ledger is None:
        seed_ledger = render_seed_ledger()
    validate_seed_ledger(seed_ledger)
    values = _parse_mdp(raw)
    common = {
        "cutoff-scheme": "verlet", "coulombtype": "reaction-field", "rcoulomb": "1.1",
        "epsilon_r": "15", "epsilon_rf": "0", "vdwtype": "cutoff",
        "vdw-modifier": "potential-shift-verlet", "rvdw": "1.1", "constraints": "none",
    }
    _require(all(values.get(key) == value for key, value in common.items()),
             "mdp_common_semantics_ne:%s:%s" % (identity, role))
    if role in ("monomer_em", "full_em"):
        lincs = ("6", "1") if role == "monomer_em" else ("8", "2")
        _require(values.get("integrator") == "steep" and values.get("emtol") == "10.0"
                 and values.get("emstep") == "0.001" and values.get("nsteps") == "30000"
                 and values.get("lincs-order") == lincs[0]
                 and values.get("lincs-iter") == lincs[1],
                 "em_semantics_ne:%s" % role)
        _require((values.get("define") == "-dposres") == (role == "monomer_em"),
                 "em_posres_scope_ne:%s" % role)
    elif role == "nvt":
        seeds = seed_ledger[identity]
        _require(values.get("integrator") == "md" and values.get("dt") == "0.01"
                 and values.get("nsteps") == "50000" and values.get("define") == "-dposres"
                 and values.get("ref-t") == "303 303" and values.get("pcoupl") == "no"
                 and values.get("gen-vel") == "yes" and values.get("gen-temp") == "303"
                 and values.get("gen-seed") == str(seeds["velocity"])
                 and values.get("ld-seed") == str(seeds["nvt_ld"]),
                 "nvt_seed_or_protocol_ne:%s" % identity)
    elif role == "npt":
        seeds = seed_ledger[identity]
        _require(values.get("integrator") == "md" and values.get("dt") == "0.02"
                 and values.get("nsteps") == "50000" and values.get("define") == "-dposres"
                 and values.get("ref-t") == "303 303" and values.get("ref-p") == "1.0"
                 and values.get("pcoupl") == "c-rescale" and values.get("gen-vel") == "no"
                 and values.get("ld-seed") == str(seeds["npt_ld"]),
                 "npt_seed_or_protocol_ne:%s" % identity)
    elif role == "production_10ns":
        seeds = seed_ledger[identity]
        _require(values.get("integrator") == "md" and values.get("ref-t") == "303 303"
                 and values.get("ref-p") == "1.0" and values.get("pcoupl") == "c-rescale"
                 and values.get("gen-vel") == "no"
                 and values.get("ld-seed") == str(seeds["production_ld"])
                 and "define" not in values, "production_seed_or_protocol_ne:%s" % identity)
        try:
            dt = Decimal(values["dt"])
            nsteps = int(values["nsteps"])
            xtc = int(values["nstxout-compressed"])
            edr = int(values["nstenergy"])
        except (KeyError, ValueError, InvalidOperation) as exc:
            raise SmokeAssetRenderError("production_time_fields_invalid:%s" % identity) from exc
        _require(dt * nsteps == Decimal("10000"), "production_duration_ne_10ns:%s" % identity)
        _require(dt * xtc == Decimal("20") and dt * edr == Decimal("20"),
                 "production_xtc_or_edr_cadence_ne_20ps:%s" % identity)
    else:
        raise SmokeAssetRenderError("validate_mdp_role_ne_frozen:%r" % (role,))
    return values


_PACKING_ENTRY_TEXT = r'''#!/bin/bash
set -euo pipefail
umask 077

die() { printf '%s\n' "M3_SMOKE_PACK_STOP:$1" >&2; exit 1; }
need() { [[ -n "${!1:-}" ]] || die "missing_env:$1"; }
sha_file() { /usr/bin/sha256sum -- "$1" | { read -r value _; printf '%s' "$value"; }; }
check_file() {
    local path="$1" expected="$2" role="$3"
    [[ -f "$path" && ! -L "$path" ]] || die "source_not_regular:$role"
    [[ "$(sha_file "$path")" == "$expected" ]] || die "source_sha_ne:$role"
}

[[ "$#" -eq 2 && "$1" == "--sequence" ]] || die "usage"
SEQ="$2"
case "$SEQ" in
    GGG)
        EXPECTED_CG_SHA="cf61d194999e74ec2b494eb97b4da1e81c3155e4b1a2c06b985d0758a0857da9"
        EXPECTED_ITP_SHA="81d525d2ac9a1ed5b1ee58db45ee3aa3adb6770010439be72a473639484a614c"
        INSERT_SEED="392160507"
        GENION_SEED="2026421583"
        MONOMER_PINOFFSET="0"
        ;;
    DWW)
        EXPECTED_CG_SHA="db2910454689791a1ba0e0319b983810c7649fe86fa0942ea3a32bf097d1e11d"
        EXPECTED_ITP_SHA="fca180949625d47c9d03189f1ed018dffa356a04fa144957d04fc7374827fc57"
        INSERT_SEED="1239371010"
        GENION_SEED="1953916910"
        MONOMER_PINOFFSET="16"
        ;;
    *) die "identity_ne_GGG_or_DWW" ;;
esac

need WP2_M3_SMOKE_CWD
need WP2_M3_CG_MONO
need WP2_M3_NATIVE_ITP
need WP2_M3_MARTINI_FF
need WP2_M3_IONS_ITP
need WP2_M3_SOLVENTS_ITP
need WP2_M3_WATER_GRO
need WP2_M3_VDWRADII
need WP2_M3_RESOLVER
need WP2_M3_COVERAGE_RECEIPT
need WP2_M3_MONOMER_EM_MDP
need WP2_M3_FULL_EM_MDP

[[ "$PWD" == "$WP2_M3_SMOKE_CWD" && "$(pwd -P)" == "$PWD" ]] || die "cwd_ne_bound_physical"
case "$PWD" in */"${SEQ}_smoke") ;; *) die "cwd_ne_identity_smoke_root" ;; esac
shopt -s nullglob dotglob
entries=(*)
[[ "${#entries[@]}" -eq 0 ]] || die "cwd_not_fresh_empty"
shopt -u nullglob dotglob

GMX="<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/bin.AVX2_256/gmx"
check_file "$GMX" "41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580" gmx_cuda
check_file "$WP2_M3_CG_MONO" "$EXPECTED_CG_SHA" stage2_cg_mono
check_file "$WP2_M3_NATIVE_ITP" "$EXPECTED_ITP_SHA" stage2_native_itp
check_file "$WP2_M3_MARTINI_FF" "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894" martini3_ff
check_file "$WP2_M3_IONS_ITP" "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f" martini3_ions
check_file "$WP2_M3_SOLVENTS_ITP" "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e" martini3_solvents
check_file "$WP2_M3_WATER_GRO" "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24" martini3_water
check_file "$WP2_M3_VDWRADII" "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7" m3_exact43_radii
check_file "$WP2_M3_RESOLVER" "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec" m3_exact43_resolver
check_file "$WP2_M3_COVERAGE_RECEIPT" "c4ffcc8ad9a24c2542124543957e0ae7b33410689d00ab3fba583b72eeacd048" m3_fallback0_receipt
check_file "$WP2_M3_MONOMER_EM_MDP" "__MONOMER_EM_SHA256__" monomer_em_mdp
check_file "$WP2_M3_FULL_EM_MDP" "__FULL_EM_SHA256__" full_em_mdp

export GMX_MAXBACKUP=-1
/bin/cp -- "$WP2_M3_CG_MONO" raw_cg_mono.pdb
/bin/cp -- "$WP2_M3_NATIVE_ITP" PEP_0.itp
/bin/cp -- "$WP2_M3_MARTINI_FF" martini_v3.0.0.itp
/bin/cp -- "$WP2_M3_IONS_ITP" martini_v3.0.0_ions_v1.itp
/bin/cp -- "$WP2_M3_SOLVENTS_ITP" martini_v3.0.0_solvents_v1.itp
/bin/cp -- "$WP2_M3_VDWRADII" vdwradii.dat

/bin/cat > monomer.top <<'EOF_MONOMER_TOP'
#include "martini_v3.0.0.itp"
#include "PEP_0.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "martini_v3.0.0_ions_v1.itp"

[ system ]
adapted-M3 technical smoke monomer

[ molecules ]
PEP_0 1
EOF_MONOMER_TOP

"$GMX" editconf -f raw_cg_mono.pdb -o monomer_boxed.gro -box 20.0 20.0 20.0 -c
"$GMX" grompp -f "$WP2_M3_MONOMER_EM_MDP" -c monomer_boxed.gro -r monomer_boxed.gro \
    -p monomer.top -po monomer_em_mdout.mdp -o monomer_em.tpr
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 "$GMX" mdrun -deffnm monomer_em -s monomer_em.tpr \
    -nb cpu -reprod -ntmpi 1 -ntomp 1 -pin on -pinoffset "$MONOMER_PINOFFSET" -pinstride 1 \
    > monomer_em.stdout.stderr 2>&1
for artifact in monomer_em.edr monomer_em.tpr monomer_em.gro monomer_em.log; do
    [[ -s "$artifact" && ! -L "$artifact" ]] || die "monomer_em_artifact_missing:$artifact"
done

"$GMX" insert-molecules -ci monomer_em.gro -nmol 1200 -box 20.0 20.0 20.0 \
    -seed "$INSERT_SEED" -scale 1.0 -radius 0.21 -o inserted.gro > insert.log 2>&1
insert_text="$(<insert.log)"
[[ "$insert_text" =~ Added[[:space:]]+([0-9]+)[[:space:]]+molecules ]] \
    || die "insert_count_unparseable"
[[ "${BASH_REMATCH[1]}" == "1200" ]] || die "insert_count_ne_1200:${BASH_REMATCH[1]}"

/bin/cat > topol.top <<'EOF_FULL_TOP'
#include "martini_v3.0.0.itp"
#include "PEP_0.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "martini_v3.0.0_ions_v1.itp"

[ system ]
adapted-M3 technical smoke: 1200 peptides, 20 nm, 0.15 M

[ molecules ]
PEP_0 1200
EOF_FULL_TOP

"$GMX" solvate -cp inserted.gro -cs "$WP2_M3_WATER_GRO" -scale 1.0 -radius 0.21 \
    -o solv.gro -p topol.top
"$GMX" grompp -f "$WP2_M3_FULL_EM_MDP" -c solv.gro -p topol.top \
    -po ions_mdout.mdp -o ions.tpr
printf 'W\n' | "$GMX" genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL \
    -neutral -conc 0.15 -seed "$GENION_SEED"
"$GMX" select -s ions.tpr -f ions.gro -on index.ndx -select \
    '"Solute" not resname W NA CL; "Solvent" resname W NA CL' </dev/null
/bin/cp -- ions.gro packed.gro

for artifact in packed.gro ions.gro topol.top index.ndx; do
    [[ -s "$artifact" && ! -L "$artifact" ]] || die "packing_artifact_missing:$artifact"
done
printf '%s\n' "M3_SMOKE_PACK_PASS:$SEQ:insert_seed=$INSERT_SEED:genion_seed=$GENION_SEED:radii_sha=a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7:resolver_sha=c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec:coverage_digest=0075685de423486c15b8528cfb8691dd82f3a1fbc557ce5e47164d12fd133a05:domain=43:fallback=0:m2_resolver_reused=false"
'''


def render_packing_entry():
    """Render the sole generic packing executable, including shared-MDP byte anchors."""
    text = _PACKING_ENTRY_TEXT.replace("__MONOMER_EM_SHA256__", _sha(_MONOMER_EM))
    text = text.replace("__FULL_EM_SHA256__", _sha(_FULL_EM))
    raw = text.encode("utf-8")
    validate_packing_entry(raw)
    return raw


def validate_packing_entry(raw):
    try:
        text = bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeAssetRenderError("packing_entry_not_utf8") from exc
    _require(text.startswith("#!/bin/bash\nset -euo pipefail\n"), "packing_entry_not_strict_bash")
    _require("build_peptide" not in text and "martinize" not in text,
             "packing_entry_rebuilds_stage2_identity")
    _require(text.count("insert-molecules") == 1 and text.count(" solvate ") == 1
             and text.count(" genion ") == 1, "packing_command_count_ne_exact")
    _require("-nmol 1200 -box 20.0 20.0 20.0" in text
             and "-scale 1.0 -radius 0.21" in text
             and "-neutral -conc 0.15" in text, "packing_fixed_protocol_missing")
    _require("-pname NA -nname CL" in text, "packing_m3_ion_names_missing")
    _require(text.count('"$GMX"') >= 8 and "gmx " not in re.sub(r'"\$GMX"', "", text),
             "packing_unbound_gmx_call")
    _require(GMX_REALPATH in text and GMX_SHA256 in text, "packing_cuda_binary_not_pinned")
    _require(M3_RADII_SHA256 in text and M3_RESOLVER_SHA256 in text
             and M3_COVERAGE_FILE_SHA256 in text, "packing_exact43_not_pinned")
    _require("domain=43:fallback=0:m2_resolver_reused=false" in text
             and M3_COVERAGE_PAYLOAD_DIGEST in text, "packing_exact43_evidence_missing")
    _require(M2_RADII_SHA256_FORBIDDEN not in text and M2_RESOLVER_SHA256_FORBIDDEN not in text,
             "packing_contains_m2_asset_identity")
    _require(FF_SHA256 in text and IONS_SHA256 in text and SOLVENTS_SHA256 in text
             and WATER_SHA256 in text, "packing_m3_forcefield_not_pinned")
    ledger = render_seed_ledger()
    for identity in IDENTITIES:
        _require(str(ledger[identity]["insert"]) in text
                 and str(ledger[identity]["genion"]) in text,
                 "packing_seed_not_frozen:%s" % identity)
    _require(text.count('MONOMER_PINOFFSET="0"') == 1
             and text.count('MONOMER_PINOFFSET="16"') == 1
             and text.count('-pinoffset "$MONOMER_PINOFFSET"') == 1,
             "packing_monomer_lane_pin_ne_frozen")
    _require(text.count("/bin/cat >") == 2 and "\ncat >" not in text,
             "packing_cat_executable_not_direct_bound")
    for token in ("monomer_em.edr", "monomer_em.tpr", "monomer_em.gro", "monomer_em.log"):
        _require(text.count(token) >= 1, "monomer_em_four_role_missing:%s" % token)
    _require("cwd_not_fresh_empty" in text and '*/"${SEQ}_smoke"' in text,
             "packing_fresh_identity_cwd_gate_missing")
    _require("PEP_0 1200" in text and "martini_v3.0.0.itp" in text
             and "martini_v3.0.0_solvents_v1.itp" in text
             and "martini_v3.0.0_ions_v1.itp" in text,
             "packing_m3_topology_includes_missing")
    _require(" -maxwarn " not in text and "--maxwarn" not in text, "packing_maxwarn_forbidden")
    _require(all(text.count("need " + key) == 1 for key in PACKING_ENV_KEYS),
             "packing_required_env_roster_ne_exact")
    _require(all(name in text for name in PACKING_EXPECTED_OUTPUTS),
             "packing_expected_output_role_missing")
    return True


def render_asset_files(seed_ledger=None):
    """Return the exact one-entry + eight-MDP physical package inventory."""
    if seed_ledger is None:
        seed_ledger = render_seed_ledger()
    validate_seed_ledger(seed_ledger)
    files = {
        PACKING_ENTRY_RELPATH: render_packing_entry(),
        SHARED_MDP_RELPATHS["monomer_em"]: render_mdp("GGG", "monomer_em", seed_ledger),
        SHARED_MDP_RELPATHS["full_em"]: render_mdp("GGG", "full_em", seed_ledger),
    }
    for identity in IDENTITIES:
        for role in ("nvt", "npt", "production_10ns"):
            files[IDENTITY_MDP_RELPATHS[identity][role]] = render_mdp(
                identity, role, seed_ledger
            )
    _require(len(files) == 9, "asset_file_count_ne_entry_plus_eight_mdps")
    validate_asset_files(files, seed_ledger)
    return files


def mdp_relpaths_for_identity(identity):
    """Return the runner's exact two-shared-plus-three-specific MDP closure."""
    _require(identity in IDENTITIES, "mdp_closure_identity_ne_frozen")
    return (
        SHARED_MDP_RELPATHS["monomer_em"], SHARED_MDP_RELPATHS["full_em"],
        IDENTITY_MDP_RELPATHS[identity]["nvt"],
        IDENTITY_MDP_RELPATHS[identity]["npt"],
        IDENTITY_MDP_RELPATHS[identity]["production_10ns"],
    )


def validate_asset_files(files, seed_ledger=None):
    if seed_ledger is None:
        seed_ledger = render_seed_ledger()
    validate_seed_ledger(seed_ledger)
    _require(isinstance(files, dict), "asset_files_not_map")
    # Avoid recursive validation by comparing directly against independently rendered roles.
    relpaths = [PACKING_ENTRY_RELPATH, *SHARED_MDP_RELPATHS.values()]
    relpaths.extend(IDENTITY_MDP_RELPATHS[i][r] for i in IDENTITIES
                    for r in ("nvt", "npt", "production_10ns"))
    _require(set(files) == set(relpaths), "asset_file_roster_ne")
    _require(files[PACKING_ENTRY_RELPATH] == render_packing_entry(), "packing_entry_bytes_ne_renderer")
    _require(files[SHARED_MDP_RELPATHS["monomer_em"]] == render_mdp("GGG", "monomer_em", seed_ledger),
             "shared_monomer_em_bytes_ne")
    _require(files[SHARED_MDP_RELPATHS["full_em"]] == render_mdp("DWW", "full_em", seed_ledger),
             "shared_full_em_bytes_ne")
    for identity in IDENTITIES:
        for role in ("nvt", "npt", "production_10ns"):
            relpath = IDENTITY_MDP_RELPATHS[identity][role]
            _require(files[relpath] == render_mdp(identity, role, seed_ledger),
                     "identity_mdp_bytes_ne:%s:%s" % (identity, role))
    return True


def asset_manifest(seed_ledger=None):
    files = render_asset_files(seed_ledger)
    return {
        relpath: {"size": len(raw), "sha256": _sha(raw)}
        for relpath, raw in files.items()
    }


def runtime_dependency_spec():
    """Deterministic hints for the later recursive physical-closure builder.

    This is not an assertion that the dependencies exist: cluster capture must
    resolve and hash the exact Bash/coreutils/CUDA-GROMACS runtime itself.
    """
    return {
        "direct_executables": [
            "/bin/bash", "/bin/cat", "/bin/cp", "/usr/bin/sha256sum", GMX_REALPATH,
        ],
        "gromacs_subcommands": ["editconf", "grompp", "mdrun", "insert-molecules",
                                "solvate", "genion", "select"],
        "shell_builtins": ["printf", "pwd", "read", "shopt"],
        "dynamic_runtime_authority": "M3_M2_CUDA_GROMACS_READ_ONLY_ENVIRONMENT_AUDIT_v0.1.json",
        "packing_env_keys": list(PACKING_ENV_KEYS),
        "packing_expected_outputs": list(PACKING_EXPECTED_OUTPUTS),
        "m3_radii_domain_size": M3_DOMAIN_SIZE,
        "m3_radii_fallback_hits": M3_FALLBACK_HITS,
        "m3_coverage_payload_digest": M3_COVERAGE_PAYLOAD_DIGEST,
        "packing_authorities": {
            "m3_radii": {
                "package_relpath": "packing/wp2_vdwradii_exact021_m3_panel38_v0_1.dat",
                "sha256": M3_RADII_SHA256,
                "source": "future_immutable_smoke_source_root",
            },
            "stage2_resolver": {
                "path": ("<node>/m3_exact38_stage2_v0_4/native_itp/resolver/"
                         "m3_packing_resolver.json"),
                "size": 669, "sha256": M3_RESOLVER_SHA256,
            },
            "stage2_coverage_receipt": {
                "path": ("<node>/m3_exact38_stage2_v0_4/native_itp/resolver/"
                         "packing_coverage_receipt.json"),
                "size": 481, "sha256": M3_COVERAGE_FILE_SHA256,
                "payload_digest": M3_COVERAGE_PAYLOAD_DIGEST,
            },
            "m2_radii_sha256_forbidden": M2_RADII_SHA256_FORBIDDEN,
            "m2_resolver_sha256_forbidden": M2_RESOLVER_SHA256_FORBIDDEN,
            "m2_resolver_reused": False,
        },
    }


if len(render_seed_ledger()) != 2:
    raise SmokeAssetRenderError("static_seed_ledger_invalid")
