#!/usr/bin/env python3
"""Bound Martini 2.1 bead-mass map for the fixed panel38 topology.

The masses in ``[ atomtypes ]`` are *defaults*, not universally the resolved
per-particle masses: an optional mass in a molecule ``[ atoms ]`` row can
override them.  The panel38 topology audit found no such overrides, so the
bound defaults below equal the final TPR masses for this panel.  Callers must
acknowledge that audit explicitly when requesting ``resolved_mass_amu``.

These are Martini model/dynamical masses, not atomistic physical masses.
"""

from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path
from types import MappingProxyType
from typing import Iterable, Mapping


class Martini21MassMapError(ValueError):
    """Raised when force-field provenance or a mass mapping is invalid."""


BOUND_FORCEFIELD_PATH = (
    Path(__file__).resolve().parents[3] / "scripts" / "martini_v2.1.itp"
)
BOUND_FORCEFIELD_SHA256 = (
    "b3528ace6f92ad619d7dae5c11990a88a449c3a39b75649c415c1f69821952c7"
)

# These are all and only the Martini types observed in the fixed panel38
# peptide templates.  Use exact names; do not infer mass from an ``S`` prefix.
PANEL_TYPE_TO_MASS_AMU = MappingProxyType(
    {
        "AC1": 72.0,
        "AC2": 72.0,
        "C3": 72.0,
        "C5": 72.0,
        "N0": 72.0,
        "Nda": 72.0,
        "P1": 72.0,
        "P4": 72.0,
        "Qa": 72.0,
        "Qd": 72.0,
        "SC4": 45.0,
        "SP1": 45.0,
    }
)

MASS_SEMANTICS = (
    "Martini [atomtypes] masses are defaults. They equal resolved per-particle "
    "masses only after excluding molecule [atoms] mass overrides; values are "
    "model-defined dynamical masses, not atomistic physical masses."
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validated_mass(type_name: str, value: object) -> float:
    try:
        mass = float(value)
    except (TypeError, ValueError) as exc:
        raise Martini21MassMapError(
            f"invalid_mass_for_type:{type_name}:{value!r}"
        ) from exc
    if not math.isfinite(mass) or mass <= 0.0:
        raise Martini21MassMapError(
            f"mass_must_be_finite_positive:{type_name}:{mass!r}"
        )
    return mass


def parse_atomtype_masses(
    forcefield_path: str | Path,
    *,
    expected_sha256: str | None = None,
) -> dict[str, float]:
    """Parse exact ``name -> default mass`` values from ``[ atomtypes ]``.

    This function deliberately does not call the result "resolved": it cannot
    inspect molecule-level ``[ atoms ]`` overrides.
    """

    path = Path(forcefield_path)
    if not path.is_file():
        raise Martini21MassMapError(f"forcefield_not_found:{path}")
    actual_sha256 = _sha256(path)
    if expected_sha256 is not None and actual_sha256 != expected_sha256:
        raise Martini21MassMapError(
            "forcefield_sha256_mismatch:"
            f"expected={expected_sha256}:actual={actual_sha256}"
        )

    section: str | None = None
    masses: dict[str, float] = {}
    for line_number, raw_line in enumerate(
        path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        content = raw_line.split(";", 1)[0].strip()
        if not content:
            continue
        header = re.fullmatch(r"\[\s*([^\]]+?)\s*\]", content)
        if header:
            section = header.group(1).strip().lower()
            continue
        if section != "atomtypes":
            continue

        fields = content.split()
        if len(fields) < 2:
            raise Martini21MassMapError(
                f"atomtype_row_too_short:{path}:{line_number}"
            )
        type_name = fields[0]
        mass = _validated_mass(type_name, fields[1])
        if type_name in masses:
            raise Martini21MassMapError(
                f"duplicate_atomtype:{type_name}:{path}:{line_number}"
            )
        masses[type_name] = mass

    if not masses:
        raise Martini21MassMapError(f"atomtypes_section_empty:{path}")
    return masses


def load_bound_panel_mass_map(
    forcefield_path: str | Path = BOUND_FORCEFIELD_PATH,
) -> dict[str, float]:
    """Load the SHA-bound force field and verify the fixed panel mass map."""

    parsed = parse_atomtype_masses(
        forcefield_path, expected_sha256=BOUND_FORCEFIELD_SHA256
    )
    missing = sorted(set(PANEL_TYPE_TO_MASS_AMU).difference(parsed))
    if missing:
        raise Martini21MassMapError(
            f"panel_types_missing_from_forcefield:{','.join(missing)}"
        )
    observed = {
        type_name: parsed[type_name] for type_name in PANEL_TYPE_TO_MASS_AMU
    }
    if observed != dict(PANEL_TYPE_TO_MASS_AMU):
        raise Martini21MassMapError(
            f"bound_panel_mass_map_mismatch:{observed!r}"
        )
    return observed


def map_registry_types_to_resolved_mass_amu(
    martini_types: Iterable[str],
    *,
    type_to_mass_amu: Mapping[str, object] = PANEL_TYPE_TO_MASS_AMU,
    no_particle_mass_overrides: bool,
) -> tuple[float, ...]:
    """Map ordered registry types to ordered final model masses.

    The function is pure: it performs no file access and preserves input
    order.  ``no_particle_mass_overrides=True`` is mandatory because atomtype
    defaults are not generally final per-particle masses.
    """

    if no_particle_mass_overrides is not True:
        raise Martini21MassMapError(
            "resolved_mass_requires_verified_absence_of_atoms_overrides"
        )

    validated: dict[str, float] = {}
    for raw_name, raw_mass in type_to_mass_amu.items():
        if not isinstance(raw_name, str) or not raw_name:
            raise Martini21MassMapError(
                f"invalid_type_name_in_mass_map:{raw_name!r}"
            )
        validated[raw_name] = _validated_mass(raw_name, raw_mass)

    resolved: list[float] = []
    for index, raw_name in enumerate(martini_types):
        if not isinstance(raw_name, str) or not raw_name:
            raise Martini21MassMapError(
                f"invalid_registry_martini_type:index={index}:value={raw_name!r}"
            )
        if raw_name not in validated:
            raise Martini21MassMapError(
                f"unknown_registry_martini_type:index={index}:type={raw_name}"
            )
        resolved.append(validated[raw_name])
    return tuple(resolved)


def bound_forcefield_provenance() -> dict[str, object]:
    """Return self-contained provenance after validating the bound file."""

    masses = load_bound_panel_mass_map()
    return {
        "forcefield_path": str(BOUND_FORCEFIELD_PATH),
        "forcefield_sha256": BOUND_FORCEFIELD_SHA256,
        "mass_source": "atomtype_default_after_no_atoms_override_audit",
        "panel_type_to_mass_amu": masses,
        "semantics": MASS_SEMANTICS,
    }

