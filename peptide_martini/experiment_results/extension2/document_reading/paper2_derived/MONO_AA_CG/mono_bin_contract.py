#!/usr/bin/env python3
"""Canonical bin encoder for the mono-peptide AA/CG distribution protocol.

This is a pure numerical adapter.  It performs no trajectory decoding, IAT
estimation, molecular dynamics, filesystem access, or scientific decision.
Every output column is one complete readout consumed by
``mono_distribution_statistics``.  In particular, a two-dimensional readout
is flattened into one categorical column; passing its two marginal axes as
two columns is not a joint distribution.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import dataclass
from decimal import Decimal
from typing import NamedTuple


SCHEMA = "mono-aa-cg-bin-contract-v0.1"
PRIMARY = "primary"
SENSITIVITY = "sensitivity"
GRID_NAMES = (PRIMARY, SENSITIVITY)

COLUMN_NAMES = (
    "d",
    "phi_a",
    "phi_b",
    "theta_bbb",
    "d_phi_a",
    "d_phi_b",
    "phi_a_phi_b",
)


class MonoBinContractError(ValueError):
    """Raised when raw numerical values violate the frozen bin interface."""


def _finite_float(value: object, name: str) -> float:
    if isinstance(value, bool):
        raise MonoBinContractError(f"{name}_must_be_finite_numeric")
    try:
        output = float(value)
    except (TypeError, ValueError) as exc:
        raise MonoBinContractError(f"{name}_must_be_finite_numeric") from exc
    if not math.isfinite(output):
        raise MonoBinContractError(f"{name}_must_be_finite_numeric")
    return output


@dataclass(frozen=True)
class LinearAxis:
    name: str
    origin: float
    width: float
    n_regular: int

    @property
    def upper(self) -> float:
        return self.origin + self.width * self.n_regular

    @property
    def n_bins(self) -> int:
        return self.n_regular + 2

    def encode(self, value: object, *, name: str) -> int:
        numeric = _finite_float(value, name)
        numeric_decimal = Decimal(str(numeric))
        origin_decimal = Decimal(str(self.origin))
        width_decimal = Decimal(str(self.width))
        upper_decimal = origin_decimal + width_decimal * self.n_regular
        if numeric_decimal < origin_decimal:
            return 0
        if numeric_decimal > upper_decimal:
            return self.n_regular + 1
        # Regular bins are left-closed/right-open, except that the final upper
        # endpoint belongs to the last regular bin.
        if numeric_decimal == upper_decimal:
            return self.n_regular
        regular = int((numeric_decimal - origin_decimal) // width_decimal)
        if not 0 <= regular < self.n_regular:
            raise MonoBinContractError(f"{name}_linear_bin_internal_error")
        return int(regular) + 1


@dataclass(frozen=True)
class PeriodicAxis:
    name: str
    origin: float
    width: float
    n_regular: int

    @property
    def period(self) -> float:
        return self.width * self.n_regular

    @property
    def n_bins(self) -> int:
        return self.n_regular

    def encode(self, value: object, *, name: str) -> int:
        numeric = _finite_float(value, name)
        numeric_decimal = Decimal(str(numeric))
        origin_decimal = Decimal(str(self.origin))
        width_decimal = Decimal(str(self.width))
        period_decimal = width_decimal * self.n_regular
        relative = (numeric_decimal - origin_decimal) % period_decimal
        if relative < 0:
            relative += period_decimal
        regular = int(relative // width_decimal)
        if not 0 <= regular < self.n_regular:
            raise MonoBinContractError(f"{name}_periodic_bin_internal_error")
        return int(regular)


class AxisMetadata(NamedTuple):
    name: str
    kind: str
    origin: float
    width: float
    n_regular: int
    n_bins: int
    upper_or_period: float
    underflow_overflow: bool


class ColumnMetadata(NamedTuple):
    name: str
    source_axes: tuple[str, ...]
    encoding: str
    n_bins: int


class BinContractMetadata(NamedTuple):
    schema: str
    grid: str
    axes: tuple[AxisMetadata, ...]
    columns: tuple[ColumnMetadata, ...]


class EncodedSevenReadouts(NamedTuple):
    schema: str
    grid: str
    columns: tuple[str, ...]
    n_bins: tuple[int, ...]
    column_metadata: tuple[ColumnMetadata, ...]
    rows: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class GridContract:
    name: str
    d_1d: LinearAxis
    d_joint: LinearAxis
    phi: PeriodicAxis
    theta: LinearAxis


PRIMARY_CONTRACT = GridContract(
    name=PRIMARY,
    d_1d=LinearAxis("d_1d_nm", 0.0, 0.05, 40),
    d_joint=LinearAxis("d_joint_nm", 0.0, 0.10, 20),
    phi=PeriodicAxis("phi_deg", -180.0, 30.0, 12),
    theta=LinearAxis("theta_bbb_deg", 0.0, 10.0, 18),
)

SENSITIVITY_CONTRACT = GridContract(
    name=SENSITIVITY,
    # Widths are doubled and origins are shifted by half the corresponding
    # PRIMARY width: 0.025, 0.05, 15 degrees, and 5 degrees respectively.
    d_1d=LinearAxis("d_1d_nm", 0.025, 0.10, 20),
    d_joint=LinearAxis("d_joint_nm", 0.05, 0.20, 10),
    phi=PeriodicAxis("phi_deg", -165.0, 60.0, 6),
    theta=LinearAxis("theta_bbb_deg", 5.0, 20.0, 9),
)


def _contract(grid: object) -> GridContract:
    if grid == PRIMARY:
        return PRIMARY_CONTRACT
    if grid == SENSITIVITY:
        return SENSITIVITY_CONTRACT
    raise MonoBinContractError("grid_must_be_primary_or_sensitivity")


def _axis_metadata(axis: LinearAxis | PeriodicAxis) -> AxisMetadata:
    if isinstance(axis, LinearAxis):
        return AxisMetadata(
            axis.name,
            "linear",
            axis.origin,
            axis.width,
            axis.n_regular,
            axis.n_bins,
            axis.upper,
            True,
        )
    return AxisMetadata(
        axis.name,
        "periodic",
        axis.origin,
        axis.width,
        axis.n_regular,
        axis.n_bins,
        axis.period,
        False,
    )


def _column_metadata(contract: GridContract) -> tuple[ColumnMetadata, ...]:
    n_phi = contract.phi.n_bins
    return (
        ColumnMetadata("d", ("d_1d_nm",), "direct", contract.d_1d.n_bins),
        ColumnMetadata("phi_a", ("phi_a_deg",), "direct", n_phi),
        ColumnMetadata("phi_b", ("phi_b_deg",), "direct", n_phi),
        ColumnMetadata(
            "theta_bbb", ("theta_bbb_deg",), "direct", contract.theta.n_bins
        ),
        ColumnMetadata(
            "d_phi_a",
            ("d_joint_nm", "phi_a_deg"),
            "d_joint_index*n_phi+phi_a_index",
            contract.d_joint.n_bins * n_phi,
        ),
        ColumnMetadata(
            "d_phi_b",
            ("d_joint_nm", "phi_b_deg"),
            "d_joint_index*n_phi+phi_b_index",
            contract.d_joint.n_bins * n_phi,
        ),
        ColumnMetadata(
            "phi_a_phi_b",
            ("phi_a_deg", "phi_b_deg"),
            "phi_a_index*n_phi_b+phi_b_index",
            n_phi * n_phi,
        ),
    )


def contract_metadata(grid: str = PRIMARY) -> BinContractMetadata:
    """Return immutable, deterministic metadata for one frozen grid."""

    contract = _contract(grid)
    return BinContractMetadata(
        SCHEMA,
        contract.name,
        (
            _axis_metadata(contract.d_1d),
            _axis_metadata(contract.d_joint),
            _axis_metadata(contract.phi),
            _axis_metadata(contract.theta),
        ),
        _column_metadata(contract),
    )


def _finite_vector(values: object, name: str) -> tuple[float, ...]:
    if isinstance(values, (str, bytes)) or not isinstance(values, Iterable):
        raise MonoBinContractError(f"{name}_must_be_nonempty_iterable")
    try:
        materialized = tuple(values)
    except TypeError as exc:
        raise MonoBinContractError(f"{name}_must_be_nonempty_iterable") from exc
    if not materialized:
        raise MonoBinContractError(f"{name}_must_be_nonempty_iterable")
    return tuple(
        _finite_float(value, f"{name}[{index}]")
        for index, value in enumerate(materialized)
    )


def encode_seven_readouts(
    *,
    d_nm: object,
    phi_a_deg: object,
    phi_b_deg: object,
    theta_bbb_deg: object,
    grid: str = PRIMARY,
) -> EncodedSevenReadouts:
    """Encode four raw vectors as seven stable categorical readout columns.

    The returned rows and metadata are tuples.  No input is mutated and no
    frame is dropped.  Any non-finite value or vector-length mismatch stops the
    complete call.
    """

    contract = _contract(grid)
    d_values = _finite_vector(d_nm, "d_nm")
    phi_a_values = _finite_vector(phi_a_deg, "phi_a_deg")
    phi_b_values = _finite_vector(phi_b_deg, "phi_b_deg")
    theta_values = _finite_vector(theta_bbb_deg, "theta_bbb_deg")
    lengths = {
        len(d_values), len(phi_a_values), len(phi_b_values), len(theta_values)
    }
    if len(lengths) != 1:
        raise MonoBinContractError("readout_vector_length_mismatch")

    rows: list[tuple[int, ...]] = []
    n_phi = contract.phi.n_bins
    for index, (d_value, phi_a_value, phi_b_value, theta_value) in enumerate(
        zip(d_values, phi_a_values, phi_b_values, theta_values, strict=True)
    ):
        d_1d_index = contract.d_1d.encode(d_value, name=f"d_nm[{index}]")
        d_joint_index = contract.d_joint.encode(
            d_value, name=f"d_nm[{index}]"
        )
        phi_a_index = contract.phi.encode(
            phi_a_value, name=f"phi_a_deg[{index}]"
        )
        phi_b_index = contract.phi.encode(
            phi_b_value, name=f"phi_b_deg[{index}]"
        )
        theta_index = contract.theta.encode(
            theta_value, name=f"theta_bbb_deg[{index}]"
        )
        rows.append(
            (
                d_1d_index,
                phi_a_index,
                phi_b_index,
                theta_index,
                d_joint_index * n_phi + phi_a_index,
                d_joint_index * n_phi + phi_b_index,
                phi_a_index * n_phi + phi_b_index,
            )
        )

    columns = _column_metadata(contract)
    return EncodedSevenReadouts(
        SCHEMA,
        contract.name,
        COLUMN_NAMES,
        tuple(column.n_bins for column in columns),
        columns,
        tuple(rows),
    )
