"""Input parameters mirroring ``PVBT/PVBT.m`` (the original MATLAB inputs).

Every default value replicates the one hard-coded in the legacy scripts so
that the port can reproduce the paper results.  See ``../docs/NOTES.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class BessParams:
    """Battery energy storage system specification (PVBT.m "BESS Inputs")."""

    capacity_kwh: float = 6.5
    dod: float = 0.945
    soc_max: float = 1.0
    power_kw: float = 3.3
    round_trip_efficiency: float = 0.95
    inverter_efficiency: float = 0.95
    soh_min: float = 0.60
    fixed_price_gbp_per_kwh: float = 70.875  # FB
    price_gbp_per_kwh: float = 436.59  # BP (declines with the annual rate)
    warranty_years: float = 10.0  # LTY

    @property
    def soc_min(self) -> float:
        """Minimum state of charge (SOCMAX - DOD)."""
        return self.soc_max - self.dod

    @property
    def system_efficiency(self) -> float:
        """Combined BESS and PCS efficiency (RE in the MATLAB code)."""
        return self.round_trip_efficiency * self.inverter_efficiency


@dataclass(frozen=True)
class PvParams:
    """PV installation specification (PVBT.m "PV Inputs")."""

    size_kwp: float = 3.3
    cost_gbp_per_kwp: float = 1400.0
    lifetime_years: float = 30.0
    inverter_cost_gbp_per_kw: float = 100.0
    inverter_size_kw: float = 3.68
    inverter_lifetime_years: float = 15.0
    degradation_per_year: float = 0.005
    om_fraction: float = 0.01


@dataclass(frozen=True)
class ControlParams:
    """Threshold rule-based control settings (PVBT.m control inputs)."""

    pth_charge: float = 0.0
    pth_discharge: float = 0.0
    discharge_after_low_tariff: bool = True  # DIA
    charge_fractions: tuple[float, float, float, float] = (0.7, 0.23, 0.0, 0.45)
    """Fraction of the residual capacity charged during the low tariff for
    (winter, spring, summer, autumn) - PCNS in the MATLAB code."""


@dataclass(frozen=True)
class CbaParams:
    """Cost-benefit analysis assumptions.

    Defaults reflect the current (December 2026) UK conditions: the Bank of
    England Bank Rate of 4%, CPI-driven electricity price inflation of ~4%
    and a more conservative 8%/year BESS price decline. They are all editable
    in the web UI and the paper values (3.5% / 2% / 12%) are pinned by the
    reproduction tests.
    """

    installation_year: int = 2026
    interest_rate: float = 0.04
    electricity_inflation: float = 0.04
    bess_price_decline: float = 0.08


@dataclass(frozen=True)
class ModelOptions:
    """Behaviour switches between the legacy MATLAB implementation and fixes.

    The defaults preserve the legacy behaviour so the paper results remain
    reproducible.  ``ModelOptions.fixed()`` enables the corrected behaviour
    documented in ``../docs/NOTES.md``.
    """

    legacy_export_accounting: bool = True
    """Drop an interval entirely when the export exceeds the limit."""
    legacy_seasons: bool = True
    """Use the hard-coded day-of-year season boundaries (leap years ignored)."""
    legacy_night_charge: bool = True
    """Charge the planned low-tariff energy over one extra interval."""
    legacy_replacement_prices: bool = True
    """Use the off-by-one BESS price at replacement years."""
    legacy_combined_cba: bool = True
    """Use the original discounting/payback quirks in the PV+BESS CBAs."""
    legacy_discharge_limit: bool = True
    """Compare delivered energy with stored energy without the efficiency."""

    @classmethod
    def legacy(cls) -> "ModelOptions":
        return cls()

    @classmethod
    def fixed(cls) -> "ModelOptions":
        return cls(
            legacy_export_accounting=False,
            legacy_seasons=False,
            legacy_night_charge=False,
            legacy_replacement_prices=False,
            legacy_combined_cba=False,
            legacy_discharge_limit=False,
        )


@dataclass(frozen=True)
class SimulationParams:
    """Complete parameter set for one PVBT run."""

    data_resolution_min: int = 30
    bess: BessParams = field(default_factory=BessParams)
    pv: PvParams = field(default_factory=PvParams)
    control: ControlParams = field(default_factory=ControlParams)
    cba: CbaParams = field(default_factory=CbaParams)
    options: ModelOptions = field(default_factory=ModelOptions)
