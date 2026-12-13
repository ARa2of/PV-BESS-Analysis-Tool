"""PV/BESS sizing optimization - port of ``PVBTOptimization``.

The original workflow (``MAINCODE0.m``) sizes the PV first and then the BESS
for every replacement year sequentially, maximising the net present value.
The BESS power rating is not a decision variable: it is derived from the
capacity with the UK market regression of the paper (Eq. 13)::

    P_bess = 1.245 + 0.304 * E_bess

This port keeps the same formulation but makes the optimizer pluggable.
The default is a deterministic grid search, which is a reliable reference
for reproducing the paper (the original used NOMAD, a derivative-free
black-box solver).  Any callable ``optimizer(f, lb, ub) -> float`` can be
passed instead (e.g. a GWO port, scipy, or NOMAD via pyNomad).
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Callable

import numpy as np

from pvbess.economics import CbaResult, _bess_replacement_prices
from pvbess.model import run_pvbt
from pvbess.params import BessParams, ControlParams, SimulationParams
from pvbess.tariffs import Tariff


@dataclass(frozen=True)
class SizingOptions:
    """Search-space configuration for the sizing layer."""

    pv_bounds: tuple[float, float] = (1.0, 6.0)
    bess_bounds: tuple[float, float] = (2.4, 14.0)
    pv_step: float = 0.1
    bess_step: float = 0.2
    bess_power_intercept_kw: float = 1.245
    bess_power_slope_kw_per_kwh: float = 0.304
    n_bess_units: int | None = None
    mode: str = "both"
    """What to size: ``both`` (PV+BESS), ``pv`` (BESS already installed) or
    ``bess`` (PV already installed)."""
    optimize_charging: bool = False
    """Also optimise the night-charging fractions during the sizing."""


@dataclass
class BessUnitResult:
    """Optimal size and economics for one BESS replacement."""

    index: int
    price_gbp_per_kwh: float
    capacity_kwh: float
    power_kw: float
    npv: float
    aroi_pct: float
    annual_savings_gbp: float
    soh_at_end_pct: float
    capex: float
    lifetime_years: float = 0.0
    soh_lifetime_years: float = 0.0


@dataclass
class ChargeOptimizationResult:
    """Outcome of the night-charging fraction optimisation."""

    charge_fractions: tuple[float, float, float, float]
    npv: float
    baseline_npv: float
    evaluations: int


def optimize_charge_fractions(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams,
    start: tuple[float, ...] | None = None,
    step: float = 0.5,
    min_step: float = 0.1,
    max_evaluations: int = 200,
) -> ChargeOptimizationResult:
    """Find the seasonal night-charge fractions that maximise the BESS NPV.

    Deterministic pattern search over the four fractions (winter, spring,
    summer, autumn), each bounded to [0, 1].  Useful for owners of an
    existing battery who want to tune their controller settings.
    """
    fractions = np.array(
        start if start is not None else params.control.charge_fractions, dtype=float
    )
    evaluations = 0

    def evaluate(candidate: np.ndarray) -> float:
        control = replace(
            params.control,
            charge_fractions=tuple(float(x) for x in np.clip(candidate, 0.0, 1.0)),
        )
        result = run_pvbt(demand_kw, pv_kw, ev_kw, tariff, replace(params, control=control))
        return result.economics.bess_warranty.npv

    baseline = evaluate(fractions)
    evaluations += 1
    best = baseline

    while step >= min_step and evaluations < max_evaluations:
        improved = False
        for coordinate in range(4):
            for direction in (1.0, -1.0):
                if evaluations >= max_evaluations:
                    break
                candidate = fractions.copy()
                candidate[coordinate] = np.clip(
                    candidate[coordinate] + direction * step, 0.0, 1.0
                )
                if np.allclose(candidate, fractions):
                    continue
                value = evaluate(candidate)
                evaluations += 1
                if value > best + 1e-6:
                    fractions, best = candidate, value
                    improved = True
        if not improved:
            step /= 2.0

    return ChargeOptimizationResult(
        charge_fractions=tuple(float(x) for x in fractions),
        npv=float(best),
        baseline_npv=float(baseline),
        evaluations=evaluations,
    )


@dataclass
class SizingResult:
    """Outcome of the full sequential PV+BESS sizing."""

    tariff_name: str
    pv_size_kwp: float
    pv_npv: float
    pv_aroi_pct: float
    pv_payback_years: float
    pv_annual_savings_gbp: float
    pv_capex: float
    bess_units: list[BessUnitResult] = field(default_factory=list)
    project_years: float = 30.0
    install_years: list[int] = field(default_factory=list)
    soh_lifetime_years: float = 0.0
    """Expected BESS lifetime from the degradation (first unit)."""
    soh_bess_units: list[BessUnitResult] = field(default_factory=list)
    """Units optimised against the SoH-based lifetime."""
    soh_install_years: list[int] = field(default_factory=list)
    mode: str = "both"
    charge_fractions: tuple[float, ...] = ()
    """Night-charging fractions used (optimised when enabled)."""

    @property
    def project_npv(self) -> float:
        return self.pv_npv + sum(unit.npv for unit in self.bess_units)

    @property
    def project_aroi_pct(self) -> float:
        capex = self.pv_capex + sum(unit.capex for unit in self.bess_units)
        # AROI convention of the original code: NPV / (capex * project years).
        return 100.0 * self.project_npv / (capex * self.project_years)

    @property
    def project_npv_soh(self) -> float:
        return self.pv_npv + sum(unit.npv for unit in self.soh_bess_units)

    @property
    def project_aroi_soh_pct(self) -> float:
        capex = self.pv_capex + sum(unit.capex for unit in self.soh_bess_units)
        return 100.0 * self.project_npv_soh / (capex * self.project_years)


def _bess_price_at_year(
    bess: BessParams, cba: CbaParams, year: float, legacy: bool = True
) -> float:
    """Installed BESS price per kWh at a replacement-year offset."""
    exponent = max(year - 1.0, 0.0) if legacy else max(year, 0.0)
    return (
        bess.price_gbp_per_kwh * (1 - cba.bess_price_decline) ** exponent
        + bess.fixed_price_gbp_per_kwh
    )


def _grid(bounds: tuple[float, float], step: float) -> np.ndarray:
    lower, upper = bounds
    count = int(np.floor((upper - lower) / step + 1e-9)) + 1
    return np.round(lower + step * np.arange(count), 4)


def _grid_optimizer(step: float) -> Callable:
    def optimize(f: Callable[[float], float], bounds: tuple[float, float]) -> float:
        candidates = _grid(bounds, step)
        values = np.array([f(x) for x in candidates])
        return float(candidates[int(np.argmax(values))])

    return optimize


def _tiny_bess() -> BessParams:
    """BESS of negligible size used while sizing the PV alone."""
    return BessParams(
        capacity_kwh=1e-10,
        power_kw=1e-10,
        price_gbp_per_kwh=0.0,
        fixed_price_gbp_per_kwh=0.0,
    )


def optimize_pv(
    demand_kw: np.ndarray,
    pv_per_kwp: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams,
    options: SizingOptions | None = None,
    optimizer: Callable[[Callable[[float], float], tuple[float, float]], float] | None = None,
    bess: BessParams | None = None,
    objective: str = "pv",
) -> tuple[float, CbaResult]:
    """Find the PV size that maximises the PV (or combined) net present value.

    ``bess`` keeps an existing battery in the simulation (PV-only sizing);
    by default a negligible battery is used, as in the original tool.  With
    ``objective="combined"`` the PV+BESS NPV is maximised instead of the PV
    NPV alone (used when a battery already exists).
    """
    options = options or SizingOptions()
    optimizer = optimizer or _grid_optimizer(options.pv_step)
    pv_params = replace(params, pv=params.pv, bess=bess or _tiny_bess())

    def score(size: float) -> float:
        result = run_pvbt(
            demand_kw, pv_per_kwp * size, ev_kw, tariff, pv_params, pv_size_kwp=size
        )
        if objective == "combined":
            return result.economics.pv_bess_warranty.npv
        return result.economics.pv.npv

    best = optimizer(score, options.pv_bounds)
    result = run_pvbt(
        demand_kw, pv_per_kwp * best, ev_kw, tariff, pv_params, pv_size_kwp=best
    )
    cba = (
        result.economics.pv_bess_warranty
        if objective == "combined"
        else result.economics.pv
    )
    return round(best, 2), cba


def optimize_bess_unit(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams,
    pv_size_kwp: float,
    unit_index: int,
    unit_price_gbp_per_kwh: float,
    options: SizingOptions | None = None,
    optimizer: Callable[[Callable[[float], float], tuple[float, float]], float] | None = None,
    objective: str = "warranty",
) -> BessUnitResult:
    """Find the BESS capacity that maximises the NPV for one replacement."""
    options = options or SizingOptions()
    optimizer = optimizer or _grid_optimizer(options.bess_step)
    fixed = params.bess.fixed_price_gbp_per_kwh

    def build(energy: float) -> BessParams:
        return replace(
            params.bess,
            capacity_kwh=energy,
            power_kw=options.bess_power_intercept_kw
            + options.bess_power_slope_kw_per_kwh * energy,
            price_gbp_per_kwh=unit_price_gbp_per_kwh - fixed,
        )

    def score(energy: float) -> float:
        bess = build(energy)
        result = run_pvbt(
            demand_kw, pv_kw, ev_kw, tariff, replace(params, bess=bess),
            pv_size_kwp=pv_size_kwp,
        )
        return (
            result.economics.bess_soh.npv
            if objective == "soh"
            else result.economics.bess_warranty.npv
        )

    best = optimizer(score, options.bess_bounds)
    bess = build(best)
    result = run_pvbt(
        demand_kw, pv_kw, ev_kw, tariff, replace(params, bess=bess),
        pv_size_kwp=pv_size_kwp,
    )
    cba = (
        result.economics.bess_soh
        if objective == "soh"
        else result.economics.bess_warranty
    )
    return BessUnitResult(
        index=unit_index,
        price_gbp_per_kwh=unit_price_gbp_per_kwh,
        capacity_kwh=round(best, 2),
        power_kw=round(bess.power_kw, 2),
        npv=cba.npv,
        aroi_pct=cba.aroi_pct,
        annual_savings_gbp=cba.annual_saving,
        soh_at_end_pct=cba.details["soh_at_end_pct"],
        capex=cba.capex,
        lifetime_years=float(cba.details.get("lifetime_years", 0.0)),
        soh_lifetime_years=float(
            result.economics.bess_soh.details.get("lifetime_years", 0.0)
        ),
    )


def optimize_system(
    demand_kw: np.ndarray,
    pv_per_kwp: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams,
    options: SizingOptions | None = None,
    pv_optimizer: Callable | None = None,
    bess_optimizer: Callable | None = None,
) -> SizingResult:
    """Size the PV and/or the BESS replacements.

    ``SizingOptions.mode`` selects what is optimised: ``both`` (new system),
    ``pv`` (the BESS already exists) or ``bess`` (the PV already exists).
    """
    options = options or SizingOptions()
    mode = options.mode
    if mode not in ("both", "pv", "bess"):
        raise ValueError("sizing mode must be 'both', 'pv' or 'bess'")

    if mode == "bess":
        pv_size = float(params.pv.size_kwp)
        pv_cba = run_pvbt(
            demand_kw, pv_per_kwp * pv_size, ev_kw, tariff, params,
            pv_size_kwp=pv_size,
        ).economics.pv
    else:
        pv_size, pv_cba = optimize_pv(
            demand_kw,
            pv_per_kwp,
            ev_kw,
            tariff,
            params,
            options,
            pv_optimizer,
            bess=params.bess if mode == "pv" else None,
            objective="combined" if mode == "pv" else "pv",
        )

    units: list[BessUnitResult] = []
    units_soh: list[BessUnitResult] = []
    install_years: list[int] = []
    soh_install_years: list[int] = []
    charge_fractions: tuple[float, ...] = tuple(params.control.charge_fractions)

    if mode in ("both", "bess"):

        def run_bess_scenarios(control: ControlParams):
            params_run = replace(params, control=control)
            warranty_years = params.bess.warranty_years
            n_warranty = options.n_bess_units or int(
                np.ceil(params.pv.lifetime_years / warranty_years)
            )
            warranty_prices = _bess_replacement_prices(
                params.bess,
                params.cba,
                n_warranty,
                warranty_years,
                legacy=params.options.legacy_replacement_prices,
            )
            warranty_units = [
                optimize_bess_unit(
                    demand_kw,
                    pv_per_kwp * pv_size,
                    ev_kw,
                    tariff,
                    params_run,
                    pv_size,
                    index,
                    float(warranty_prices[index]),
                    options,
                    bess_optimizer,
                )
                for index in range(n_warranty)
            ]
            warranty_install = [
                params.cba.installation_year + int(round(k * warranty_years))
                for k in range(n_warranty)
            ]

            # Second scenario: every battery's own SoH-based lifetime chains
            # the replacement schedule (each unit degrades differently).
            soh_units: list[BessUnitResult] = []
            soh_install: list[int] = []
            offset = 0.0
            while offset < params.pv.lifetime_years and len(soh_units) < 12:
                price = _bess_price_at_year(
                    params.bess,
                    params.cba,
                    offset,
                    legacy=params.options.legacy_replacement_prices,
                )
                unit = optimize_bess_unit(
                    demand_kw,
                    pv_per_kwp * pv_size,
                    ev_kw,
                    tariff,
                    params_run,
                    pv_size,
                    len(soh_units),
                    price,
                    options,
                    bess_optimizer,
                    objective="soh",
                )
                soh_units.append(unit)
                soh_install.append(params.cba.installation_year + int(round(offset)))
                offset += max(unit.soh_lifetime_years, 1.0)
            return warranty_units, soh_units, warranty_install, soh_install

        units, units_soh, install_years, soh_install_years = run_bess_scenarios(
            params.control
        )

        # The night-charging strategy is an output of the sizing: optimise it
        # on the first battery and re-run the scenarios with the result.
        if options.optimize_charging and units:
            first = units[0]
            existing = replace(
                params.bess,
                capacity_kwh=first.capacity_kwh,
                power_kw=first.power_kw,
            )
            tuned = optimize_charge_fractions(
                demand_kw,
                pv_per_kwp * pv_size,
                ev_kw,
                tariff,
                replace(params, bess=existing),
                start=charge_fractions,
                step=0.5,
                min_step=0.25,
                max_evaluations=32,
            )
            if not np.allclose(tuned.charge_fractions, charge_fractions, atol=1e-6):
                charge_fractions = tuple(tuned.charge_fractions)
                units, units_soh, install_years, soh_install_years = run_bess_scenarios(
                    replace(params.control, charge_fractions=charge_fractions)
                )

    n_units = len(units)
    n_units_soh = len(units_soh)

    return SizingResult(
        tariff_name=tariff.name,
        pv_size_kwp=pv_size,
        pv_npv=pv_cba.npv,
        pv_aroi_pct=pv_cba.aroi_pct,
        pv_payback_years=pv_cba.payback_years,
        pv_annual_savings_gbp=pv_cba.annual_saving,
        pv_capex=pv_cba.capex,
        bess_units=units,
        project_years=params.pv.lifetime_years,
        install_years=install_years,
        soh_lifetime_years=(
            float(units_soh[0].soh_lifetime_years)
            if units_soh
            else float(params.bess.warranty_years)
        ),
        soh_bess_units=units_soh,
        soh_install_years=soh_install_years,
        mode=mode,
        charge_fractions=charge_fractions,
    )
