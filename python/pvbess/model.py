"""High level orchestration of a PVBT run.

``run_pvbt`` chains the steps of ``PVBT/MAINCODE.m``:

1. BESS dispatch simulation (threshold rule-based control),
2. rainflow-based degradation assessment,
3. electricity bill and one-year metrics,
4. the five cost-benefit analyses.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from pvbess.billing import BillingResult, compute_bills
from pvbess.control import DispatchResult, simulate_dispatch
from pvbess.degradation import DegradationResult, assess_degradation
from pvbess.economics import EconomicsResult, run_economics
from pvbess.params import SimulationParams
from pvbess.tariffs import Tariff


@dataclass
class PVBTResults:
    """Everything produced by one PVBT run."""

    tariff_name: str
    n_days: int
    tau: float
    dispatch: DispatchResult
    degradation: DegradationResult
    billing: BillingResult
    economics: EconomicsResult
    annual_savings_pv: float
    annual_savings_bess: float
    pv_energy_kwh: float
    demand_energy_kwh: float
    demand_kw: np.ndarray
    pv_kw: np.ndarray
    ev_kw: np.ndarray


def load_profile(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load a PVBT profile CSV (columns: demand_kw, pv_kw, ev_kw)."""
    data = np.loadtxt(path, delimiter=",", ndmin=2)
    if data.ndim != 2 or data.shape[1] < 3:
        raise ValueError(
            f"{path}: expected three columns (demand_kw, pv_kw, ev_kw), "
            f"got shape {data.shape}"
        )
    if not np.all(np.isfinite(data)):
        raise ValueError(f"{path}: profile contains non-finite values")
    return data[:, 0], data[:, 1], data[:, 2]


def profile_shape(n_steps: int, data_resolution_min: int) -> tuple[int, int, float]:
    """Validate a profile length and return (days, steps per day, samples/hour)."""
    n_days = int(np.floor((data_resolution_min / 60.0) * (n_steps / 24.0) + 0.5))
    if n_days < 1:
        raise ValueError("the profile must cover at least one full day")
    if n_steps % n_days:
        raise ValueError(
            "the profile length is not a whole number of days at the selected "
            "data resolution"
        )
    steps_per_day = n_steps // n_days
    if steps_per_day % 24:
        raise ValueError(
            "the selected data resolution does not divide the day evenly "
            "(use 10, 30 or 60 minutes for typical data)"
        )
    return n_days, steps_per_day, steps_per_day / 24.0


def run_pvbt(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams | None = None,
    pv_size_kwp: float | None = None,
    bess_capacity_kwh: float | None = None,
) -> PVBTResults:
    """Run the complete PVBT analysis for one profile.

    Parameters
    ----------
    demand_kw, pv_kw, ev_kw:
        One-year power profiles in kW at a common resolution.
    tariff:
        Tariff structure (see :class:`pvbess.tariffs.Tariff`).
    params:
        Simulation parameters (defaults replicate ``PVBT.m``).
    pv_size_kwp / bess_capacity_kwh:
        Optional overrides of the PV size and BESS capacity used in the
        economic analysis (the PV profile itself is not rescaled, exactly as
        in the legacy tool).
    """
    params = params or SimulationParams()
    if pv_size_kwp is not None:
        params = replace(params, pv=replace(params.pv, size_kwp=pv_size_kwp))
    if bess_capacity_kwh is not None:
        params = replace(params, bess=replace(params.bess, capacity_kwh=bess_capacity_kwh))

    demand_kw = np.asarray(demand_kw, dtype=float)
    pv_kw = np.asarray(pv_kw, dtype=float)
    ev_kw = np.asarray(ev_kw, dtype=float)

    n_days, steps_per_day, tau = profile_shape(
        demand_kw.size, params.data_resolution_min
    )

    dispatch = simulate_dispatch(
        demand_kw, pv_kw, ev_kw, params.bess, params.control, tariff,
        params.data_resolution_min, params.options,
    )
    degradation = assess_degradation(
        dispatch.soc, params.bess.capacity_kwh, params.bess.dod, tau, n_days
    )
    billing = compute_bills(
        demand_kw,
        pv_kw,
        ev_kw,
        dispatch.charge_kw,
        dispatch.discharge_kw,
        tariff,
        params.data_resolution_min,
        legacy_export=params.options.legacy_export_accounting,
    )
    economics = run_economics(
        billing.bill_no_pv_no_bess,
        billing.bill_pv_no_bess,
        billing.bill_pv_bess,
        params.pv,
        params.bess,
        params.cba,
        degradation.loss,
        options=params.options,
    )

    return PVBTResults(
        tariff_name=tariff.name,
        n_days=n_days,
        tau=tau,
        dispatch=dispatch,
        degradation=degradation,
        billing=billing,
        economics=economics,
        annual_savings_pv=billing.bill_no_pv_no_bess - billing.bill_pv_no_bess,
        annual_savings_bess=billing.bill_pv_no_bess - billing.bill_pv_bess,
        pv_energy_kwh=float(pv_kw.sum() / tau),
        demand_energy_kwh=float((demand_kw + ev_kw).sum() / tau),
        demand_kw=demand_kw,
        pv_kw=pv_kw,
        ev_kw=ev_kw,
    )
