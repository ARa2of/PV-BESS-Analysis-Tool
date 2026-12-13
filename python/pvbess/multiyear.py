"""Multi-year BESS simulation with capacity fade.

The single-year analysis (used to reproduce the paper) simulates one year
and then assumes a linear SoH decline in the economic model.  This optional
mode instead re-simulates every year with the battery capacity reduced by the
compounded annual loss, so the dispatch and the savings respond to the
fading battery::

    SoH(y+1) = SoH(y) * (1 - L(y))
    capacity(y+1) = capacity(y) * (1 - L(y))

The horizon stops when the SoH reaches the minimum SoH or after
``max_years``.  Savings are discounted per year to compute NPV, payback and
AROI for a single BESS (no replacement).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from pvbess.billing import compute_bills
from pvbess.control import simulate_dispatch
from pvbess.degradation import assess_degradation
from pvbess.model import profile_shape
from pvbess.params import SimulationParams
from pvbess.tariffs import Tariff


@dataclass
class MultiYearResult:
    """Per-year outcome of the multi-year simulation."""

    years: int
    soh_end_of_year: np.ndarray
    annual_savings: np.ndarray
    capacity_start_of_year: np.ndarray
    cumulative_npv: np.ndarray
    bill_pv_only: float
    capex: float
    npv: float
    total_savings: float
    payback_years: float
    aroi_pct: float
    lifetime_years: float
    reached_min_soh: bool


def _first_payback(cashflows: np.ndarray, capex: float) -> float:
    cumulative = 0.0
    for year in range(1, cashflows.size + 1):
        cumulative += cashflows[year - 1]
        if cumulative - capex >= 0:
            return float(year)
    return float("inf")


def simulate_multi_year(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    tariff: Tariff,
    params: SimulationParams | None = None,
    max_years: int = 30,
) -> MultiYearResult:
    """Simulate the BESS over consecutive years with capacity fade."""
    params = params or SimulationParams()
    demand = np.asarray(demand_kw, dtype=float)
    pv = np.asarray(pv_kw, dtype=float)
    ev = np.asarray(ev_kw, dtype=float)
    if not (demand.shape == pv.shape == ev.shape):
        raise ValueError("demand, PV and EV profiles must have the same length")

    n_days, _, tau = profile_shape(demand.size, params.data_resolution_min)

    capacity = params.bess.capacity_kwh
    soh = 1.0
    soh_history: list[float] = []
    savings: list[float] = []
    capacities: list[float] = []
    bill_pv_only: float | None = None
    reached_min = False

    for _ in range(max_years):
        bess = replace(params.bess, capacity_kwh=capacity)
        dispatch = simulate_dispatch(
            demand, pv, ev, bess, params.control, tariff,
            params.data_resolution_min, params.options,
        )
        degradation = assess_degradation(
            dispatch.soc, capacity, params.bess.dod, tau, n_days
        )
        billing = compute_bills(
            demand, pv, ev, dispatch.charge_kw, dispatch.discharge_kw, tariff,
            params.data_resolution_min,
            legacy_export=params.options.legacy_export_accounting,
        )
        if bill_pv_only is None:
            bill_pv_only = billing.bill_pv_no_bess

        savings.append(bill_pv_only - billing.bill_pv_bess)
        capacities.append(capacity)
        soh *= 1.0 - degradation.loss
        soh_history.append(soh)
        capacity *= 1.0 - degradation.loss

        if soh <= params.bess.soh_min:
            reached_min = True
            break

    soh_array = np.asarray(soh_history)
    savings_array = np.asarray(savings)
    years = savings_array.size

    interest = params.cba.interest_rate
    discounted = savings_array / (1 + interest) ** np.arange(years)
    capex = (
        params.bess.price_gbp_per_kwh + params.bess.fixed_price_gbp_per_kwh
    ) * params.bess.capacity_kwh
    npv = float(discounted.sum()) - capex
    payback = _first_payback(savings_array, capex)
    aroi = 100.0 * npv / (capex * years) if capex > 0 and years else float("nan")

    return MultiYearResult(
        years=years,
        soh_end_of_year=soh_array,
        annual_savings=savings_array,
        capacity_start_of_year=np.asarray(capacities),
        cumulative_npv=np.cumsum(discounted) - capex,
        bill_pv_only=float(bill_pv_only or 0.0),
        capex=float(capex),
        npv=npv,
        total_savings=float(discounted.sum()),
        payback_years=payback,
        aroi_pct=float(aroi),
        lifetime_years=float(years) if reached_min else float("inf"),
        reached_min_soh=reached_min,
    )
