"""Electricity bill and one-year performance metrics.

Port of the billing section of ``PVBT/MAINCODE.m``: daily bills with and
without PV/BESS, exported and curtailed energy, PV self-consumption and
premises self-sufficiency.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from pvbess.tariffs import Tariff


def matlab_round(values: np.ndarray, decimals: int = 0) -> np.ndarray:
    """Round half away from zero, like MATLAB's ``round``."""
    factor = 10.0**decimals
    return np.sign(values) * np.floor(np.abs(values) * factor + 0.5) / factor


@dataclass
class BillingResult:
    """Annual bills and technical metrics."""

    bill_no_pv_no_bess: float
    bill_pv_no_bess: float
    bill_pv_bess: float
    exported_without_bess_kwh: float
    exported_with_bess_kwh: float
    curtailed_without_bess_kwh: float
    curtailed_with_bess_kwh: float
    self_consumption_without_bess_pct: float
    self_consumption_with_bess_pct: float
    self_sufficiency_without_bess_pct: float
    self_sufficiency_with_bess_pct: float


def compute_bills(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    bess_charge_kw: np.ndarray,
    bess_discharge_kw: np.ndarray,
    tariff: Tariff,
    data_resolution_min: int,
    legacy_export: bool = True,
) -> BillingResult:
    """Compute the yearly bills and performance indicators.

    With ``legacy_export`` (default) the original behaviour is reproduced:
    per interval, an export larger than the export limit is discarded
    entirely for billing purposes while the curtailment metric reports only
    the excess above the limit.  With ``legacy_export=False`` the export is
    properly clipped at the limit (the excess is curtailed and unpaid).
    """
    demand = np.asarray(demand_kw, dtype=float)
    pv = np.asarray(pv_kw, dtype=float)
    ev = np.asarray(ev_kw, dtype=float)
    bess_net = np.asarray(bess_charge_kw, dtype=float) - np.asarray(
        bess_discharge_kw, dtype=float
    )

    n_steps = demand.size
    n_days = int(np.floor((data_resolution_min / 60.0) * (n_steps / 24.0) + 0.5))
    if n_days < 1:
        raise ValueError("the profile must cover at least one full day")
    steps_per_day = n_steps // n_days
    tau = steps_per_day / 24.0

    prices = tariff.price_profile(int(tau))
    seasonal = tariff.low_tariff_start_hour_summer is not None

    daily_old = np.zeros(n_days)  # w/ PV, w/o BESS
    daily_new = np.zeros(n_days)  # w/ PV and BESS
    daily_base = np.zeros(n_days)  # w/o PV and BESS
    export_without = np.zeros(n_days)
    export_with = np.zeros(n_days)

    for day in range(n_days):
        sl = slice(day * steps_per_day, (day + 1) * steps_per_day)
        day_prices = (
            tariff.daily_price_profile(int(tau), day + 1) if seasonal else prices
        )
        pnet_base = demand[sl] + ev[sl]
        pnet_old = (demand[sl] + ev[sl] - pv[sl]).copy()
        pnet_new = (demand[sl] + ev[sl] - pv[sl] + bess_net[sl]).copy()

        # Exports above the limit: legacy drops the whole interval, the fix
        # clips to the limit (the excess is curtailed and unpaid).
        if legacy_export:
            pnet_old[pnet_old < -tariff.export_limit_kw] = 0.0
            pnet_new[pnet_new < -tariff.export_limit_kw] = 0.0
        else:
            pnet_old = np.clip(pnet_old, -tariff.export_limit_kw, None)
            pnet_new = np.clip(pnet_new, -tariff.export_limit_kw, None)

        import_old = np.maximum(0.0, pnet_old)
        export_old = np.minimum(0.0, pnet_old)
        cost_old = (import_old @ day_prices + export_old.sum() * tariff.export_price_p_per_kwh)
        daily_old[day] = cost_old / tau / 100.0 + tariff.standing_charge_p_per_day / 100.0
        export_without[day] = export_old.sum() / tau

        import_new = np.maximum(0.0, pnet_new)
        export_new = np.minimum(0.0, pnet_new)
        cost_new = (import_new @ day_prices + export_new.sum() * tariff.export_price_p_per_kwh)
        daily_new[day] = cost_new / tau / 100.0 + tariff.standing_charge_p_per_day / 100.0
        export_with[day] = export_new.sum() / tau

        cost_base = pnet_base @ day_prices
        daily_base[day] = cost_base / tau / 100.0 + tariff.standing_charge_p_per_day / 100.0

    bill_base = float(matlab_round(daily_base, 2).sum())
    bill_old = float(matlab_round(daily_old, 2).sum())
    bill_new = float(matlab_round(daily_new, 2).sum())

    # --- Curtailment ------------------------------------------------------
    pnet_after = demand + ev - pv + bess_net
    pnet_before = demand + ev - pv
    excess_after = np.where(
        (pnet_after < 0) & (-pnet_after > tariff.export_limit_kw),
        -pnet_after - tariff.export_limit_kw,
        0.0,
    )
    excess_before = np.where(
        (pnet_before < 0) & (-pnet_before > tariff.export_limit_kw),
        -pnet_before - tariff.export_limit_kw,
        0.0,
    )
    curtailed_with = float(excess_after.sum() / tau)
    curtailed_without = float(excess_before.sum() / tau)

    # --- Self-consumption / self-sufficiency -------------------------------
    pv_energy = float(pv.sum() / tau)
    demand_energy = float((demand + ev).sum() / tau)
    exported_old = float(export_without.sum())
    exported_new = float(export_with.sum())

    if pv_energy > 0:
        self_cons_old = ((pv_energy + exported_old) / pv_energy) * 100.0
        self_cons_new = ((pv_energy + exported_new) / pv_energy) * 100.0
    else:  # MATLAB yields 0/0 = NaN without any PV
        self_cons_old = self_cons_new = float("nan")
    self_suff_old = (
        ((pv_energy + exported_old) / demand_energy) * 100.0
        if demand_energy > 0
        else float("nan")
    )
    self_suff_new = (
        (
            (pv_energy + exported_new + float(bess_discharge_kw.sum() / tau))
            / (demand_energy + float(bess_charge_kw.sum() / tau))
        )
        * 100.0
        if (demand_energy + float(bess_charge_kw.sum() / tau)) > 0
        else float("nan")
    )

    return BillingResult(
        bill_no_pv_no_bess=bill_base,
        bill_pv_no_bess=bill_old,
        bill_pv_bess=bill_new,
        exported_without_bess_kwh=-exported_old,
        exported_with_bess_kwh=-exported_new,
        curtailed_without_bess_kwh=curtailed_without,
        curtailed_with_bess_kwh=curtailed_with,
        self_consumption_without_bess_pct=self_cons_old,
        self_consumption_with_bess_pct=self_cons_new,
        self_sufficiency_without_bess_pct=self_suff_old,
        self_sufficiency_with_bess_pct=self_suff_new,
    )
