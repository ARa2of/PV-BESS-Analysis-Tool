"""Threshold rule-based BESS dispatch - port of the control loop in
``PVBT/MAINCODE.m`` (also used by ``PVBTOptimization/BCM.m``).

The strategy is the validated real-time method described in the paper:
charge when the net demand is below a lower threshold, discharge when it is
above an upper threshold, and optionally charge a season-dependent fraction
of the residual capacity during the low ToU period to maximise arbitrage.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from pvbess.params import BessParams, ControlParams, ModelOptions
from pvbess.tariffs import Tariff


@dataclass
class DispatchResult:
    """Per-time-step results of the BESS simulation."""

    soc: np.ndarray  # state of charge, length T (see note below)
    charge_kw: np.ndarray  # BESSC
    discharge_kw: np.ndarray  # BESSD
    net_power_kw: np.ndarray  # Pnet = D + EV - PV


_MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
# Season index per month (winter, spring, summer, autumn) - 1-based months.
_SEASON_BY_MONTH = {
    1: 0, 2: 0, 3: 1, 4: 1, 5: 1, 6: 2,
    7: 2, 8: 2, 9: 3, 10: 3, 11: 3, 12: 0,
}


def _season_charge_fractions(
    charge_fractions: tuple[float, ...],
    n_days: int,
    legacy: bool = True,
) -> np.ndarray:
    """Expand the seasonal charge fractions (PCNS) to one value per day.

    With ``legacy`` the day-of-year boundaries replicate the MATLAB code
    exactly (winter 1-59 and 336-365, spring 60-149, summer 150-239,
    autumn 240-335).  Otherwise seasons follow the calendar months and leap
    years are handled (day 1 = 1 January).
    """
    fractions = np.zeros(n_days)
    if legacy:
        for day in range(n_days):
            g = day + 1  # MATLAB day index (1-based)
            if 1 <= g < 60 or 335 < g <= 365:
                fractions[day] = charge_fractions[0]
            elif 60 <= g < 150:
                fractions[day] = charge_fractions[1]
            elif 150 <= g < 240:
                fractions[day] = charge_fractions[2]
            elif 240 <= g <= 335:
                fractions[day] = charge_fractions[3]
        return fractions

    leap = n_days >= 366
    month_days = list(_MONTH_DAYS)
    if leap:
        month_days[1] = 29
    year_days = sum(month_days)
    month_starts = np.cumsum([0] + month_days)
    for day in range(n_days):
        day_of_year = day % year_days
        month = int(np.searchsorted(month_starts[1:], day_of_year, side="right")) + 1
        fractions[day] = charge_fractions[_SEASON_BY_MONTH[month]]
    return fractions


def simulate_dispatch(
    demand_kw: np.ndarray,
    pv_kw: np.ndarray,
    ev_kw: np.ndarray,
    bess: BessParams,
    control: ControlParams,
    tariff: Tariff,
    data_resolution_min: int,
    options: ModelOptions | None = None,
) -> DispatchResult:
    """Simulate the BESS over the whole profile.

    Parameters mirror the MATLAB variables; the loop is intentionally kept
    close to the original code so the behaviour (including its quirks) can be
    verified against the paper.
    """
    demand = np.asarray(demand_kw, dtype=float)
    pv = np.asarray(pv_kw, dtype=float)
    ev = np.asarray(ev_kw, dtype=float)
    if not (demand.shape == pv.shape == ev.shape):
        raise ValueError("demand, PV and EV profiles must have the same length")
    options = options or ModelOptions()

    n_steps = demand.size
    n_days = int(np.floor((data_resolution_min / 60.0) * (n_steps / 24.0) + 0.5))
    if n_days < 1:
        raise ValueError("the profile must cover at least one full day")
    steps_per_day = n_steps // n_days
    tau = steps_per_day / 24.0  # number of samples per hour

    soc_min = bess.soc_min
    soc_max = bess.soc_max
    eff = bess.system_efficiency
    capacity = bess.capacity_kwh
    power = bess.power_kw

    charge_fractions = _season_charge_fractions(
        control.charge_fractions, n_days, legacy=options.legacy_seasons
    )
    if not tariff.arbitrage_enabled:
        charge_fractions = np.zeros(n_days)

    diaa = tau if control.discharge_after_low_tariff else 1.0
    # MATLAB allocates SOC with T entries but writes SOC(g) with g up to
    # T+1, so the effective array has T+1 samples.
    soc = np.full(n_steps + 1, soc_min)
    soc[0] = soc_min  # SOCI = SOCMIN in PVBT.m
    charge = np.zeros(n_steps)
    discharge = np.zeros(n_steps)
    residual = np.zeros(n_steps)
    residual_night = np.zeros(n_days)
    net = np.zeros(n_steps)

    gf = 0  # sample offset of the current day
    day = 0  # 0-based day counter (MATLAB k starts at 1)
    for i in range(n_steps):
        # Seasonal low-tariff window of the current day (summer/winter).
        tls_day, tle_day = tariff.low_tariff_window(day + 1)
        net[i] = demand[i] + ev[i] - pv[i]

        # --- Charge at night on the low ToU tariff ------------------------
        if tariff.arbitrage_enabled and tariff.name in ("DT", "TT"):
            if i == tls_day * tau + gf - 1:
                residual_night[day] = (soc_max - soc[i]) * capacity
            if tls_day * tau + gf - 1 <= i <= tle_day * tau + gf - 1:
                night_power = (
                    charge_fractions[day] * residual_night[day] / eff
                ) / (tle_day - tls_day)
                if not options.legacy_night_charge:
                    # The legacy window spans (TLE-TLS)*tau + 1 intervals;
                    # scale so that exactly the planned energy is charged.
                    window = (tle_day - tls_day) * tau
                    night_power *= window / (window + 1)
                charge[i] = night_power

        # --- Charge in normal operation (lower threshold) -----------------
        if net[i] < control.pth_charge and soc[i] < soc_max:
            residual[i] = (soc_max - soc[i]) * capacity
            headroom_kw = control.pth_charge - net[i]
            if headroom_kw / tau <= residual[i] and headroom_kw <= power:
                charge[i] = headroom_kw
            elif headroom_kw >= power and power / tau <= residual[i]:
                charge[i] = power
            else:
                charge[i] = residual[i] * tau

        # --- Discharge (upper threshold) ----------------------------------
        if (
            net[i] > control.pth_discharge
            and soc[i] > soc_min
            and i >= tle_day * diaa + gf - 1
        ):
            residual[i] = (soc[i] - soc_min) * capacity
            deficit_kw = net[i] - control.pth_discharge
            # Delivered energy is drawn from the battery through the
            # efficiency; the corrected mode accounts for that.
            if not options.legacy_discharge_limit:
                if deficit_kw / tau / eff <= residual[i] and deficit_kw <= power:
                    discharge[i] = deficit_kw
                elif deficit_kw >= power and power / tau / eff <= residual[i]:
                    discharge[i] = power
                else:
                    discharge[i] = residual[i] * eff * tau
            elif deficit_kw / tau <= residual[i] and deficit_kw <= power:
                discharge[i] = deficit_kw
            elif deficit_kw >= power and power / tau <= residual[i]:
                discharge[i] = power
            else:
                discharge[i] = residual[i] * tau

        # --- State of charge update (Eq. 2 of the paper) ------------------
        soc[i + 1] = np.clip(
            soc[i]
            + (charge[i] / tau * eff) / capacity
            - (discharge[i] / tau / eff) / capacity,
            soc_min,
            soc_max,
        )

        # --- Advance to the next day --------------------------------------
        if i + 1 == steps_per_day * (day + 1):
            gf = steps_per_day * (day + 1)
            day += 1
            if day >= charge_fractions.size:
                day = charge_fractions.size - 1

    return DispatchResult(
        soc=soc,
        charge_kw=charge,
        discharge_kw=discharge,
        net_power_kw=net,
    )
