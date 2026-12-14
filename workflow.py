r"""The PV-BESS Tool on PERD, a techno-economic analysis and sizing of small-scale PV and battery storage.

The engine is ``pvbess``, the Python port of the PV-BESS Tool (PVBT) by A. A. R. Mohamed,
R. J. Best, X. A. Liu and D. J. Morrow, IEEE Transactions on Energy Conversion (2021),
doi:10.1109/TEC.2021.3107103. The three operations take the inputs of the tool's web app
in the units of its forms, build the request its JavaScript builds, and answer with the
JSON its server sends back. The page (``page.py``) draws the results, and Python callers
read the same JSON.

Operations
----------

``run_analysis`` simulates one year of battery dispatch, degradation and billing and
appraises the investment five ways (PV, BESS by warranty, BESS by SoH-based lifetime, and
PV+BESS by both lifetimes), with an optional multi-year simulation of the capacity fade.
``run_sizing`` searches the PV and BESS sizes of the largest net present value and streams
progress items before one result item. ``optimize_night_charging`` searches the seasonal
night-charging shares of the largest BESS net present value.

Shared parameters
-----------------

``profiles_csv``
    One year of power in kW, one row per time step, in the columns ``demand_kw,pv_kw,ev_kw``.
    A header row is optional, a missing PV or EV column reads as zeros, and negative values
    are clipped to zero.
``data_resolution_min``
    The minutes per row, 10, 30 or 60.
``pv_size_kwp``, ``pv_cost_gbp_per_kwp``, ``pv_lifetime_years``
    The PV array. The size is the one the PV column was measured or generated for.
``bess_capacity_kwh``, ``bess_power_kw``, ``bess_dod_pct``, ``bess_efficiency_pct``, ``bess_warranty_years``, ``bess_price_gbp_per_kwh``
    The battery, with the round-trip efficiency and the installed price.
``discount_rate_pct``, ``electricity_inflation_pct``, ``bess_price_decline_pct``, ``installation_year``
    The economic assumptions.
``night_charge_winter_pct``, ``night_charge_spring_pct``, ``night_charge_summer_pct``, ``night_charge_autumn_pct``
    The shares of the free battery capacity charged at the night rate, season by season.
``tariff``, ``standing_charge_p_per_day``, ``export_price_p_per_kwh``, ``export_limit_kw``, ``day_rate_p_per_kwh``, ``night_rate_p_per_kwh``
    The tariff, ``"FT"`` for a flat rate or ``"DT"`` for Economy 7, and its prices.
``night_start_winter_h``, ``night_end_winter_h``, ``night_start_summer_h``, ``night_end_summer_h``
    The night windows, with summer from April to September.

The defaults are the web app's, namely Power NI's tariffs and current UK prices.

As in the web app, 15 % of the BESS price is a fixed component that does not fall with the
annual price decline, and the round-trip efficiency splits evenly between the battery and
the converter:

.. math::

    c_v = 0.85\,c, \qquad c_f = 0.15\,c, \qquad \eta_b = \eta_c = \sqrt{\eta}

where:

- :math:`c`: ``bess_price_gbp_per_kwh``, the installed BESS price in £/kWh
- :math:`c_v`, :math:`c_f`: its declining and fixed components
- :math:`\eta`: ``bess_efficiency_pct`` over 100
- :math:`\eta_b`, :math:`\eta_c`: the battery and converter efficiencies the engine takes
"""

from __future__ import annotations

import asyncio
import json
import math
import threading
import time
from dataclasses import replace
from typing import Any, Callable

import numpy as np
from perd_worker import WorkflowStreamOutput, workflow
from pvbess.model import run_pvbt
from pvbess.multiyear import simulate_multi_year
from pvbess.sizing import SizingOptions, _grid, optimize_charge_fractions, optimize_system
from pvbess.web import (
    _jsonable,
    _params_from_request,
    _serialize_run,
    _system_profiles,
    _tariff_from_request,
)

from profiles import read_profiles_csv

#: The web app's tariff presets, Power NI's rates with VAT in November 2026.
TARIFF_PRESETS: dict[str, dict[str, Any]] = {
    "FT": {
        "label": "Flat (single rate)",
        "day": 34.15,
        "night": 34.15,
        "standing": 14.13,
        "winter": (1, 1),
        "summer": (1, 1),
        "arbitrage": False,
    },
    "DT": {
        "label": "Economy 7 (day / night)",
        "day": 39.65,
        "night": 18.95,
        "standing": 14.42,
        "winter": (1, 8),
        "summer": (2, 9),
        "arbitrage": True,
    },
}

#: Systems the analysis simulates. The PV and EV columns of the parts left out are zeroed.
SYSTEM_TYPES = {
    "battery_only": "Battery only",
    "battery_pv": "Battery + PV",
    "battery_ev_pv": "Battery + EV + PV",
}

#: The sizing's targets.
SIZING_MODES = {
    "both": "PV and BESS (new system)",
    "pv": "PV only (BESS already installed)",
    "bess": "BESS only (PV already installed)",
}

#: Share of the BESS price that does not decline over time (PVBTO.m).
BESS_FIXED_SHARE = 0.15

#: Simulations the sizing spends at most on the night-charging shares.
CHARGE_EVALUATIONS = 32

#: The PV size sent for the battery-only system. pvbess divides a negative PV NPV by the PV
#: size for the required subsidy, so the web app's size of 0 fails with a division by zero.
#: pvbess zeroes this system's PV profile, so the battery results do not depend on the size,
#: and the analysis drops the PV rows of the cost-benefit table.
NOMINAL_PV_KWP = 1.0


# ---------------------------------------------------------------------------- inputs
def _window(hour: int, start: int, end: int) -> bool:
    """True if ``hour`` lies in [start, end), a window that may run over midnight."""
    if start == end:
        return False
    return start <= hour < end if start < end else hour >= start or hour < end


def _check(inputs: dict[str, Any]) -> None:
    """Refuse inputs the engine would misread, with the web app's own messages for its own checks."""
    if inputs["tariff"] not in TARIFF_PRESETS:
        raise ValueError(f"tariff must be one of {', '.join(TARIFF_PRESETS)}")
    if inputs["data_resolution_min"] not in (10, 30, 60):
        raise ValueError("data_resolution_min must be 10, 30 or 60")
    if not (inputs["day_rate_p_per_kwh"] >= 0 and inputs["night_rate_p_per_kwh"] >= 0):
        raise ValueError("Enter valid day and night rates.")
    if not (
        inputs["bess_efficiency_pct"] > 0
        and inputs["bess_dod_pct"] > 0
        and inputs["bess_price_gbp_per_kwh"] > 0
    ):
        raise ValueError("Check the BESS inputs (positive values).")
    for season in ("winter", "summer"):
        start = inputs[f"night_start_{season}_h"]
        end = inputs[f"night_end_{season}_h"]
        if not (0 <= start <= 23 and 0 <= end <= 24):
            raise ValueError(f"the {season} night window must start in 0-23 h and end in 0-24 h")
    if "system_type" in inputs:
        if inputs["system_type"] not in SYSTEM_TYPES:
            raise ValueError(f"system_type must be one of {', '.join(SYSTEM_TYPES)}")
        if inputs["system_type"] != "battery_only" and not inputs["pv_size_kwp"] > 0:
            raise ValueError("Enter a positive PV size, or choose the battery-only system.")


def _payload(profiles_csv: str, inputs: dict[str, Any], system_type: str) -> tuple[dict[str, Any], int]:
    """The web app's request for these inputs (``buildPayload`` in its ``app.js``), and the
    number of negative power values clipped to zero."""
    _check(inputs)
    demand, pv, ev, clipped = read_profiles_csv(profiles_csv)
    preset = TARIFF_PRESETS[inputs["tariff"]]
    start_winter = int(inputs["night_start_winter_h"])
    end_winter = int(inputs["night_end_winter_h"])
    prices = [
        inputs["night_rate_p_per_kwh"] if _window(hour, start_winter, end_winter) else inputs["day_rate_p_per_kwh"]
        for hour in range(24)
    ]
    efficiency = inputs["bess_efficiency_pct"] / 100
    price = inputs["bess_price_gbp_per_kwh"]
    payload = {
        "demand": demand.tolist(),
        "pv": pv.tolist(),
        "ev": ev.tolist(),
        "data_resolution_min": int(inputs["data_resolution_min"]),
        "pv_size_kwp": NOMINAL_PV_KWP if system_type == "battery_only" else inputs["pv_size_kwp"],
        "pv_cost_gbp_per_kwp": inputs["pv_cost_gbp_per_kwp"],
        "pv_lifetime_years": inputs["pv_lifetime_years"],
        "system_type": system_type,
        "pth_charge": 0,
        "pth_discharge": 0,
        "charge_fractions": [
            inputs[f"night_charge_{season}_pct"] / 100
            for season in ("winter", "spring", "summer", "autumn")
        ],
        # The web tool always uses the corrected behaviour. The legacy MATLAB quirks stay
        # available in pvbess for reproducing the paper.
        "fixed": True,
        "bess": {
            "capacity_kwh": inputs["bess_capacity_kwh"],
            "power_kw": inputs["bess_power_kw"],
            "dod": inputs["bess_dod_pct"] / 100,
            "round_trip_efficiency": math.sqrt(efficiency),
            "inverter_efficiency": math.sqrt(efficiency),
            "warranty_years": inputs["bess_warranty_years"],
            "price_gbp_per_kwh": price * (1 - BESS_FIXED_SHARE),
            "fixed_price_gbp_per_kwh": price * BESS_FIXED_SHARE,
        },
        "tariff": {
            "name": inputs["tariff"],
            "standing_charge_p_per_day": inputs["standing_charge_p_per_day"],
            "export_price_p_per_kwh": inputs["export_price_p_per_kwh"],
            "export_limit_kw": inputs["export_limit_kw"],
            "hourly_prices": prices,
            "low_tariff_start_hour": start_winter,
            "low_tariff_end_hour": end_winter,
            "low_tariff_start_hour_summer": int(inputs["night_start_summer_h"]),
            "low_tariff_end_hour_summer": int(inputs["night_end_summer_h"]),
            "arbitrage_enabled": preset["arbitrage"],
        },
        "cba": {
            "interest_rate": inputs["discount_rate_pct"] / 100,
            "electricity_inflation": inputs["electricity_inflation_pct"] / 100,
            "bess_price_decline": inputs["bess_price_decline_pct"] / 100,
            "installation_year": int(inputs["installation_year"]),
        },
    }
    return payload, clipped


def _inputs(arguments: dict[str, Any]) -> dict[str, Any]:
    """An operation's arguments without the profiles, echoed back in its answer."""
    return {name: value for name, value in arguments.items() if name != "profiles_csv"}


def _dumps(response: dict[str, Any]) -> str:
    return json.dumps(response, allow_nan=False, separators=(",", ":"))


# -------------------------------------------------------------------------- analysis
def analyse(profiles_csv: str, inputs: dict[str, Any]) -> str:
    """The web app's ``/api/run`` for these inputs, as JSON (``run_analysis`` without the thread)."""
    system_type = inputs["system_type"]
    payload, clipped = _payload(profiles_csv, inputs, system_type)
    demand, pv, ev = _system_profiles(payload)
    params = _params_from_request(payload)
    tariff = _tariff_from_request(payload)
    results = run_pvbt(demand, pv, ev, tariff, params)
    response = _serialize_run(results, system_type, params.bess.warranty_years)
    if system_type == "battery_only":
        response["cba"] = [row for row in response["cba"] if row["label"].startswith("BESS")]
    if inputs["multi_year"]:
        response["multi_year"] = _jsonable(simulate_multi_year(demand, pv, ev, tariff, params))
    response["inputs"] = inputs
    response["clipped"] = clipped
    return _dumps(response)


@workflow.unary
async def run_analysis(
    profiles_csv: str,
    data_resolution_min: int = 30,
    system_type: str = "battery_ev_pv",
    multi_year: bool = False,
    pv_size_kwp: float = 3.3,
    pv_cost_gbp_per_kwp: float = 1700.0,
    pv_lifetime_years: float = 30.0,
    bess_capacity_kwh: float = 6.5,
    bess_power_kw: float = 3.3,
    bess_dod_pct: float = 94.5,
    bess_efficiency_pct: float = 90.25,
    bess_warranty_years: float = 10.0,
    bess_price_gbp_per_kwh: float = 1421.0,
    discount_rate_pct: float = 4.0,
    electricity_inflation_pct: float = 4.0,
    bess_price_decline_pct: float = 8.0,
    installation_year: int = 2026,
    night_charge_winter_pct: float = 70.0,
    night_charge_spring_pct: float = 23.0,
    night_charge_summer_pct: float = 0.0,
    night_charge_autumn_pct: float = 45.0,
    tariff: str = "DT",
    standing_charge_p_per_day: float = 14.42,
    export_price_p_per_kwh: float = 11.88,
    export_limit_kw: float = 3.68,
    day_rate_p_per_kwh: float = 39.65,
    night_rate_p_per_kwh: float = 18.95,
    night_start_winter_h: int = 1,
    night_end_winter_h: int = 8,
    night_start_summer_h: int = 2,
    night_end_summer_h: int = 9,
) -> str:
    """Simulate a year of the PV-BESS system and appraise it, answering with JSON.

    ``system_type`` is ``battery_only``, ``battery_pv`` or ``battery_ev_pv``. The battery-only
    system ignores the PV and EV columns and ``pv_size_kwp``, and the battery-plus-PV system
    the EV column. The systems with PV need a positive ``pv_size_kwp``.
    ``multi_year`` re-simulates the battery year after year with its faded capacity until
    the state of health reaches 60 %. The module docstring lists the other parameters.

    The JSON holds ``summary`` (bills in £ per year, savings, state of health, self-consumption,
    self-sufficiency, exported and curtailed energy), ``cba`` (the five cost-benefit analyses
    with total savings, NPV, AROI, payback and required subsidy, or the two BESS analyses for
    the battery-only system), ``series`` (power, state of
    charge and the daily state of health, thinned to at most 1,500 points with ``stride``),
    ``multi_year`` when asked for, and ``inputs``, the arguments of the call.
    """
    inputs = _inputs(locals())
    return await asyncio.to_thread(analyse, profiles_csv, inputs)


# -------------------------------------------------------------------- night charging
def tune_night_charging(profiles_csv: str, inputs: dict[str, Any]) -> str:
    """The web app's ``/api/optimize-arbitrage`` for these inputs, as JSON."""
    payload, _ = _payload(profiles_csv, inputs, inputs["system_type"])
    demand, pv, ev = _system_profiles(payload)
    result = optimize_charge_fractions(
        demand, pv, ev, _tariff_from_request(payload), _params_from_request(payload)
    )
    response = _jsonable(result)
    response["inputs"] = inputs
    return _dumps(response)


@workflow.unary
async def optimize_night_charging(
    profiles_csv: str,
    data_resolution_min: int = 30,
    system_type: str = "battery_ev_pv",
    pv_size_kwp: float = 3.3,
    pv_cost_gbp_per_kwp: float = 1700.0,
    pv_lifetime_years: float = 30.0,
    bess_capacity_kwh: float = 6.5,
    bess_power_kw: float = 3.3,
    bess_dod_pct: float = 94.5,
    bess_efficiency_pct: float = 90.25,
    bess_warranty_years: float = 10.0,
    bess_price_gbp_per_kwh: float = 1421.0,
    discount_rate_pct: float = 4.0,
    electricity_inflation_pct: float = 4.0,
    bess_price_decline_pct: float = 8.0,
    installation_year: int = 2026,
    night_charge_winter_pct: float = 70.0,
    night_charge_spring_pct: float = 23.0,
    night_charge_summer_pct: float = 0.0,
    night_charge_autumn_pct: float = 45.0,
    tariff: str = "DT",
    standing_charge_p_per_day: float = 14.42,
    export_price_p_per_kwh: float = 11.88,
    export_limit_kw: float = 3.68,
    day_rate_p_per_kwh: float = 39.65,
    night_rate_p_per_kwh: float = 18.95,
    night_start_winter_h: int = 1,
    night_end_winter_h: int = 8,
    night_start_summer_h: int = 2,
    night_end_summer_h: int = 9,
) -> str:
    """Find the seasonal night-charging shares of the largest BESS NPV, answering with JSON.

    A deterministic pattern search moves the four shares (winter, spring, summer, autumn)
    within [0, 1] from the ``night_charge_*_pct`` values given, in steps that halve from 0.5
    to 0.1, for at most 200 simulations. The JSON holds ``charge_fractions`` (four shares in
    [0, 1]), ``npv`` and ``baseline_npv`` (the BESS NPV at the optimum and at the start, in
    £), ``evaluations`` and ``inputs``. The parameters are those of ``run_analysis``.
    """
    inputs = _inputs(locals())
    return await asyncio.to_thread(tune_night_charging, profiles_csv, inputs)


# ---------------------------------------------------------------------------- sizing
class SizingCancelled(Exception):
    """The caller stopped reading the sizing's stream."""


class _Tracker:
    """Counts the sizing's simulations and reports the share done, at most every 0.3 s.

    The total stays an estimate until the first pass ends. It assumes as many batteries in
    the SoH-based scenario as in the warranty scenario, and a change of the night-charging
    shares, a change that sizes the batteries a second time.
    """

    def __init__(
        self,
        report: Callable[[float, str], None],
        cancelled: threading.Event,
        *,
        pv_sizes: int,
        bess_sizes: int,
        n_warranty: int,
        charging: bool,
    ):
        self.report, self.cancelled = report, cancelled
        self.pv_sizes, self.bess_sizes = pv_sizes, bess_sizes
        self.n_warranty = self.n_soh = n_warranty
        self.charging = self.second_pass = charging
        self.done, self.shown, self.last = 0, 0.0, 0.0
        self.pass_number, self.bess_calls = 1, 0

    def total(self) -> int:
        batteries = (self.n_warranty + self.n_soh) * self.bess_sizes
        tuning = CHARGE_EVALUATIONS if self.charging else 0
        return max(self.pv_sizes + batteries + tuning + (batteries if self.second_pass else 0), 1)

    def emit(self, message: str, *, force: bool = False) -> None:
        now = time.monotonic()
        if force or now - self.last >= 0.3:
            self.shown = max(self.shown, min(0.99, self.done / self.total()))
            self.last = now
            self.report(self.shown, message)

    def optimizer(self, kind: str, step: float) -> Callable[[Callable[[float], float], tuple[float, float]], float]:
        """``pvbess.sizing``'s grid search over ``bounds`` in steps of ``step``, reporting progress."""

        def optimize(score: Callable[[float], float], bounds: tuple[float, float]) -> float:
            candidates = _grid(bounds, step)
            label = self._label(kind)
            values = []
            for index, size in enumerate(candidates, start=1):
                if self.cancelled.is_set():
                    raise SizingCancelled()
                values.append(score(size))
                self.done += 1
                self.emit(f"{label} · {index} of {len(candidates)} sizes", force=index == 1)
            return float(candidates[int(np.argmax(values))])

        return optimize

    def _label(self, kind: str) -> str:
        if kind == "pv":
            return "Sizing the PV"
        index, self.bess_calls = self.bess_calls, self.bess_calls + 1
        if index < self.n_warranty:
            unit, scenario = index + 1, "warranty lifetime"
        else:
            unit, scenario = index - self.n_warranty + 1, "SoH-based lifetime"
        verb = "Re-sizing" if self.pass_number == 2 else "Sizing"
        return f"{verb} BESS #{unit}, {scenario}"


def size(
    profiles_csv: str,
    inputs: dict[str, Any],
    report: Callable[[float, str], None] = lambda fraction, message: None,
    cancelled: threading.Event | None = None,
) -> str:
    """The web app's ``/api/size`` for these inputs, as JSON (``run_sizing`` without the stream).

    ``pvbess.sizing.optimize_system`` sizes the PV and both battery scenarios, then tunes
    the night charging on the first battery and sizes the batteries again with the tuned
    shares if they changed. This function runs the same steps as two calls with the tuning
    between them, so ``report`` can name the step in progress. The results are equal.
    """
    cancelled = cancelled or threading.Event()
    mode = inputs["mode"]
    if mode not in SIZING_MODES:
        raise ValueError(f"mode must be one of {', '.join(SIZING_MODES)}")
    if not (0 < inputs["pv_step_kwp"] and 0 < inputs["bess_step_kwh"]):
        raise ValueError("the PV and BESS steps must be positive")
    if inputs["pv_lower_kwp"] > inputs["pv_upper_kwp"] or inputs["bess_lower_kwh"] > inputs["bess_upper_kwh"]:
        raise ValueError("a lower bound lies above its upper bound")

    # The sizing always reads the full demand, PV and EV profile.
    payload, clipped = _payload(profiles_csv, inputs, "battery_ev_pv")
    demand, pv, ev = _system_profiles(payload)
    params = _params_from_request(payload)
    tariff = _tariff_from_request(payload)
    # The sizing engine works with a 1 kWp profile, so the PV column is divided by the PV
    # size it corresponds to.
    if params.pv.size_kwp > 0:
        pv = pv / params.pv.size_kwp
    options = SizingOptions(
        pv_bounds=(inputs["pv_lower_kwp"], inputs["pv_upper_kwp"]),
        bess_bounds=(inputs["bess_lower_kwh"], inputs["bess_upper_kwh"]),
        pv_step=inputs["pv_step_kwp"],
        bess_step=inputs["bess_step_kwh"],
        mode=mode,
        optimize_charging=False,
    )
    tracker = _Tracker(
        report,
        cancelled,
        pv_sizes=0 if mode == "bess" else len(_grid(options.pv_bounds, options.pv_step)),
        bess_sizes=0 if mode == "pv" else len(_grid(options.bess_bounds, options.bess_step)),
        n_warranty=0 if mode == "pv" else int(np.ceil(params.pv.lifetime_years / params.bess.warranty_years)),
        charging=mode != "pv",
    )
    pv_optimizer = tracker.optimizer("pv", options.pv_step)
    bess_optimizer = tracker.optimizer("bess", options.bess_step)
    result = optimize_system(demand, pv, ev, tariff, params, options, pv_optimizer, bess_optimizer)

    if result.bess_units:
        tracker.n_soh = len(result.soh_bess_units)
        tracker.emit("Optimising the night charging on BESS #1", force=True)
        first = result.bess_units[0]
        start = tuple(params.control.charge_fractions)
        tuned = optimize_charge_fractions(
            demand,
            pv * result.pv_size_kwp,
            ev,
            tariff,
            replace(params, bess=replace(params.bess, capacity_kwh=first.capacity_kwh, power_kw=first.power_kw)),
            start=start,
            step=0.5,
            min_step=0.25,
            max_evaluations=CHARGE_EVALUATIONS,
        )
        tracker.done += CHARGE_EVALUATIONS
        if np.allclose(tuned.charge_fractions, start, atol=1e-6):
            tracker.second_pass = False
        else:
            fractions = tuple(tuned.charge_fractions)
            tracker.pass_number, tracker.bess_calls = 2, 0
            # The BESS-only mode sizes the batteries for the PV size found, as the
            # engine's own second pass does.
            again = optimize_system(
                demand,
                pv,
                ev,
                tariff,
                replace(
                    params,
                    pv=replace(params.pv, size_kwp=result.pv_size_kwp),
                    control=replace(params.control, charge_fractions=fractions),
                ),
                replace(options, mode="bess"),
                pv_optimizer,
                bess_optimizer,
            )
            result = replace(
                result,
                bess_units=again.bess_units,
                install_years=again.install_years,
                soh_lifetime_years=again.soh_lifetime_years,
                soh_bess_units=again.soh_bess_units,
                soh_install_years=again.soh_install_years,
                charge_fractions=fractions,
            )

    response = _jsonable(result)
    response["project_npv"] = result.project_npv
    response["project_aroi_pct"] = result.project_aroi_pct
    response["project_npv_soh"] = result.project_npv_soh
    response["project_aroi_soh_pct"] = result.project_aroi_soh_pct
    response["bess_lifetime_years"] = params.bess.warranty_years
    response["inputs"] = inputs
    response["clipped"] = clipped
    return _dumps(_jsonable(response))


@workflow.output_stream
async def run_sizing(
    profiles_csv: str,
    data_resolution_min: int = 30,
    mode: str = "both",
    pv_lower_kwp: float = 1.0,
    pv_upper_kwp: float = 6.0,
    bess_lower_kwh: float = 4.5,
    bess_upper_kwh: float = 13.5,
    pv_step_kwp: float = 0.1,
    bess_step_kwh: float = 0.2,
    pv_size_kwp: float = 3.3,
    pv_cost_gbp_per_kwp: float = 1700.0,
    pv_lifetime_years: float = 30.0,
    bess_capacity_kwh: float = 6.5,
    bess_power_kw: float = 3.3,
    bess_dod_pct: float = 94.5,
    bess_efficiency_pct: float = 90.25,
    bess_warranty_years: float = 10.0,
    bess_price_gbp_per_kwh: float = 1421.0,
    discount_rate_pct: float = 4.0,
    electricity_inflation_pct: float = 4.0,
    bess_price_decline_pct: float = 8.0,
    installation_year: int = 2026,
    night_charge_winter_pct: float = 70.0,
    night_charge_spring_pct: float = 23.0,
    night_charge_summer_pct: float = 0.0,
    night_charge_autumn_pct: float = 45.0,
    tariff: str = "DT",
    standing_charge_p_per_day: float = 14.42,
    export_price_p_per_kwh: float = 11.88,
    export_limit_kw: float = 3.68,
    day_rate_p_per_kwh: float = 39.65,
    night_rate_p_per_kwh: float = 18.95,
    night_start_winter_h: int = 1,
    night_end_winter_h: int = 8,
    night_start_summer_h: int = 2,
    night_end_summer_h: int = 9,
) -> WorkflowStreamOutput[str, float, str, str]:
    r"""Size the PV and the batteries for the largest net present value, streaming progress.

    ``mode`` is ``both`` (a new system, the PV first and then the BESS for each replacement),
    ``pv`` (the battery of the ``bess_*`` parameters stays, and the PV size maximising the
    PV+BESS NPV is sought) or ``bess`` (the PV of ``pv_size_kwp`` stays). A grid search
    covers [``pv_lower_kwp``, ``pv_upper_kwp``] in steps of ``pv_step_kwp`` and
    [``bess_lower_kwh``, ``bess_upper_kwh``] in steps of ``bess_step_kwh``. The battery
    power follows the capacity through the UK market regression

    .. math::

        P = 1.245 + 0.304\,E

    where:

    - :math:`P`: the BESS power in kW
    - :math:`E`: the BESS capacity in kWh

    In the modes that size the PV, the PV column is divided by ``pv_size_kwp`` into a
    per-kWp profile. Two scenarios replace the batteries at the warranty lifetime and at
    each battery's own SoH-based lifetime, and the night-charging shares are tuned on the
    first battery. The module docstring lists the other parameters.

    Items are ``(kind, fraction, message, payload)``. Items of kind ``"progress"`` carry the
    estimated share done and the step in progress. The last item, of kind ``"result"``, carries
    the JSON in ``payload``, with ``pv_size_kwp``, the PV economics, ``bess_units`` and
    ``soh_bess_units`` (size, power, price, lifetime, annual saving, SoH at the end, NPV and
    AROI per battery), their installation years, ``charge_fractions``, the project NPV and
    AROI of both scenarios, and ``inputs``. The defaults take about a minute on the small
    compute class.
    """
    inputs = _inputs(locals())
    loop = asyncio.get_running_loop()
    queue: asyncio.Queue[tuple[float, str] | None] = asyncio.Queue()
    cancelled = threading.Event()

    def report(fraction: float, message: str) -> None:
        loop.call_soon_threadsafe(queue.put_nowait, (fraction, message))

    task = asyncio.ensure_future(asyncio.to_thread(size, profiles_csv, inputs, report, cancelled))
    task.add_done_callback(lambda _: queue.put_nowait(None))
    try:
        yield "progress", 0.0, "Reading the profiles", ""
        while (item := await queue.get()) is not None:
            yield "progress", item[0], item[1], ""
        payload = await task
        yield "progress", 1.0, "Done", ""
        yield "result", 1.0, "Done", payload
    finally:
        if not task.done():
            cancelled.set()
            task.add_done_callback(lambda finished: finished.cancelled() or finished.exception())
