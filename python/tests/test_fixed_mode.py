"""Tests for the corrected behaviour (``ModelOptions.fixed()``)."""

import numpy as np
import pytest

from pvbess.billing import compute_bills
from pvbess.control import _season_charge_fractions, simulate_dispatch
from pvbess.economics import _bess_replacement_prices, run_economics
from pvbess.params import BessParams, CbaParams, ControlParams, ModelOptions, PvParams
from pvbess.tariffs import Tariff

FRACTIONS = (0.7, 0.23, 0.0, 0.45)  # winter, spring, summer, autumn


def test_fixed_export_is_clipped_not_dropped():
    n = 48
    demand = np.ones(n)
    pv = np.full(n, 11.0)
    charge = np.zeros(n)
    legacy = compute_bills(demand, pv, np.zeros(n), charge, charge, Tariff.flat(), 30)
    fixed = compute_bills(
        demand, pv, np.zeros(n), charge, charge, Tariff.flat(), 30, legacy_export=False
    )
    # Legacy drops the whole interval -> only the standing charge remains.
    assert legacy.bill_pv_no_bess == pytest.approx(0.22)
    # Fixed clips at 3.68 kW: 3.68 kW * 24 h * 5 p/kWh = 441.6 p of income.
    assert fixed.bill_pv_no_bess == pytest.approx(-4.20, abs=0.01)
    # Net export is 10 kW, so 6.32 kW is curtailed for 24 h.
    assert fixed.curtailed_without_bess_kwh == pytest.approx(
        (10.0 - 3.68) * 24.0, rel=1e-9
    )


def test_fixed_seasons_follow_calendar_months():
    legacy = _season_charge_fractions(FRACTIONS, 365, legacy=True)
    fixed = _season_charge_fractions(FRACTIONS, 365, legacy=False)

    # Day 240 (28 August): legacy already calls it autumn, fixed is summer.
    assert legacy[239] == FRACTIONS[3]
    assert fixed[239] == FRACTIONS[2]
    # Day 151 (31 May): legacy already calls it summer, fixed is spring.
    assert legacy[150] == FRACTIONS[2]
    assert fixed[150] == FRACTIONS[1]
    # 1 March is spring for both, 1 December winter for both.
    assert legacy[59] == fixed[59] == FRACTIONS[1]
    assert legacy[335] == fixed[335] == FRACTIONS[0]


def test_fixed_seasons_handle_leap_year():
    fixed = _season_charge_fractions(FRACTIONS, 366, legacy=False)
    # In a leap year, 1 March is day 61 (index 60) and still spring.
    assert fixed[59] == FRACTIONS[0]  # 29 February
    assert fixed[60] == FRACTIONS[1]  # 1 March


def test_fixed_night_charge_delivers_planned_energy():
    n = 48
    demand = np.full(n, 2.0)
    zeros = np.zeros(n)
    control = ControlParams(pth_discharge=100.0)  # no discharge during the test
    legacy = simulate_dispatch(
        demand, zeros, zeros, BessParams(), control, Tariff.tide(), 30,
        ModelOptions.legacy(),
    )
    fixed = simulate_dispatch(
        demand, zeros, zeros, BessParams(), control, Tariff.tide(), 30,
        ModelOptions.fixed(),
    )
    legacy_energy = legacy.charge_kw.sum() / 2  # tau = 2 samples per hour
    fixed_energy = fixed.charge_kw.sum() / 2
    assert legacy_energy > 0
    assert fixed_energy == pytest.approx(legacy_energy * 10 / 11, rel=1e-9)


def test_fixed_replacement_prices_use_exact_years():
    bess = BessParams(price_gbp_per_kwh=500.0, fixed_price_gbp_per_kwh=0.0)
    cba = CbaParams(bess_price_decline=0.1)
    prices = _bess_replacement_prices(
        bess, cba, n_units=3, lifetime_years=10, legacy=False
    )
    assert prices[0] == pytest.approx(500.0)
    assert prices[1] == pytest.approx(500.0 * 0.9**10)
    assert prices[2] == pytest.approx(500.0 * 0.9**20)


def test_fixed_dispatch_conserves_energy():
    rng = np.random.default_rng(1)
    n = 48 * 30
    demand = rng.uniform(0.2, 2.0, n)
    pv = np.clip(rng.normal(1.0, 1.5, n), 0, None)
    zeros = np.zeros(n)
    bess = BessParams()
    eff = bess.system_efficiency

    spills = {}
    for name, options in (("legacy", ModelOptions.legacy()), ("fixed", ModelOptions.fixed())):
        result = simulate_dispatch(
            demand, pv, zeros, bess, ControlParams(), Tariff.economy7(), 30, options
        )
        stored = result.charge_kw.sum() * 0.5 * eff - result.discharge_kw.sum() * 0.5 / eff
        soc_change = (result.soc[-1] - result.soc[0]) * bess.capacity_kwh
        spills[name] = stored - soc_change

    # Corrected mode never delivers more energy than the battery holds.
    assert spills["fixed"] >= -1e-6

    # loss such that the SoH-based lifetime is exactly 15 years and the PV
    # lifetime (30) is an exact multiple -> the legacy code gives the last
    # BESS period zero years; the fix gives it a full period.
    loss = 0.4 / 14  # SoH reaches 60% after 14 years of decline -> 15 years
    args = dict(
        bill_base=1000.0,
        bill_old=600.0,
        bill_new=500.0,
        pv=PvParams(),
        bess=BessParams(),
        cba=CbaParams(),
        loss_per_year=loss,
    )
    legacy = run_economics(**args, options=ModelOptions.legacy())
    fixed = run_economics(**args, options=ModelOptions.fixed())
    assert legacy.bess_soh.details["lifetime_years"] == 15
    assert fixed.pv_bess_soh.npv > legacy.pv_bess_soh.npv
