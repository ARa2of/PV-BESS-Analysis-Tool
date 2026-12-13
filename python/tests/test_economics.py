"""Tests for the cost-benefit analysis module."""

import numpy as np
import pytest

from pvbess.economics import (
    _bess_replacement_prices,
    _first_payback,
    _soh_trajectory,
    run_economics,
)
from pvbess.params import BessParams, CbaParams, PvParams


def test_first_payback_found():
    cashflows = np.array([100.0, 100.0, 100.0, 100.0])
    assert _first_payback(cashflows, 250.0) == 3


def test_first_payback_not_found():
    assert _first_payback(np.array([10.0]), 100.0) == float("inf")


def test_first_payback_exact():
    assert _first_payback(np.array([100.0, 100.0]), 200.0) == 2


def test_soh_trajectory_linear():
    soh = _soh_trajectory(0.03, 10)
    assert soh[0] == 1.0
    assert len(soh) == 10
    assert soh[-1] == pytest.approx(1 - 9 * 0.03)


def test_replacement_prices_follow_legacy_off_by_one():
    bess = BessParams(price_gbp_per_kwh=500.0, fixed_price_gbp_per_kwh=0.0)
    cba = CbaParams(bess_price_decline=0.1)
    prices = _bess_replacement_prices(bess, cba, n_units=3, lifetime_years=10)
    assert prices[0] == 500.0
    assert prices[1] == pytest.approx(500.0 * 0.9**9)
    assert prices[2] == pytest.approx(500.0 * 0.9**19)


def test_replacement_prices_single_unit():
    bess = BessParams(price_gbp_per_kwh=500.0, fixed_price_gbp_per_kwh=10.0)
    prices = _bess_replacement_prices(bess, CbaParams(), n_units=1, lifetime_years=10)
    np.testing.assert_allclose(prices, [510.0])


def test_run_economics_smoke():
    result = run_economics(
        bill_base=1000.0,
        bill_old=600.0,
        bill_new=500.0,
        pv=PvParams(),
        bess=BessParams(),
        cba=CbaParams(),
        loss_per_year=0.03,
    )
    assert np.isfinite(result.pv.npv)
    assert np.isfinite(result.bess_warranty.npv)
    assert result.bess_soh.details["lifetime_years"] > result.bess_warranty.details[
        "lifetime_years"
    ]
    assert result.pv_bess_warranty.details["n_bess"] >= 1
