"""Tests for the three sizing modes (PV+BESS, PV only, BESS only)."""

import numpy as np

from pvbess.params import BessParams, CbaParams, SimulationParams
from pvbess.sizing import SizingOptions, optimize_system
from pvbess.tariffs import Tariff


def _profile(days: int = 7):
    n = days * 48
    t = np.arange(n)
    demand = 0.6 + 0.5 * np.sin(2 * np.pi * t / 48) ** 2
    pv_per_kwp = np.clip(2.5 * np.sin(2 * np.pi * ((t % 48) - 12) / 24), 0, None)
    ev = np.zeros(n)
    return demand, pv_per_kwp, ev


def _params() -> SimulationParams:
    return SimulationParams(
        bess=BessParams(
            dod=0.95, price_gbp_per_kwh=1207.85, fixed_price_gbp_per_kwh=213.15
        ),
        cba=CbaParams(
            interest_rate=0.04, electricity_inflation=0.04, bess_price_decline=0.08
        ),
    )


def _options(mode: str) -> SizingOptions:
    return SizingOptions(
        pv_bounds=(2.0, 3.0),
        bess_bounds=(4.5, 6.5),
        pv_step=0.5,
        bess_step=1.0,
        mode=mode,
    )


def test_pv_only_mode_sizes_pv_without_bess_units():
    demand, pv, ev = _profile()
    result = optimize_system(
        demand, pv, ev, Tariff.economy7(), _params(), _options("pv")
    )
    assert result.mode == "pv"
    assert 2.0 <= result.pv_size_kwp <= 3.0
    assert result.bess_units == []
    assert result.soh_bess_units == []


def test_bess_only_mode_keeps_the_pv_size():
    demand, pv, ev = _profile()
    params = _params()
    result = optimize_system(
        demand, pv, ev, Tariff.economy7(), params, _options("bess")
    )
    assert result.mode == "bess"
    assert result.pv_size_kwp == params.pv.size_kwp
    assert len(result.bess_units) == 3
    assert len(result.soh_bess_units) >= 1


def test_both_mode_sizes_pv_and_bess():
    demand, pv, ev = _profile()
    result = optimize_system(
        demand, pv, ev, Tariff.economy7(), _params(), _options("both")
    )
    assert result.mode == "both"
    assert 2.0 <= result.pv_size_kwp <= 3.0
    assert len(result.bess_units) == 3
    assert len(result.charge_fractions) == 4


def test_invalid_mode_is_rejected():
    demand, pv, ev = _profile()
    options = SizingOptions(mode="nonsense")
    try:
        optimize_system(demand, pv, ev, Tariff.economy7(), _params(), options)
    except ValueError as exc:
        assert "mode" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("expected a ValueError")
