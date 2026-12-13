"""Tests for the optional multi-year simulation with capacity fade."""

import numpy as np

from pvbess.multiyear import simulate_multi_year
from pvbess.params import SimulationParams
from pvbess.tariffs import Tariff


def _profile(days: int = 7):
    n = days * 48
    t = np.arange(n)
    demand = 0.4 + 0.4 * np.sin(2 * np.pi * t / 48) ** 2
    pv = np.clip(2.0 * np.sin(2 * np.pi * ((t % 48) - 12) / 24), 0, None)
    ev = np.zeros(n)
    return demand, pv, ev


def test_multi_year_structure_and_monotonic_soh():
    demand, pv, ev = _profile()
    result = simulate_multi_year(
        demand, pv, ev, Tariff.economy7(), SimulationParams(), max_years=4
    )
    assert result.years == 4
    assert result.soh_end_of_year.size == 4
    assert result.annual_savings.size == 4
    assert np.all(np.diff(result.soh_end_of_year) < 0)
    assert np.all(np.diff(result.capacity_start_of_year) < 0)
    assert np.isfinite(result.npv)
    assert result.capex > 0


def test_multi_year_stops_at_min_soh():
    demand, pv, ev = _profile()
    params = SimulationParams()
    result = simulate_multi_year(
        demand, pv, ev, Tariff.economy7(), params, max_years=30
    )
    if result.reached_min_soh:
        assert result.soh_end_of_year[-1] <= params.bess.soh_min
        assert result.lifetime_years == result.years
    else:
        assert result.years == 30


def test_multi_year_fits_are_consistent():
    demand, pv, ev = _profile()
    result = simulate_multi_year(
        demand, pv, ev, Tariff.economy7(), SimulationParams(), max_years=3
    )
    interest = SimulationParams().cba.interest_rate
    discounted = result.annual_savings / (1 + interest) ** np.arange(result.years)
    assert result.total_savings == pytest_approx(discounted.sum())
    assert result.npv == pytest_approx(discounted.sum() - result.capex)


def pytest_approx(value):
    import pytest

    return pytest.approx(value, rel=1e-9)
