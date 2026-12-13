"""Tests for the night-charging fraction optimisation."""

import numpy as np

from pvbess.params import SimulationParams
from pvbess.sizing import optimize_charge_fractions
from pvbess.tariffs import Tariff


def _profile(days: int = 14):
    n = days * 48
    t = np.arange(n)
    demand = 0.6 + 0.5 * np.sin(2 * np.pi * t / 48) ** 2
    pv = np.clip(2.5 * np.sin(2 * np.pi * ((t % 48) - 12) / 24), 0, None)
    ev = np.zeros(n)
    return demand, pv, ev


def test_optimizer_never_worse_than_start():
    demand, pv, ev = _profile()
    result = optimize_charge_fractions(
        demand, pv, ev, Tariff.economy7(), SimulationParams(),
        max_evaluations=40, min_step=0.2,
    )
    assert result.npv >= result.baseline_npv - 1e-6
    assert len(result.charge_fractions) == 4
    assert all(0.0 <= f <= 1.0 for f in result.charge_fractions)
    assert result.evaluations <= 40


def test_optimizer_respects_a_custom_start():
    demand, pv, ev = _profile()
    start = (0.0, 0.0, 0.0, 0.0)
    result = optimize_charge_fractions(
        demand, pv, ev, Tariff.economy7(), SimulationParams(),
        start=start, max_evaluations=24, min_step=0.25,
    )
    # Baseline is the no-arbitrage case; the search can only improve it.
    assert result.npv >= result.baseline_npv - 1e-6
