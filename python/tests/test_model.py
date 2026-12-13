"""Tests for the high-level PVBT orchestration."""

import numpy as np
import pytest

from pvbess.model import run_pvbt
from pvbess.params import SimulationParams
from pvbess.tariffs import Tariff


def test_run_pvbt_rejects_mismatched_resolution():
    demand = np.ones(100)
    zeros = np.zeros(100)
    with pytest.raises(ValueError, match="resolution"):
        run_pvbt(
            demand,
            zeros,
            zeros,
            Tariff.flat(),
            SimulationParams(data_resolution_min=10),
        )


def test_run_pvbt_returns_all_sections():
    rng = np.random.default_rng(0)
    n = 48  # one day at 30 min
    demand = rng.uniform(0.2, 1.5, n)
    pv = np.clip(rng.normal(0.5, 1.0, n), 0, None)
    ev = np.zeros(n)
    results = run_pvbt(demand, pv, ev, Tariff.tide(), SimulationParams())

    assert results.n_days == 1
    assert results.tau == 2.0
    assert results.dispatch.soc.size == n + 1
    assert 0.0 <= results.degradation.soh <= 1.0
    billing = results.billing
    assert billing.bill_no_pv_no_bess > 0
    assert 0 <= billing.self_consumption_without_bess_pct <= 100
    for cba in (
        results.economics.pv,
        results.economics.bess_warranty,
        results.economics.bess_soh,
        results.economics.pv_bess_warranty,
        results.economics.pv_bess_soh,
    ):
        assert np.isfinite(cba.npv)
