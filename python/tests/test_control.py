"""Tests for the BESS dispatch simulation."""

import numpy as np

from pvbess.control import simulate_dispatch
from pvbess.params import BessParams, ControlParams
from pvbess.tariffs import Tariff


def _run(demand, pv, ev=None, tariff=None, control=None, bess=None):
    ev = np.zeros_like(demand) if ev is None else ev
    return simulate_dispatch(
        np.asarray(demand, dtype=float),
        np.asarray(pv, dtype=float),
        np.asarray(ev, dtype=float),
        bess or BessParams(),
        control or ControlParams(),
        tariff or Tariff.flat(),
        30,
    )


def test_soc_stays_within_bounds():
    rng = np.random.default_rng(0)
    n = 48 * 30
    demand = rng.uniform(0, 2, n)
    pv = rng.uniform(0, 8, n)
    result = _run(demand, pv, tariff=Tariff.tide())
    b = BessParams()
    assert result.soc.min() >= b.soc_min - 1e-9
    assert result.soc.max() <= b.soc_max + 1e-9


def test_no_battery_action_without_headroom():
    # Demand is always positive and SoC starts at its minimum -> no discharge.
    result = _run(np.ones(48), np.zeros(48))
    assert np.allclose(result.discharge_kw, 0.0)
    assert np.allclose(result.charge_kw, 0.0)


def test_charge_on_pv_surplus_and_discharge_later():
    pv = np.zeros(96)
    pv[24:36] = 4.0  # surplus in the middle of the day
    demand = np.ones(96)
    result = _run(demand, pv)
    assert result.charge_kw.max() > 0
    assert result.discharge_kw.max() > 0


def test_power_rating_respected():
    pv = np.full(96, 10.0)
    demand = np.zeros(96)
    bess = BessParams(power_kw=2.0)
    result = _run(demand, pv, bess=bess)
    assert result.charge_kw.max() <= 2.0 + 1e-9


def test_net_power_is_demand_minus_pv():
    demand = np.ones(48) * 1.0
    pv = np.ones(48) * 0.5
    result = _run(demand, pv)
    np.testing.assert_allclose(result.net_power_kw, np.full(48, 0.5))
