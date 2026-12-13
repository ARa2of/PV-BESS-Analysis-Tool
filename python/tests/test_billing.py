"""Tests for the billing module."""

import numpy as np

from pvbess.billing import compute_bills, matlab_round
from pvbess.tariffs import Tariff


def test_matlab_round_half_away_from_zero():
    values = np.array([2.5, -2.5, 2.4, -2.4])
    np.testing.assert_allclose(matlab_round(values), [3.0, -3.0, 2.0, -2.0])
    np.testing.assert_allclose(matlab_round(np.array([4.204]), 2), [4.2])


def _one_day(demand, pv):
    n = 48
    return compute_bills(
        np.asarray(demand, dtype=float),
        np.asarray(pv, dtype=float),
        np.zeros(n),
        np.zeros(n),
        np.zeros(n),
        Tariff.flat(),
        30,
    )


def test_bill_without_pv_or_bess():
    # 1 kW for one day at 16.6 p/kWh + 22 p standing charge
    result = _one_day(np.ones(48), np.zeros(48))
    expected = (48 * 1.0 * 0.5 * 16.6) / 100 + 0.22  # 4.204 -> rounded 4.20
    assert result.bill_no_pv_no_bess == 4.20
    assert result.bill_pv_no_bess == 4.20
    assert abs(expected - 4.204) < 1e-9


def test_bill_with_pv_export():
    # 1 kW demand, 2 kW PV -> 1 kW export for the whole day
    result = _one_day(np.ones(48), np.full(48, 2.0))
    # import is zero, export 24 kWh at 5 p/kWh -> -1.20 GBP + 0.22 standing
    assert result.bill_pv_no_bess == -0.98
    # PV self-consumption: half the generated energy is consumed
    assert abs(result.self_consumption_without_bess_pct - 50.0) < 1e-9
    # Demand is fully covered
    assert abs(result.self_sufficiency_without_bess_pct - 100.0) < 1e-9


def test_export_limit_is_enforced():
    # 10 kW export is far above the 3.68 kW limit -> dropped by billing
    result = _one_day(np.ones(48), np.full(48, 11.0))
    assert result.exported_without_bess_kwh == 0.0
    # only the standing charge remains
    assert result.bill_pv_no_bess == 0.22
    # curtailment reports the excess above the limit
    assert result.curtailed_without_bess_kwh > 0.0


def test_bess_reduces_bill():
    n = 48
    demand = np.ones(n)
    charge = np.zeros(n)
    discharge = np.zeros(n)
    discharge[24:] = 1.0  # battery supplies the demand in the evening
    tariff = Tariff.flat()
    without = compute_bills(demand, np.zeros(n), np.zeros(n), charge, discharge * 0, tariff, 30)
    with_bess = compute_bills(demand, np.zeros(n), np.zeros(n), charge, discharge, tariff, 30)
    assert with_bess.bill_pv_bess < without.bill_pv_bess
