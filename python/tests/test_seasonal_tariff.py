"""Tests for seasonal (summer/winter) low-tariff windows."""

import numpy as np

from pvbess.control import simulate_dispatch
from pvbess.params import BessParams, ControlParams, ModelOptions
from pvbess.tariffs import Tariff, window_mask


def _economy7_seasonal() -> Tariff:
    # Power NI Economy 7: 39.65/18.95 p/kWh, winter 01:00-08:00, summer 02:00-09:00.
    prices = tuple(18.95 if 1 <= h < 8 else 39.65 for h in range(24))
    return Tariff(
        name="DT",
        standing_charge_p_per_day=14.42,
        export_price_p_per_kwh=5.0,
        export_limit_kw=3.68,
        hourly_prices_p_per_kwh=prices,
        low_tariff_start_hour=1,
        low_tariff_end_hour=8,
        arbitrage_enabled=True,
        low_tariff_start_hour_summer=2,
        low_tariff_end_hour_summer=9,
    )


def test_window_mask_supports_midnight_wrap():
    hours = np.arange(24)
    mask = window_mask(hours, 22, 6)
    assert mask[22] and mask[23] and mask[0] and mask[5]
    assert not mask[6] and not mask[21]


def test_window_mask_empty_when_start_equals_end():
    assert not window_mask(np.arange(24), 3, 3).any()


def test_low_tariff_window_switches_by_season():
    tariff = _economy7_seasonal()
    assert tariff.low_tariff_window(15) == (1, 8)  # January
    assert tariff.low_tariff_window(200) == (2, 9)  # July
    assert tariff.low_tariff_window(300) == (1, 8)  # November


def test_daily_price_profile_uses_summer_window():
    tariff = _economy7_seasonal()
    tau = 2
    winter = tariff.daily_price_profile(tau, 15)
    summer = tariff.daily_price_profile(tau, 200)

    # 01:00-02:00 is night in winter but already day in summer.
    assert winter[1 * tau] == 18.95
    assert summer[1 * tau] == 39.65
    # 08:00-09:00 is day in winter but night in summer.
    assert winter[8 * tau] == 39.65
    assert summer[8 * tau] == 18.95


def test_profile_is_legacy_without_summer_window():
    tariff = Tariff.economy7()
    np.testing.assert_allclose(
        tariff.daily_price_profile(2, 200), tariff.price_profile(2)
    )


def test_control_uses_the_summer_window():
    n_days = 365
    n = n_days * 48
    demand = np.full(n, 2.0)
    zeros = np.zeros(n)
    result = simulate_dispatch(
        demand,
        zeros,
        zeros,
        BessParams(),
        ControlParams(),
        _economy7_seasonal(),
        30,
        ModelOptions.fixed(),
    )

    def charge(day: int, hour: int) -> float:
        return result.charge_kw[day * 48 + hour * 2]

    assert charge(0, 1) > 0  # 1 January, 01:00-01:30 -> winter window
    assert charge(99, 1) == 0  # April, 01:00-01:30 -> outside the summer window
    assert charge(99, 3) > 0  # April, 03:00-03:30 -> inside the summer window
