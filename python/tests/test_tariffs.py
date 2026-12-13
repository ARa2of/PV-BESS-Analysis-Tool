"""Tests for the tariff profiles."""

import numpy as np
import pytest

from pvbess.tariffs import Tariff


def test_presets_have_24_hourly_prices():
    for name in ("FT", "DT", "TT"):
        tariff = Tariff.from_name(name)
        assert len(tariff.hourly_prices_p_per_kwh) == 24


def test_price_profile_is_repeated_to_resolution():
    tariff = Tariff.tide()
    profile = tariff.price_profile(2)
    assert profile.shape == (48,)
    # first hour (two samples) uses the low rate
    np.testing.assert_allclose(profile[:2], 7.91)
    # hour starting at index 6 (07:00) is the medium rate
    np.testing.assert_allclose(profile[12:14], 16.27)


def test_tide_profile_matches_legacy_layout():
    tariff = Tariff.tide()
    expected = (
        (7.91,) * 6 + (16.27,) * 10 + (32.55,) * 3 + (16.27,) * 4 + (7.91,)
    )
    assert tariff.hourly_prices_p_per_kwh == expected


def test_flat_tariff_disables_arbitrage():
    assert Tariff.flat().arbitrage_enabled is False
    assert Tariff.economy7().arbitrage_enabled is True


def test_unknown_tariff_raises():
    with pytest.raises(ValueError):
        Tariff.from_name("XX")


def test_invalid_profile_length_raises():
    with pytest.raises(ValueError):
        Tariff(
            name="X",
            standing_charge_p_per_day=1.0,
            export_price_p_per_kwh=1.0,
            export_limit_kw=1.0,
            hourly_prices_p_per_kwh=(1.0,) * 23,
            low_tariff_start_hour=0,
            low_tariff_end_hour=1,
            arbitrage_enabled=False,
        )
