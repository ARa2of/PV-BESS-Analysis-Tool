"""Tests for the PVGIS client (network mocked)."""

import json

import numpy as np
import pytest

from pvbess import pvgis


class _FakeResponse:
    def __init__(self, payload: dict):
        self._payload = payload

    def read(self) -> bytes:
        return json.dumps(self._payload).encode()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def test_resample_to_resolution():
    hourly = np.array([0.0, 1.0, 2.0])
    np.testing.assert_allclose(
        pvgis.resample_to_resolution(hourly, 30), [0, 0, 1, 1, 2, 2]
    )
    np.testing.assert_allclose(pvgis.resample_to_resolution(hourly, 60), hourly)
    with pytest.raises(ValueError):
        pvgis.resample_to_resolution(hourly, 7)


def test_typical_hourly_power_averages_years(monkeypatch):
    calls: list[str] = []

    def fake_urlopen(url, timeout):
        calls.append(url)
        if "PVcalc" in url:
            return _FakeResponse(
                {"inputs": {"meteo_data": {"year_min": 2010, "year_max": 2014}}}
            )
        rows = [{"P": 1000.0}] * 8760 + [{"P": 3000.0}] * 8760
        return _FakeResponse({"outputs": {"hourly": rows}})

    monkeypatch.setattr(pvgis.urllib.request, "urlopen", fake_urlopen)
    power = pvgis.typical_hourly_power(54.6, -5.93, kwp=1.0, years=5)

    assert power.size == 8760
    np.testing.assert_allclose(power, 2.0)  # mean of 1 kW and 3 kW years
    assert "startyear=2010" in calls[1]
    assert "endyear=2014" in calls[1]


def test_incomplete_year_is_rejected(monkeypatch):
    def fake_urlopen(url, timeout):
        if "PVcalc" in url:
            return _FakeResponse(
                {"inputs": {"meteo_data": {"year_min": 2010, "year_max": 2011}}}
            )
        return _FakeResponse({"outputs": {"hourly": [{"P": 1.0}] * 100}})

    monkeypatch.setattr(pvgis.urllib.request, "urlopen", fake_urlopen)
    with pytest.raises(RuntimeError):
        pvgis.typical_hourly_power(54.6, -5.93, kwp=1.0)
