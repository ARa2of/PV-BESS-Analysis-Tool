"""PVGIS client for reliable PV generation profiles.

The JRC PVGIS API (https://re.jrc.ec.europa.eu) provides satellite-derived
irradiance and PV output for Europe.  We query it from the local server (the
API explicitly forbids browser/AJAX calls) and build a *typical year* by
averaging the last few available years, then resample it to the simulation
resolution.

If the network is unavailable the web UI falls back to the built-in
clear-sky model in ``web/app.js``.
"""

from __future__ import annotations

import json
import urllib.parse
import urllib.request

import numpy as np

PVGIS_URL = "https://re.jrc.ec.europa.eu/api/v5_3"
HOURS_PER_YEAR = 8760


def _get_json(url: str, timeout: float) -> dict:
    with urllib.request.urlopen(url, timeout=timeout) as response:  # noqa: S310
        return json.loads(response.read().decode("utf-8"))


def available_years(lat: float, lon: float, timeout: float = 60.0) -> tuple[int, int]:
    """Return the (first, last) year of the radiation database for a point."""
    query = urllib.parse.urlencode(
        {"lat": lat, "lon": lon, "peakpower": 1, "loss": 14, "outputformat": "json"}
    )
    payload = _get_json(f"{PVGIS_URL}/PVcalc?{query}", timeout)
    meteo = payload["inputs"]["meteo_data"]
    return int(meteo["year_min"]), int(meteo["year_max"])


def typical_hourly_power(
    lat: float,
    lon: float,
    kwp: float,
    tilt: float = 35.0,
    azimuth: float = 0.0,
    years: int = 5,
    timeout: float = 120.0,
) -> np.ndarray:
    """Hourly PV power [kW] for a typical year, averaged over recent years.

    Parameters follow PVGIS: ``tilt`` is the inclination from horizontal and
    ``azimuth`` is measured from south (0 = south, 90 = west).
    """
    first_year, last_year = available_years(lat, lon, timeout)
    start = max(first_year, last_year - years + 1)
    query = urllib.parse.urlencode(
        {
            "lat": lat,
            "lon": lon,
            "pvcalculation": 1,
            "peakpower": kwp,
            "loss": 14,
            "angle": tilt,
            "aspect": azimuth,
            "startyear": start,
            "endyear": last_year,
            "outputformat": "json",
        }
    )
    payload = _get_json(f"{PVGIS_URL}/seriescalc?{query}", timeout)
    power_w = np.array([row["P"] for row in payload["outputs"]["hourly"]], dtype=float)

    n_years = power_w.size // HOURS_PER_YEAR
    if n_years < 1:
        raise RuntimeError("PVGIS returned less than one year of data")
    typical = power_w[: n_years * HOURS_PER_YEAR].reshape(n_years, HOURS_PER_YEAR)
    return typical.mean(axis=0) / 1000.0  # kW


def resample_to_resolution(hourly_kw: np.ndarray, resolution_min: int) -> np.ndarray:
    """Repeat hourly values into sub-hourly steps (energy preserving)."""
    if 60 % resolution_min:
        raise ValueError("PVGIS data can only be resampled to divisors of 60 min")
    return np.repeat(hourly_kw, 60 // resolution_min)
