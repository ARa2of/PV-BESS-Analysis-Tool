r"""One year of household power for the PV-BESS Tool: generated, uploaded or resampled.

A profile holds three columns of power in kW (household demand, PV generation and EV
charging) sampled at a fixed resolution of 10, 30 or 60 minutes. The generators are
ports of the ones in the PV-BESS Tool web app (``python/pvbess/webui/app.js`` in the
original repository). They use the same seeded random sequence, so equal inputs and
seeds draw the same profile in both tools.

The energy of a column follows from its power samples:

.. math::

    E = \Delta t \sum_{k=1}^{N} P_k

where:

- :math:`E`: the energy over the profile in kWh
- :math:`\Delta t`: the resolution in hours, that is the minutes per step over 60
- :math:`P_k`: the power of step :math:`k` in kW
- :math:`N`: the number of steps, 365 days times the steps per day for a generated year
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass, replace
from typing import Callable

import numpy as np

#: Data resolutions the tool accepts, in minutes per step.
RESOLUTIONS = (10, 30, 60)

#: Kinds of column in a profile, in file order.
KINDS = ("demand", "pv", "ev")

#: Monthly clearness for the UK, the share of the clear-sky irradiance that reaches the
#: ground, calibrated for annual yields of 850 to 1000 kWh/kWp.
MONTHLY_CLEARNESS = (0.35, 0.41, 0.50, 0.60, 0.66, 0.68, 0.66, 0.63, 0.55, 0.44, 0.35, 0.30)

#: Dwelling factors of the demand estimate and of the electric heating share.
HOUSE_TYPES = {
    "apartment": {"label": "Apartment / flat", "demand": 0.85, "heating": 0.6},
    "terrace": {"label": "Terraced", "demand": 0.95, "heating": 0.85},
    "semi": {"label": "Semi-detached", "demand": 1.0, "heating": 1.0},
    "detached": {"label": "Detached", "demand": 1.15, "heating": 1.25},
    "bungalow": {"label": "Bungalow", "demand": 1.05, "heating": 1.1},
}

#: Heating options of the demand generator.
HEATING = {"none": "None electric", "heatpump": "Heat pump", "resistive": "Electric resistive"}

#: Coordinates of the PV generator's cities, as (latitude, longitude) in degrees.
UK_CITIES = {
    "Belfast": (54.60, -5.93),
    "London": (51.51, -0.13),
    "Edinburgh": (55.95, -3.19),
    "Cardiff": (51.48, -3.18),
    "Manchester": (53.48, -2.24),
    "Glasgow": (55.86, -4.25),
    "Plymouth": (50.38, -4.14),
    "Norwich": (52.63, 1.30),
}

#: Miles an EV drives per kWh, a fixed assumption because drivers rarely know it.
EV_EFFICIENCY_MI_PER_KWH = 3.5

_MASK = 0xFFFFFFFF
_MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)


# ------------------------------------------------------------------ random numbers
def _imul(a: int, b: int) -> int:
    return (a * b) & _MASK


def mulberry32(seed: float) -> Callable[[], float]:
    """The web app's seeded generator of uniform numbers in [0, 1), bit for bit."""
    state = int(seed) & _MASK

    def draw() -> float:
        nonlocal state
        state = (state + 0x6D2B79F5) & _MASK
        t = _imul(state ^ (state >> 15), 1 | state)
        t = ((t + _imul(t ^ (t >> 7), 61 | t)) & _MASK) ^ t
        return ((t ^ (t >> 14)) & _MASK) / 4294967296

    return draw


def steps_per_day(resolution: int) -> int:
    """Samples per day at ``resolution`` minutes per step."""
    return round(24 * 60 / resolution)


def _month_of_day() -> np.ndarray:
    """The month (1 to 12) of days 1 to 365 of a non-leap year."""
    return np.repeat(np.arange(1, 13), _MONTH_DAYS)


# ---------------------------------------------------------------------- generators
def estimate_annual_demand(occupants: int, house_type: str, heating: str) -> int:
    r"""A household's annual electricity use in kWh, rounded to 10 kWh:

    .. math::

        E_a = (900 + 950\,n)\,f_d + H\,f_h

    where:

    - :math:`n`: the number of occupants
    - :math:`f_d`, :math:`f_h`: the dwelling's demand and heating factors (``HOUSE_TYPES``)
    - :math:`H`: 2,800 kWh for a heat pump, 2,200 kWh for resistive heating, 0 without electric heating
    """
    kind = HOUSE_TYPES[house_type]
    estimate = (900 + 950 * occupants) * kind["demand"]
    if heating == "heatpump":
        estimate += 2800 * kind["heating"]
    if heating == "resistive":
        estimate += 2200 * kind["heating"]
    return int(math.floor(estimate / 10 + 0.5) * 10)


def household_demand(
    annual_kwh: float, occupants: int, heating: str, seed: int, resolution: int
) -> np.ndarray:
    r"""A typical UK household's demand in kW over 365 days, scaled to ``annual_kwh``.

    The shape adds a base load to Gaussian morning and evening peaks (later at weekends),
    a midday bump at weekends and an early heating peak if the heating is electric. A
    seasonal cosine and a random daily factor multiply it:

    .. math::

        P(d, h) = \left[b + 0.85\,g_m + (1.2 + 0.12\,n)\,g_e + w_d\,0.35\,g_{13.5} + \beta\,g_6\right]
        \left[1 + A\cos\frac{2\pi(d - 15)}{365}\right] \epsilon_d

    where:

    - :math:`d`: the day of the year, from 1
    - :math:`h`: the hour of the step's midpoint
    - :math:`b = 0.12 + 0.04\,n`: the base load for :math:`n` occupants
    - :math:`g_m`, :math:`g_e`: Gaussian peaks centred at 7.2 h (8.0 h at weekends) and 19 h (19.4 h at weekends)
    - :math:`w_d`: 1 on weekends, 0 on weekdays
    - :math:`g_{13.5}`, :math:`g_6`: Gaussian peaks at 13.5 h and 6 h
    - :math:`\beta`: 0.3 with electric heating, 0 without
    - :math:`A`: 0.55 for a heat pump, 0.45 for resistive heating, 0.28 without electric heating
    - :math:`\epsilon_d`: a uniform random factor in [0.8, 1.2), one per day, drawn from ``seed``
    """
    if heating not in HEATING:
        raise ValueError(f"heating must be one of {', '.join(HEATING)}")
    draw = mulberry32(seed)
    per_day = steps_per_day(resolution)
    amplitude = 0.55 if heating == "heatpump" else 0.45 if heating == "resistive" else 0.28
    boost = 0.0 if heating == "none" else 0.3

    day = np.arange(365)[:, None]
    weekend = (day % 7 >= 5).astype(float)
    season = 1 + amplitude * np.cos(2 * np.pi * (day + 1 - 15) / 365)
    noise = np.array([0.8 + 0.4 * draw() for _ in range(365)])[:, None]
    h = (np.arange(per_day)[None, :] + 0.5) * resolution / 60

    morning = np.exp(-0.5 * ((h - (7.2 + weekend * 0.8)) / 1.1) ** 2)
    evening = np.exp(-0.5 * ((h - (19 + weekend * 0.4)) / 1.9) ** 2)
    midday = weekend * 0.35 * np.exp(-0.5 * ((h - 13.5) / 2.5) ** 2)
    morning_heat = boost * np.exp(-0.5 * ((h - 6) / 1.5) ** 2)
    base = 0.12 + 0.04 * occupants
    values = (
        (base + 0.85 * morning + (1.2 + 0.12 * occupants) * evening + midday + morning_heat)
        * season
        * noise
    ).ravel()
    total = values.sum() * (resolution / 60)
    return values * (annual_kwh / total)


def pv_generation(
    lat: float, lon: float, kwp: float, tilt: float, azimuth: float, resolution: int
) -> np.ndarray:
    r"""PV output in kW over 365 days from a clear-sky model scaled by the UK's clearness.

    The global and direct clear-sky irradiances follow Haurwitz and the air-mass
    attenuation of Meinel and Meinel, the diffuse sky is isotropic (Liu and Jordan), and
    the ground reflects 20 %:

    .. math::

        P = 0.8\,\frac{G_{poa}}{1000}\,P_{peak},
        \qquad
        G_{poa} = I_{bn}\max(\cos\theta, 0) + I_d\,\frac{1 + \cos\beta}{2} + 0.2\,I_g\,\frac{1 - \cos\beta}{2}

    where:

    - :math:`P_{peak}`: the array's rating ``kwp``
    - :math:`I_g = k_t \cdot 1098 \sin\alpha\, e^{-0.059/\sin\alpha}`: the global horizontal irradiance in W/m²
    - :math:`I_{bn} = k_t \cdot 1367 \cdot 0.7^{m^{0.678}}`: the direct normal irradiance, with air mass :math:`m = 1/\max(\sin\alpha, 0.05)`
    - :math:`I_d = \max(I_g - I_{bn}\sin\alpha, 0)`: the diffuse horizontal irradiance
    - :math:`\alpha`: the solar altitude, with no output below :math:`\sin\alpha = 0.03`
    - :math:`\theta`: the angle of incidence on a plane of tilt :math:`\beta` and azimuth ``azimuth`` (0 south, 90 west)
    - :math:`k_t`: the month's clearness, times a cloudiness factor that falls 2 % per degree of latitude north of 51.5°, times a deterministic day-to-day factor in [0.45, 1.55), capped at 0.98
    """
    rad = math.pi / 180
    per_day = steps_per_day(resolution)
    tilt_r, az_r, lat_r = tilt * rad, azimuth * rad, lat * rad
    latitude_factor = 1 - 0.02 * max(0.0, lat - 51.5)

    day = np.arange(365)
    decl = (23.45 * rad * np.sin(2 * np.pi * (284 + day + 1) / 365))[:, None]
    noise = np.sin((day + 1) * 12.9898 + lat * 78.233 + lon * 37.719) * 43758.5453
    day_factor = 0.45 + 1.1 * (noise - np.floor(noise))
    clearness = np.asarray(MONTHLY_CLEARNESS)[_month_of_day() - 1]
    kt = np.minimum(0.98, clearness * latitude_factor * day_factor)[:, None]

    hour = (np.arange(per_day) + 0.5) * resolution / 60
    omega = ((hour + lon / 15 - 12) * 15 * rad)[None, :]
    sin_alt = math.sin(lat_r) * np.sin(decl) + math.cos(lat_r) * np.cos(decl) * np.cos(omega)
    up = sin_alt > 0.03
    safe = np.where(up, sin_alt, 1.0)

    air_mass = 1 / np.maximum(safe, 0.05)
    dni = kt * (1367 * np.power(0.7, np.power(air_mass, 0.678)))
    ghi = kt * (1098 * safe * np.exp(-0.059 / safe))
    dhi = np.maximum(ghi - dni * safe, 0)
    cos_inc = (
        np.sin(decl) * math.sin(lat_r) * math.cos(tilt_r)
        - np.sin(decl) * math.cos(lat_r) * math.sin(tilt_r) * math.cos(az_r)
        + np.cos(decl) * math.cos(lat_r) * math.cos(tilt_r) * np.cos(omega)
        + np.cos(decl) * math.sin(lat_r) * math.sin(tilt_r) * math.cos(az_r) * np.cos(omega)
        + np.cos(decl) * math.sin(tilt_r) * math.sin(az_r) * np.sin(omega)
    )
    poa = (
        dni * np.maximum(cos_inc, 0)
        + (dhi * (1 + math.cos(tilt_r))) / 2
        + (ghi * 0.2 * (1 - math.cos(tilt_r))) / 2
    )
    return np.where(up, (poa / 1000) * kwp * 0.8, 0.0).ravel()


def ev_sessions(miles_per_week: float, home_share_pct: float, battery_kwh: float) -> tuple[float, float, float]:
    """Weekly home charging in kWh, energy per session in kWh and sessions per week.

    A session delivers at most half the car's battery, and the weekly mileage sets the
    energy at 3.5 mi/kWh.
    """
    weekly_home = (miles_per_week / EV_EFFICIENCY_MI_PER_KWH) * (home_share_pct / 100)
    session_energy = min(battery_kwh * 0.5, weekly_home)
    sessions = weekly_home / session_energy if session_energy > 0 else 0.0
    return weekly_home, session_energy, sessions


def ev_charging(
    charger_kw: float,
    sessions_per_week: float,
    energy_per_session: float,
    arrival_hour: float,
    seed: int,
    resolution: int,
) -> np.ndarray:
    r"""Home EV charging power in kW over 365 days.

    Days carry :math:`\lfloor s \rfloor` sessions, plus one with probability
    :math:`s - \lfloor s \rfloor`, for :math:`s = \min(\text{sessions per week}/7, 3)`.
    Sessions start about ``arrival_hour`` (an hour earlier at weekends, within ±1 h) and
    charge at full ``charger_kw`` until they have delivered
    :math:`E_s\,[1 + 0.16\cos(2\pi(d - 15)/365)]`, 16 % more in winter and less in
    summer, with :math:`E_s` the energy per session. Charging stops at midnight.
    """
    draw = mulberry32(seed)
    per_day = steps_per_day(resolution)
    values = [0.0] * (365 * per_day)
    dt = resolution / 60
    expected = min(sessions_per_week / 7, 3)
    for day in range(365):
        season = 1 + 0.16 * math.cos((2 * math.pi * (day + 1 - 15)) / 365)
        shift = -1 if day % 7 >= 5 else 0
        sessions = math.floor(expected)
        if draw() < expected - sessions:
            sessions += 1
        for _ in range(sessions):
            start_hour = min(23.5, max(0.0, arrival_hour + shift + (draw() - 0.5) * 2))
            remaining = energy_per_session * season
            step = day * per_day + math.floor((start_hour / 24) * per_day)
            last_step = (day + 1) * per_day
            while remaining > 1e-6 and step < last_step:
                power = min(charger_kw, remaining / dt)
                values[step] += power
                remaining -= power * dt
                step += 1
    return np.asarray(values)


# -------------------------------------------------------------------------- profiles
@dataclass(frozen=True)
class Profile:
    """Demand, PV and EV power in kW at ``resolution`` minutes per step.

    ``raw`` keeps the columns at ``raw_resolution``, the resolution of the file or of the
    generators, so a change of resolution always resamples from the original samples.
    """

    name: str
    resolution: int
    demand: np.ndarray
    pv: np.ndarray
    ev: np.ndarray
    raw_resolution: int
    raw: tuple[np.ndarray, np.ndarray, np.ndarray]
    clipped: int = 0

    @property
    def steps(self) -> int:
        return int(self.demand.size)

    @property
    def days(self) -> float:
        return self.steps * self.resolution / 60 / 24

    def energy_kwh(self, kind: str) -> float:
        return float(getattr(self, kind).sum() * self.resolution / 60)

    @property
    def whole_days(self) -> bool:
        return self.steps > 0 and self.steps % steps_per_day(self.resolution) == 0


def _clip(values: np.ndarray) -> tuple[np.ndarray, int]:
    """Negative power set to zero (metered inverters draw a little at night), and the count."""
    values = np.asarray(values, dtype=float)
    negative = values < 0
    return np.where(negative, 0.0, values), int(negative.sum())


def detect_resolution(n_rows: int) -> int | None:
    """The resolution at which ``n_rows`` make 360 to 366 whole days, if exactly one does."""
    matches = []
    for resolution in RESOLUTIONS:
        days = n_rows * resolution / 60 / 24
        if abs(days - round(days)) < 1e-9 and 360 <= days <= 366:
            matches.append(resolution)
    return matches[0] if len(matches) == 1 else None


def from_columns(
    demand: np.ndarray,
    pv: np.ndarray,
    ev: np.ndarray,
    name: str,
    *,
    resolution: int | None = None,
    fallback_resolution: int = 30,
) -> Profile:
    """A profile from three columns, clipped to non-negative power.

    Without a ``resolution``, the length of the columns decides it if a single resolution
    gives about a year, and ``fallback_resolution`` otherwise.
    """
    columns = [_clip(values) for values in (demand, pv, ev)]
    raw = tuple(values for values, _ in columns)
    raw_resolution = resolution or detect_resolution(raw[0].size) or fallback_resolution
    return Profile(
        name=name,
        resolution=raw_resolution,
        demand=raw[0].copy(),
        pv=raw[1].copy(),
        ev=raw[2].copy(),
        raw_resolution=raw_resolution,
        raw=raw,  # type: ignore[arg-type]
        clipped=sum(count for _, count in columns),
    )


def resample(profile: Profile, resolution: int) -> Profile:
    """The profile at a coarser ``resolution``, block averages of the original samples.

    The average preserves the energy. Finer resolutions, and coarser ones that are not
    whole multiples of the original, raise ``ValueError``.
    """
    factor = resolution / profile.raw_resolution
    if not factor >= 1 or abs(factor - round(factor)) > 1e-9:
        raise ValueError(
            f"Cannot resample from {profile.raw_resolution} to {resolution} minutes. "
            "Only coarser resolutions in whole multiples are supported."
        )
    step = round(factor)

    def average(values: np.ndarray) -> np.ndarray:
        if step == 1:
            return values.copy()
        usable = values.size // step * step
        return values[:usable].reshape(-1, step).mean(axis=1)

    demand, pv, ev = (average(values) for values in profile.raw)
    return replace(profile, resolution=resolution, demand=demand, pv=pv, ev=ev)


def with_generated(profile: Profile | None, kind: str, values: np.ndarray, resolution: int) -> Profile:
    """The profile with one column replaced by generated ``values`` at ``resolution``.

    The other columns are kept if they cover the same number of steps, and zeroed if not
    (a leap-year file, or a file at another resolution). The generated resolution becomes
    the profile's original resolution.
    """
    values = np.asarray(values, dtype=float)
    if profile is None or profile.steps != values.size:
        columns = {k: np.zeros(values.size) for k in KINDS}
        name = profile.name if profile is not None and profile.name else "Generated profiles"
        clipped = profile.clipped if profile is not None else 0
    else:
        columns = {k: getattr(profile, k).copy() for k in KINDS}
        name = profile.name or "Generated profiles"
        clipped = profile.clipped
    columns[kind] = values
    raw = tuple(columns[k] for k in KINDS)
    return Profile(
        name=name,
        resolution=resolution,
        demand=raw[0].copy(),
        pv=raw[1].copy(),
        ev=raw[2].copy(),
        raw_resolution=resolution,
        raw=raw,  # type: ignore[arg-type]
        clipped=clipped,
    )


def typical_example(resolution: int = 30) -> Profile:
    """The web app's typical example at ``resolution``, namely an average UK household of two
    (2,800 kWh a year, no electric heating), 3.3 kWp of PV in Belfast facing south at 35°,
    and an EV charged once a week with 25 kWh from 18:00 at 7.4 kW."""
    profile = with_generated(
        None, "demand", household_demand(2800, 2, "none", 1, resolution), resolution
    )
    profile = with_generated(
        profile, "pv", pv_generation(54.6, -5.93, 3.3, 35, 0, resolution), resolution
    )
    profile = with_generated(
        profile, "ev", ev_charging(7.4, 1, 25, 18, 1, resolution), resolution
    )
    return replace(profile, name="Typical example")


def status(profile: Profile) -> str:
    """One line on the profile with its size, resolution, energies and warnings."""
    parts = [
        f"{profile.name} · {profile.steps:,} rows ≈ {profile.days:.0f} days at {profile.resolution} min"
        + (
            f" (resampled from {profile.raw_resolution} min)"
            if profile.resolution != profile.raw_resolution
            else ""
        ),
        f"demand {profile.energy_kwh('demand'):,.0f} kWh",
        f"PV {profile.energy_kwh('pv'):,.0f} kWh",
        f"EV {profile.energy_kwh('ev'):,.0f} kWh",
    ]
    if not profile.whole_days:
        parts.append(f"⚠ not a whole number of days at {profile.resolution} min")
    if profile.clipped:
        parts.append(f"{profile.clipped:,} negative values clipped to zero")
    return " · ".join(parts)


# ------------------------------------------------------------------------------ files
def _number(text: str) -> float:
    """A cell read as JavaScript's ``Number`` reads it, with blanks as 0 and words refused."""
    text = text.strip()
    if not text:
        return 0.0
    value = float(text)
    if math.isnan(value):
        raise ValueError("NaN")
    return value


def parse_csv(text: str) -> list[list[float]]:
    """Numeric rows of a CSV, semicolon or tab separated text. Rows with any non-numeric
    cell, headers among them, are skipped."""
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        cells = line.replace(";", ",").replace("\t", ",").split(",")
        try:
            rows.append([_number(cell) for cell in cells])
        except ValueError:
            continue
    return rows


def read_table(filename: str, data: bytes) -> list[list[float]]:
    """Numeric rows of an uploaded ``.csv`` or ``.xlsx`` file (the first sheet)."""
    if filename.lower().endswith(".xlsx"):
        from pvbess.web import _read_xlsx

        return [[0.0 if v is None else float(v) for v in row] for row in _read_xlsx(data)]
    return parse_csv(data.decode("utf-8-sig", errors="replace"))


def column_count(rows: list[list[float]]) -> int:
    return max((len(row) for row in rows), default=0)


def map_columns(
    rows: list[list[float]], demand: int, pv: int | None, ev: int | None
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Demand, PV and EV columns picked from ``rows`` by index. A missing cell reads 0,
    and a column of ``None`` is all zeros."""

    def column(index: int | None) -> np.ndarray:
        if index is None:
            return np.zeros(len(rows))
        return np.array([row[index] if index < len(row) else 0.0 for row in rows])

    return column(demand), column(pv), column(ev)


def to_csv(profile: Profile) -> str:
    """The profile as ``demand_kw,pv_kw,ev_kw`` rows, the input of the workflow's operations."""
    buffer = io.StringIO()
    buffer.write("demand_kw,pv_kw,ev_kw\n")
    np.savetxt(
        buffer,
        np.column_stack([profile.demand, profile.pv, profile.ev]),
        fmt="%.6g",
        delimiter=",",
    )
    return buffer.getvalue()


def read_profiles_csv(text: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Demand, PV and EV columns from ``demand_kw,pv_kw,ev_kw`` text, and the number of
    negative values clipped to zero. A missing PV or EV column reads as zeros."""
    rows = parse_csv(text)
    if not rows:
        raise ValueError(
            "profiles_csv holds no numeric rows. Send one row per time step with the "
            "demand, PV and EV power in kW."
        )
    demand, pv, ev = map_columns(rows, 0, 1, 2)
    columns = [_clip(values) for values in (demand, pv, ev)]
    return columns[0][0], columns[1][0], columns[2][0], sum(c for _, c in columns)
