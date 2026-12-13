"""Tariff structures used by the PVBT tool.

The original tool supports three UK tariff structures (``PVBT.m``):

* ``FT`` - flat tariff
* ``DT`` - dual tariff (Economy 7)
* ``TT`` - triple tariff (TIDE)

A tariff is described by a 24 entry hourly price profile in p/kWh
(MATLAB ``TPR``) which is expanded to the simulation resolution with
``repelem(TPR, tau)``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_SUMMER_MONTHS = (4, 5, 6, 7, 8, 9)
_MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)


def _month_of_day(day_of_year: int) -> int:
    """1-based month for a 1-based day of year (365-day year)."""
    day = ((day_of_year - 1) % 365) + 1
    for month, length in enumerate(_MONTH_DAYS, start=1):
        if day <= length:
            return month
        day -= length
    return 12


def window_mask(hours: np.ndarray, start: int, end: int) -> np.ndarray:
    """True for hours inside ``[start, end)``; supports windows over midnight."""
    if start == end:
        return np.zeros(hours.shape, dtype=bool)
    if start < end:
        return (hours >= start) & (hours < end)
    return (hours >= start) | (hours < end)


@dataclass(frozen=True)
class Tariff:
    """A tariff structure.

    Attributes
    ----------
    name:
        One of ``FT``, ``DT`` or ``TT`` (kept for reporting/parity).
    standing_charge_p_per_day:
        Fixed daily charge in pence (``SC`` in the MATLAB code).
    export_price_p_per_kwh:
        Export tariff in pence per kWh (``EX``).
    export_limit_kw:
        Maximum export power in kW (``EXP``, G98 limit 3.68 kW by default).
    hourly_prices_p_per_kwh:
        24 hourly import prices in p/kWh, index 0 = 00:00-01:00.
    low_tariff_start_hour / low_tariff_end_hour:
        Window used by the BESS low-tariff charging strategy (``TLS``/``TLE``).
    arbitrage_enabled:
        ``FCN`` in the MATLAB code: 1 for ToU tariffs, 0 for flat tariff.
    """

    name: str
    standing_charge_p_per_day: float
    export_price_p_per_kwh: float
    export_limit_kw: float
    hourly_prices_p_per_kwh: tuple[float, ...]
    low_tariff_start_hour: int
    low_tariff_end_hour: int
    arbitrage_enabled: bool
    low_tariff_start_hour_summer: int | None = None
    """Optional summer night window start (e.g. Power NI Economy 7: 2)."""
    low_tariff_end_hour_summer: int | None = None
    """Optional summer night window end (e.g. Power NI Economy 7: 9)."""

    def __post_init__(self) -> None:
        if len(self.hourly_prices_p_per_kwh) != 24:
            raise ValueError("hourly_prices_p_per_kwh must contain 24 values")

    def low_tariff_window(self, day_of_year: int) -> tuple[int, int]:
        """Night window for a day: the summer one (Apr-Sep) if configured."""
        if (
            self.low_tariff_start_hour_summer is None
            or self.low_tariff_end_hour_summer is None
        ):
            return self.low_tariff_start_hour, self.low_tariff_end_hour
        if _month_of_day(day_of_year) in _SUMMER_MONTHS:
            return self.low_tariff_start_hour_summer, self.low_tariff_end_hour_summer
        return self.low_tariff_start_hour, self.low_tariff_end_hour

    def daily_price_profile(self, tau: int, day_of_year: int) -> np.ndarray:
        """Price profile for one day, honouring the seasonal night window.

        Without a summer window this is the legacy constant profile.
        """
        if self.low_tariff_start_hour_summer is None:
            return self.price_profile(tau)

        hours = np.arange(24)
        base = np.asarray(self.hourly_prices_p_per_kwh, dtype=float)
        winter_mask = window_mask(
            hours, self.low_tariff_start_hour, self.low_tariff_end_hour
        )
        night_rate = base[winter_mask].mean() if winter_mask.any() else base.min()
        day_rate = base[~winter_mask].mean() if (~winter_mask).any() else base.max()
        night_mask = window_mask(hours, *self.low_tariff_window(day_of_year))
        return np.repeat(np.where(night_mask, night_rate, day_rate), tau)

    def price_profile(self, tau: int) -> np.ndarray:
        """Expand the hourly profile to the simulation resolution.

        Equivalent to MATLAB ``PRP = repelem(TPR, tau)`` where ``tau`` is
        the number of samples per hour.
        """
        return np.repeat(np.asarray(self.hourly_prices_p_per_kwh, dtype=float), tau)

    @classmethod
    def flat(
        cls,
        standing_charge_p_per_day: float = 22.0,
        price_p_per_kwh: float = 16.6,
        export_price_p_per_kwh: float = 5.0,
        export_limit_kw: float = 3.68,
    ) -> "Tariff":
        """Flat tariff preset (PVBT.m ``Tariff="FT"``)."""
        return cls(
            name="FT",
            standing_charge_p_per_day=standing_charge_p_per_day,
            export_price_p_per_kwh=export_price_p_per_kwh,
            export_limit_kw=export_limit_kw,
            hourly_prices_p_per_kwh=(price_p_per_kwh,) * 24,
            low_tariff_start_hour=1,
            low_tariff_end_hour=1,
            arbitrage_enabled=False,
        )

    @classmethod
    def economy7(
        cls,
        standing_charge_p_per_day: float = 22.0,
        day_rate_p_per_kwh: float = 17.4,
        night_rate_p_per_kwh: float = 7.91,
        export_price_p_per_kwh: float = 5.0,
        export_limit_kw: float = 3.68,
    ) -> "Tariff":
        """Dual tariff preset - Economy 7 (PVBT.m ``Tariff="DT"``)."""
        prices = (night_rate_p_per_kwh,) * 7 + (day_rate_p_per_kwh,) * 17
        return cls(
            name="DT",
            standing_charge_p_per_day=standing_charge_p_per_day,
            export_price_p_per_kwh=export_price_p_per_kwh,
            export_limit_kw=export_limit_kw,
            hourly_prices_p_per_kwh=prices,
            low_tariff_start_hour=1,
            low_tariff_end_hour=7,
            arbitrage_enabled=True,
        )

    @classmethod
    def tide(
        cls,
        standing_charge_p_per_day: float = 22.0,
        high_rate_p_per_kwh: float = 32.55,
        medium_rate_p_per_kwh: float = 16.27,
        low_rate_p_per_kwh: float = 7.91,
        export_price_p_per_kwh: float = 5.0,
        export_limit_kw: float = 3.68,
    ) -> "Tariff":
        """Triple tariff preset - TIDE (PVBT.m ``Tariff="TT"``)."""
        prices = (
            (low_rate_p_per_kwh,) * 6
            + (medium_rate_p_per_kwh,) * 10
            + (high_rate_p_per_kwh,) * 3
            + (medium_rate_p_per_kwh,) * 4
            + (low_rate_p_per_kwh,)
        )
        return cls(
            name="TT",
            standing_charge_p_per_day=standing_charge_p_per_day,
            export_price_p_per_kwh=export_price_p_per_kwh,
            export_limit_kw=export_limit_kw,
            hourly_prices_p_per_kwh=prices,
            low_tariff_start_hour=1,
            low_tariff_end_hour=6,
            arbitrage_enabled=True,
        )

    @classmethod
    def from_name(cls, name: str) -> "Tariff":
        """Return one of the three built-in presets by name."""
        try:
            return {"FT": cls.flat, "DT": cls.economy7, "TT": cls.tide}[name.upper()]()
        except KeyError as exc:  # pragma: no cover - defensive
            raise ValueError(f"unknown tariff {name!r}; use FT, DT or TT") from exc
