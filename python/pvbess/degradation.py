"""Li-ion BESS degradation model.

Port of the ageing model used in ``PVBT/MAINCODE.m``, which follows
B. Xu, A. Oudalov, A. Ulbig, G. Andersson and D. S. Kirschen,
"Modeling of Lithium-Ion Battery Degradation for Cell Life Assessment",
IEEE Transactions on Smart Grid, vol. 9, no. 2, pp. 1131-1140, 2018.

The model combines cycle ageing (rainflow-counted cycles) with calendar
ageing and returns the state of health (SoH) after the simulated year.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from pvbess.rainflow import rainflow

# Reference coefficients from Xu et al. as hard-coded in the MATLAB code.
_SEI_PERCENTAGE = 0.0575
_SEI_EXPONENT = 121.0
_TEMPERATURE_C = 20.0  # assumed operation temperature
_REFERENCE_TEMPERATURE_C = 25.0


@dataclass
class DegradationResult:
    """Outputs of the degradation assessment."""

    soh: float
    """State of health after the simulated year (0-1)."""
    loss: float
    """Capacity loss fraction ``L`` (1 - SoH)."""
    cycle_losses: np.ndarray
    """Per-cycle ageing contribution (FCYC)."""
    calendar_loss: float
    """Calendar ageing contribution (FCAL)."""
    n_cycles: int
    """Number of cycles returned by the rainflow algorithm."""
    equivalent_full_cycles: float
    """Sum of the (partial and full) rainflow cycle counts."""
    residual_capacity_kwh: np.ndarray = field(default_factory=lambda: np.zeros(1))
    """Capacity trajectory used by the degradation figure (BESSn)."""
    residual_capacity_percent: np.ndarray = field(default_factory=lambda: np.zeros(1))
    """SoH trajectory used by the degradation figure (BESSPer)."""
    daily_soh_percent: np.ndarray = field(default_factory=lambda: np.zeros(1))
    """Chronological SoH trajectory, one value per day of the simulated year."""


def assess_degradation(
    soc: np.ndarray,
    capacity_kwh: float,
    dod: float,
    tau: float,
    n_days: int,
) -> DegradationResult:
    """Quantify one year of battery ageing from the simulated SoC profile.

    Parameters
    ----------
    soc:
        State-of-charge profile (length T+1, as produced by
        :func:`pvbess.control.simulate_dispatch`).
    capacity_kwh:
        BESS nameplate capacity.
    dod:
        Depth of discharge used by the BESS.
    tau:
        Number of samples per hour.
    n_days:
        Number of simulated days (calendar ageing is linear in time).
    """
    cycles = rainflow(soc)
    n_cycles = cycles.shape[0]

    if n_cycles:
        cycle_count = cycles[:, 0]
        depth = cycles[:, 1]
        soc_mean = cycles[:, 2]
        start = cycles[:, 3].astype(int)
        end = cycles[:, 4].astype(int)
    else:
        cycle_count = depth = soc_mean = start = end = np.zeros(0)

    # MATLAB drops the last cycle: LL1 = S(1:end-1).
    ll1 = start[:-1]
    ll2 = end[:-1]
    s1 = soc[ll1] if ll1.size else np.zeros(0)
    s2 = soc[ll2] if ll2.size else np.zeros(0)
    depth = depth[:-1] if n_cycles else depth
    soc_mean = soc_mean[:-1] if n_cycles else soc_mean

    equivalent_full_cycles = float(cycle_count.sum()) if n_cycles else 0.0

    # --- Cycle ageing (the loop over f in MAINCODE.m) --------------------
    temp_factor = np.exp(0.0693 * (_TEMPERATURE_C - _REFERENCE_TEMPERATURE_C) * (
        _REFERENCE_TEMPERATURE_C / _TEMPERATURE_C
    ))

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        c_rate = depth / (np.abs(ll1 - ll2) / tau)
        f_c = np.exp(0.263 * (c_rate - 1.0))
        f_dod = ((8.95e4) * np.power(depth, -0.486) - 7.28e4) ** -1
        f_soc = np.exp(1.04 * (soc_mean - 0.5))
        cycle_losses = f_dod * f_soc * f_c * temp_factor * (np.abs(s1 - s2) / dod)

    # Cycles with zero depth contribute nothing; avoid NaN from 0/0.
    cycle_losses = np.where(depth > 0, cycle_losses, 0.0)
    cycle_losses = np.nan_to_num(cycle_losses, nan=0.0, posinf=0.0, neginf=0.0)

    # --- Calendar ageing ---------------------------------------------------
    mean_soc = float(np.mean(cycles[:, 2])) if n_cycles else 0.0
    calendar_loss = (
        4.14e-10
        * n_days
        * 24
        * 60
        * np.exp(1.04 * (mean_soc - 0.5))
        * temp_factor
    )

    stress = float(cycle_losses.sum()) + calendar_loss
    loss = 1.0 - (
        _SEI_PERCENTAGE * np.exp(-stress * _SEI_EXPONENT)
        + (1.0 - _SEI_PERCENTAGE) * np.exp(-stress)
    )
    soh = 1.0 - loss

    # --- Capacity trajectories for the degradation figures -----------------
    if cycle_losses.size and cycle_losses.sum() > 0:
        cumulative = np.cumsum(cycle_losses)
        normalised = cumulative / cumulative.max()
        residual = np.concatenate(
            [[capacity_kwh], capacity_kwh - normalised * (capacity_kwh * loss)]
        )

        # Chronological version (one value per day): each cycle is assigned to
        # the day it closes (end index) and the loss is spread over the year.
        steps_per_day = max(tau * 24.0, 1.0)
        end_days = np.minimum((ll2 / steps_per_day).astype(int), n_days - 1)
        daily = np.zeros(n_days)
        np.add.at(daily, end_days, cycle_losses)
        daily = np.cumsum(daily)
        daily_soh = 100.0 * (1.0 - loss * daily / daily.max())
    else:
        residual = np.array([capacity_kwh])
        daily_soh = np.full(n_days, 100.0 * soh)

    return DegradationResult(
        soh=float(soh),
        loss=float(loss),
        cycle_losses=cycle_losses,
        calendar_loss=float(calendar_loss),
        n_cycles=n_cycles,
        equivalent_full_cycles=equivalent_full_cycles,
        residual_capacity_kwh=residual,
        residual_capacity_percent=100.0 * residual / capacity_kwh,
        daily_soh_percent=daily_soh,
    )
