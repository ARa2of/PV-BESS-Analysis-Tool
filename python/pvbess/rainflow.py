"""Rainflow cycle counting (ASTM E1049).

The original MATLAB tool calls an external ``rainflow.m`` (not shipped in the
repository) whose output columns are consumed as::

    cyc = c(:,1);  % number of cycles
    S   = c(:,4);  % start index in the signal
    E   = c(:,5);  % end index in the signal
    DOD = c(:,2);  % cycle depth (range)
    SOC = c(:,3);  % cycle mean

This module re-implements the standard three-point rainflow algorithm with
the same output convention so the degradation model can be ported and
independently tested.  Because the exact third-party implementation is not
available, small numerical differences are expected and documented.
"""

from __future__ import annotations

import numpy as np


def turning_points(values: np.ndarray) -> np.ndarray:
    """Return the indices of the turning points (peaks/valleys) of a signal."""
    values = np.asarray(values, dtype=float)
    if values.size < 3:
        return np.arange(values.size)

    indices = [0]
    direction = 0.0
    for i in range(1, values.size):
        delta = values[i] - values[i - 1]
        if delta == 0:
            continue
        if direction == 0:
            direction = np.sign(delta)
        elif np.sign(delta) != direction:
            indices.append(i - 1)  # previous sample was an extremum
            direction = np.sign(delta)
    if indices[-1] != values.size - 1:
        indices.append(values.size - 1)
    return np.asarray(indices, dtype=int)


def rainflow(values: np.ndarray) -> np.ndarray:
    """Count cycles with the ASTM E1049 three-point algorithm.

    Parameters
    ----------
    values:
        1-D signal (e.g. the battery state of charge).

    Returns
    -------
    ndarray, shape (n_cycles, 5)
        Columns ``[cycles, range, mean, start_index, end_index]`` following
        the convention of the original MATLAB ``rainflow.m``.  Full cycles
        have ``cycles = 1``; residual half cycles are reported with
        ``cycles = 0.5`` at the end.
    """
    values = np.asarray(values, dtype=float)
    indices = turning_points(values)

    stack: list[tuple[int, float]] = []
    cycles: list[tuple[float, float, float, int, int]] = []

    for idx in indices:
        stack.append((int(idx), float(values[idx])))
        # ASTM three-point rule on the last four turning points: a cycle is
        # closed when the middle range is a local minimum.
        while len(stack) >= 4:
            (_, a), (b_idx, b), (c_idx, c), (_, d) = stack[-4:]
            y1 = abs(b - a)
            y2 = abs(c - b)
            y3 = abs(d - c)
            if y1 >= y2 <= y3:
                cycles.append((1.0, y2, (b + c) / 2.0, b_idx, c_idx))
                del stack[-3:-1]
            else:
                break

    # Remaining points form half cycles.
    for k in range(len(stack) - 1):
        (i1, v1), (i2, v2) = stack[k], stack[k + 1]
        cycles.append((0.5, abs(v2 - v1), (v1 + v2) / 2.0, i1, i2))

    # Zero-range cycles carry no damage and would only produce NaNs later.
    cycles = [c for c in cycles if c[1] > 0]

    if not cycles:
        return np.zeros((0, 5))
    return np.asarray(cycles, dtype=float)
