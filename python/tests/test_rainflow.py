"""Tests for the rainflow cycle counting."""

import numpy as np

from pvbess.rainflow import rainflow, turning_points


def test_turning_points_monotonic():
    np.testing.assert_array_equal(turning_points([0.0, 1.0, 2.0, 3.0]), [0, 3])


def test_turning_points_zigzag():
    np.testing.assert_array_equal(turning_points([0.0, 1.0, 0.0, -1.0, 0.0]), [0, 1, 3, 4])


def test_turning_points_plateau():
    np.testing.assert_array_equal(turning_points([0.0, 0.0, 1.0, 1.0, 0.0]), [0, 3, 4])


def test_rainflow_single_full_cycle():
    cycles = rainflow([0.0, 1.0, 0.0, 1.0, 0.0])
    full = cycles[cycles[:, 0] == 1.0]
    assert full.shape[0] == 1
    assert full[0, 1] == 1.0  # range
    assert full[0, 2] == 0.5  # mean
    assert full[0, 3] == 1 and full[0, 4] == 2  # start/end indices


def test_rainflow_flat_signal():
    assert rainflow(np.zeros(50)).shape[0] == 0


def test_rainflow_half_cycles_for_monotonic_signal():
    cycles = rainflow([0.0, 1.0, 2.0])
    assert cycles.shape[0] == 1
    assert cycles[0, 0] == 0.5
    assert cycles[0, 1] == 2.0


def test_rainflow_two_equal_cycles():
    cycles = rainflow([0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0])
    full = cycles[cycles[:, 0] == 1.0]
    assert full.shape[0] == 2
    np.testing.assert_allclose(full[:, 1], 1.0)


def test_rainflow_columns():
    cycles = rainflow([0.0, 1.0, 0.0, 1.0, 0.0])
    assert cycles.shape[1] == 5
