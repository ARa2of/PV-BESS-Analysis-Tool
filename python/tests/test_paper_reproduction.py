"""Reproduction of the published case-study results (Table II of the paper).

The reference values are taken from:

    A. A. R. Mohamed, R. J. Best, X. A. Liu and D. J. Morrow,
    "A Comprehensive Robust Techno-Economic Analysis and Sizing Tool for the
    Small-Scale PV and BESS," IEEE Transactions on Energy Conversion, 2021.

The case study uses the half-hourly London household profiles shipped in
``PVBT/Inputs.csv`` with the default PVBT.m parameters (3.3 kWp PV,
6.5 kWh / 3.3 kW BESS, 30 year PV lifetime, 10 year BESS warranty, ...).

Tolerances
----------
* Billing and PV metrics: 1% - these matched the paper to <0.01% in the port.
* BESS SoH: +/-1 percentage point - the original ``rainflow.m`` is not part
  of the repository, so cycle counting cannot match exactly.
* BESS CBA values: 3% for the warranty-based CBA (direct SoH impact),
  15% for the SoH-based CBA (the SoH threshold amplifies small differences),
  and +/-2 years on the SoH-based lifetime.
"""

from pathlib import Path

import numpy as np
import pytest

from pvbess.model import load_profile, run_pvbt
from pvbess.params import CbaParams, SimulationParams
from pvbess.tariffs import Tariff

INPUTS = Path(__file__).resolve().parents[2] / "PVBT" / "Inputs.csv"

# The tool defaults to current market assumptions; pin the paper values here
# so the published results stay reproducible.
PAPER_CBA = CbaParams(
    interest_rate=0.035, electricity_inflation=0.02, bess_price_decline=0.12
)

# Table II of the paper (TT, DT and FT columns).
PAPER = {
    "FT": {
        "exported_with_bess": 664.6,
        "self_consumption_with_bess": 83.7,
        "self_sufficiency_with_bess": 64.78,
        "soh": 97.96,
        "pv_saving": 413.8,
        "bess_saving": 137.85,
        "pv_ts": 8567,
        "pv_npv": 3212,
        "pv_aroi": 2.0,
        "pv_payback": 17,
        "bess_ts": 1177,
        "bess_npv": -2121,
        "bess_aroi": -6.43,
        "bess_subsidy": 326.39,
        "soh_ts": 2029,
        "soh_npv": -1270,
        "soh_aroi": -1.83,
        "soh_years": 21,
        "soh_subsidy": 195.37,
    },
    "DT": {
        "exported_with_bess": 798.56,
        "self_consumption_with_bess": 80.32,
        "self_sufficiency_with_bess": 64.43,
        "soh": 97.17,
        "pv_saving": 423.5,
        "bess_saving": 180.64,
        "pv_ts": 8789,
        "pv_npv": 3433,
        "pv_aroi": 2.14,
        "pv_payback": 17,
        "bess_ts": 1483,
        "bess_npv": -1815,
        "bess_aroi": -5.5,
        "bess_subsidy": 279.29,
        "soh_ts": 2068,
        "soh_npv": -1231,
        "soh_aroi": -2.33,
        "soh_years": 16,
        "soh_subsidy": 189.33,
    },
    "TT": {
        "exported_with_bess": 789.0,
        "self_consumption_with_bess": 80.56,
        "self_sufficiency_with_bess": 64.63,
        "soh": 96.82,
        "pv_saving": 435.27,
        "bess_saving": 195.01,
        "pv_ts": 9058,
        "pv_npv": 3702,
        "pv_aroi": 2.3,
        "pv_payback": 16,
        "bess_ts": 1598,
        "bess_npv": -1700,
        "bess_aroi": -5.15,
        "bess_subsidy": 261.54,
        "soh_ts": 2136,
        "soh_npv": -1162,
        "soh_aroi": -2.35,
        "soh_years": 15,
        "soh_subsidy": 178.79,
    },
}


@pytest.fixture(scope="module", params=["FT", "DT", "TT"])
def reproduced(request):
    if not INPUTS.exists():
        pytest.skip(f"case-study data not found at {INPUTS}")
    demand, pv, ev = load_profile(str(INPUTS))
    results = run_pvbt(
        demand,
        pv,
        ev,
        Tariff.from_name(request.param),
        SimulationParams(cba=PAPER_CBA),
    )
    return request.param, results


def test_billing_and_pv_metrics_match_paper(reproduced):
    tariff, results = reproduced
    ref = PAPER[tariff]
    billing = results.billing

    assert billing.exported_with_bess_kwh == pytest.approx(
        ref["exported_with_bess"], rel=0.01
    )
    assert billing.self_consumption_with_bess_pct == pytest.approx(
        ref["self_consumption_with_bess"], rel=0.01
    )
    assert billing.self_sufficiency_with_bess_pct == pytest.approx(
        ref["self_sufficiency_with_bess"], rel=0.01
    )
    assert results.annual_savings_pv == pytest.approx(ref["pv_saving"], rel=0.01)
    assert results.annual_savings_bess == pytest.approx(ref["bess_saving"], rel=0.01)


def test_bess_soh_matches_paper_within_one_point(reproduced):
    tariff, results = reproduced
    assert results.degradation.soh * 100 == pytest.approx(
        PAPER[tariff]["soh"], abs=1.0
    )


def test_pv_cba_matches_paper(reproduced):
    tariff, results = reproduced
    ref = PAPER[tariff]
    cba = results.economics.pv
    assert cba.total_savings == pytest.approx(ref["pv_ts"], rel=0.01)
    assert cba.npv == pytest.approx(ref["pv_npv"], rel=0.01)
    assert cba.aroi_pct == pytest.approx(ref["pv_aroi"], rel=0.02)
    assert cba.payback_years == pytest.approx(ref["pv_payback"], abs=1)


def test_bess_cba_matches_paper(reproduced):
    tariff, results = reproduced
    ref = PAPER[tariff]
    cba = results.economics.bess_warranty
    assert cba.total_savings == pytest.approx(ref["bess_ts"], rel=0.03)
    assert cba.npv == pytest.approx(ref["bess_npv"], rel=0.03)
    assert cba.aroi_pct == pytest.approx(ref["bess_aroi"], rel=0.03)
    assert cba.subsidy == pytest.approx(ref["bess_subsidy"], rel=0.03)


def test_soh_based_cba_matches_paper(reproduced):
    tariff, results = reproduced
    ref = PAPER[tariff]
    cba = results.economics.bess_soh
    assert cba.total_savings == pytest.approx(ref["soh_ts"], rel=0.15)
    assert cba.npv == pytest.approx(ref["soh_npv"], rel=0.15)
    # AROI is also divided by the (degradation-dependent) lifetime, so it gets
    # an absolute tolerance in percentage points.
    assert cba.aroi_pct == pytest.approx(ref["soh_aroi"], abs=0.5)
    assert cba.subsidy == pytest.approx(ref["soh_subsidy"], rel=0.15)
    assert cba.details["lifetime_years"] == pytest.approx(ref["soh_years"], abs=2)


def test_combined_project_average_matches_paper(reproduced):
    """The paper reports average PV+BESS NPV/AROI across the three tariffs."""
    tariff, results = reproduced
    cba = results.economics.pv_bess_warranty
    # Per-tariff values are not tabulated in the paper; check they are in the
    # neighbourhood of the reported average (NPV 2339 GBP, AROI 0.727%).
    assert np.isfinite(cba.npv)
    assert cba.npv > 0
    assert 0.2 < cba.aroi_pct < 1.5
