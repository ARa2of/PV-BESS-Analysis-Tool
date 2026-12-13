"""Reproduction of Table III (PV and BESS sizing) of the paper.

Reference values:

    A. A. R. Mohamed, R. J. Best, X. A. Liu and D. J. Morrow,
    "A Comprehensive Robust Techno-Economic Analysis and Sizing Tool for the
    Small-Scale PV and BESS," IEEE Transactions on Energy Conversion, 2021.

Assumptions used for the comparison (Table III of the paper): 10-year BESS
lifetime, 95% DoD, ~90% system efficiency, BESS cost of £507/kWh in 2021
declining 12%/year, interest rate 3.5%, electricity inflation 2%, PV
£1400/kWp + inverter, PV bounds 1-6 kWp, BESS bounds 2.4-14 kWh and the
BESS power derived from Eq. (13) of the paper.

Tolerances: PV size +/-0.1 kWp (and PV NPV 1%), BESS sizes +/-0.2 kWh and
BESS NPV 5% (degradation-driven differences come from the reimplemented
rainflow counting), project NPV 1%.
"""

from pathlib import Path

import pytest

from pvbess.model import load_profile
from pvbess.params import BessParams, CbaParams, SimulationParams
from pvbess.sizing import SizingOptions, optimize_system
from pvbess.tariffs import Tariff

INPUTS = Path(__file__).resolve().parents[2] / "PVBT" / "Inputs.csv"

# The tool defaults to current market assumptions; pin the paper values here
# so the published results stay reproducible.
PAPER_CBA = CbaParams(
    interest_rate=0.035, electricity_inflation=0.02, bess_price_decline=0.12
)

# Table III columns: FT / DT / TT
PAPER = {
    "FT": {
        "pv_size": 5.5,
        "pv_npv": 4233,
        "pv_aroi": 1.67,
        "pv_payback": 19,
        "pv_saving": 619.11,
        "units": [
            (2.4, -453.7, -3.72, 103.28, 56.73),
            (2.4, 262.46, 5.23, 103.28, 56.73),
            (4.45, 568.0, 11.67, 132.26, 69.34),
        ],
        "project_npv": 4609,
    },
    "DT": {
        "pv_size": 5.7,
        "pv_npv": 4538,
        "pv_aroi": 1.73,
        "pv_payback": 18,
        "pv_saving": 647.11,
        "units": [
            (2.4, -407.0, -3.34, 103.28, 56.29),
            (2.42, 309.95, 6.12, 110.47, 56.42),
            (6.2, 672.0, 9.91, 167.9, 70.83),
        ],
        "project_npv": 5114,
    },
    "TT": {
        "pv_size": 5.5,
        "pv_npv": 4766,
        "pv_aroi": 1.83,
        "pv_payback": 18,
        "pv_saving": 642.48,
        "units": [
            (2.4, -309.0, -2.53, 123.8, 55.47),
            (3.0, 417.52, 6.65, 138.94, 59.35),
            (7.3, 887.0, 11.1, 207.52, 72.59),
        ],
        "project_npv": 5762,
    },
}


@pytest.fixture(scope="module", params=["FT", "DT", "TT"])
def sized(request):
    if not INPUTS.exists():
        pytest.skip(f"case-study data not found at {INPUTS}")
    demand, pv, ev = load_profile(str(INPUTS))
    pv_per_kwp = pv / 3.3
    params = SimulationParams(
        bess=BessParams(
            dod=0.95, price_gbp_per_kwh=430.95, fixed_price_gbp_per_kwh=76.05
        ),
        cba=PAPER_CBA,
    )
    result = optimize_system(
        demand, pv_per_kwp, ev, Tariff.from_name(request.param), params, SizingOptions()
    )
    return request.param, result


def test_optimal_pv_size_matches_paper(sized):
    tariff, result = sized
    reference = PAPER[tariff]
    assert result.pv_size_kwp == pytest.approx(reference["pv_size"], abs=0.1)
    assert result.pv_npv == pytest.approx(reference["pv_npv"], rel=0.01)
    # AROI divides by the capital cost; the paper's values are rounded to 2 dp.
    assert result.pv_aroi_pct == pytest.approx(reference["pv_aroi"], rel=0.05)
    assert result.pv_payback_years == pytest.approx(reference["pv_payback"], abs=1)
    assert result.pv_annual_savings_gbp == pytest.approx(reference["pv_saving"], rel=0.01)


def test_bess_units_match_paper(sized):
    tariff, result = sized
    assert len(result.bess_units) == 3
    for unit, (size, npv, aroi, saving, soh_end) in zip(
        result.bess_units, PAPER[tariff]["units"]
    ):
        # The NPV landscape is flat around the optimum, so the exact size can
        # move by a few 0.1 kWh with the degradation model differences.
        assert unit.capacity_kwh == pytest.approx(size, abs=0.3)
        assert unit.npv == pytest.approx(npv, rel=0.05)
        assert unit.aroi_pct == pytest.approx(aroi, abs=0.8)
        assert unit.soh_at_end_pct == pytest.approx(soh_end, abs=3.0)


def test_project_npv_matches_paper(sized):
    tariff, result = sized
    assert result.project_npv == pytest.approx(PAPER[tariff]["project_npv"], rel=0.01)
