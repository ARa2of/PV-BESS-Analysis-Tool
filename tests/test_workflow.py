"""The operations against pvbess's own web handlers, on the typical example at 60 min.

The references repeat the web app's ``/api/run`` and ``/api/size`` handlers on the request
the workflow builds, so the operations must answer what the web app answers.
"""

import asyncio
import json

import pytest
from pvbess.model import run_pvbt
from pvbess.multiyear import simulate_multi_year
from pvbess.sizing import SizingOptions, optimize_system
from pvbess.web import (
    _jsonable,
    _params_from_request,
    _serialize_run,
    _system_profiles,
    _tariff_from_request,
)

import profiles as pf
import workflow

#: A coarse grid that keeps a sizing to a few seconds.
COARSE = {
    "pv_lower_kwp": 2.0,
    "pv_upper_kwp": 4.0,
    "pv_step_kwp": 1.0,
    "bess_lower_kwh": 4.0,
    "bess_upper_kwh": 8.0,
    "bess_step_kwh": 2.0,
}


@pytest.fixture(scope="module")
def csv():
    return pf.to_csv(pf.typical_example(60))


def defaults(name, **overrides):
    """The operation's default arguments after ``profiles_csv``, with ``overrides``."""
    arguments = {param: default for param, _, _, default in workflow.workflow.ops[name].params[1:]}
    return {**arguments, "data_resolution_min": 60, **overrides}


async def collect(stream):
    return [item async for item in stream]


@pytest.mark.parametrize("system_type", ["battery_only", "battery_pv", "battery_ev_pv"])
def test_the_analysis_answers_as_the_web_app(csv, system_type):
    inputs = defaults("run_analysis", system_type=system_type, multi_year=True)
    answer = json.loads(asyncio.run(workflow.run_analysis(csv, **inputs)))

    data, _ = workflow._payload(csv, inputs, system_type)
    demand, pv, ev = _system_profiles(data)
    params, tariff = _params_from_request(data), _tariff_from_request(data)
    expected = _serialize_run(run_pvbt(demand, pv, ev, tariff, params), system_type, params.bess.warranty_years)
    if system_type == "battery_only":
        expected["cba"] = [row for row in expected["cba"] if row["label"].startswith("BESS")]
    expected["multi_year"] = _jsonable(simulate_multi_year(demand, pv, ev, tariff, params))

    assert answer.pop("inputs") == inputs
    assert answer.pop("clipped") == 0
    assert answer == json.loads(json.dumps(_jsonable(expected)))
    summary = answer["summary"]
    assert summary["bill_pv_bess"] < summary["bill_no_pv_no_bess"]
    assert len(answer["cba"]) == (2 if system_type == "battery_only" else 5)


def test_the_battery_only_results_do_not_depend_on_the_pv_size(csv):
    def analysed(pv_size_kwp):
        inputs = defaults("run_analysis", system_type="battery_only", pv_size_kwp=pv_size_kwp)
        answer = json.loads(asyncio.run(workflow.run_analysis(csv, **inputs)))
        del answer["inputs"]
        return answer

    assert analysed(0.0) == analysed(3.3)


@pytest.mark.parametrize("mode", ["both", "bess", "pv"])
def test_the_sizing_answers_as_the_web_app(csv, mode):
    inputs = defaults("run_sizing", mode=mode, **COARSE)
    answer = json.loads(workflow.size(csv, inputs))

    data, _ = workflow._payload(csv, inputs, "battery_ev_pv")
    demand, pv, ev = _system_profiles(data)
    params, tariff = _params_from_request(data), _tariff_from_request(data)
    options = SizingOptions(
        pv_bounds=(COARSE["pv_lower_kwp"], COARSE["pv_upper_kwp"]),
        bess_bounds=(COARSE["bess_lower_kwh"], COARSE["bess_upper_kwh"]),
        pv_step=COARSE["pv_step_kwp"],
        bess_step=COARSE["bess_step_kwh"],
        mode=mode,
        optimize_charging=True,
    )
    result = optimize_system(demand, pv / params.pv.size_kwp, ev, tariff, params, options)
    expected = _jsonable(result)
    expected["project_npv"] = result.project_npv
    expected["project_aroi_pct"] = result.project_aroi_pct
    expected["project_npv_soh"] = result.project_npv_soh
    expected["project_aroi_soh_pct"] = result.project_aroi_soh_pct
    expected["bess_lifetime_years"] = params.bess.warranty_years

    assert answer.pop("inputs") == inputs
    assert answer.pop("clipped") == 0
    assert answer == json.loads(json.dumps(_jsonable(expected)))


def test_the_sizing_streams_progress_then_one_result(csv):
    items = asyncio.run(collect(workflow.run_sizing(csv, **defaults("run_sizing", **COARSE))))
    *progress, last = items
    assert all(len(item) == 4 for item in items)
    assert {kind for kind, *_ in progress} == {"progress"}
    fractions = [fraction for _, fraction, _, _ in progress]
    assert fractions[0] == 0.0 and fractions[-1] == 1.0
    assert all(0.0 <= f <= 1.0 for f in fractions)
    assert fractions == sorted(fractions)
    assert last[0] == "result" and last[1] == 1.0
    assert json.loads(last[3])["bess_units"]


def test_the_night_charging_search_improves_the_npv(csv):
    answer = json.loads(asyncio.run(workflow.optimize_night_charging(csv, **defaults("optimize_night_charging"))))
    assert len(answer["charge_fractions"]) == 4
    assert all(0.0 <= share <= 1.0 for share in answer["charge_fractions"])
    assert answer["npv"] >= answer["baseline_npv"]


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"tariff": "XX"}, "tariff must be one of"),
        ({"data_resolution_min": 15}, "data_resolution_min must be"),
        ({"bess_dod_pct": 0.0}, "Check the BESS inputs"),
        ({"night_start_winter_h": 25}, "winter night window"),
        ({"system_type": "wind"}, "system_type must be one of"),
        ({"system_type": "battery_pv", "pv_size_kwp": 0.0}, "positive PV size"),
    ],
)
def test_the_analysis_refuses_bad_inputs(csv, overrides, message):
    with pytest.raises(ValueError, match=message):
        asyncio.run(workflow.run_analysis(csv, **defaults("run_analysis", **overrides)))


def test_the_sizing_refuses_bad_bounds(csv):
    inputs = defaults("run_sizing", **{**COARSE, "pv_lower_kwp": 5.0})
    with pytest.raises(ValueError, match="lower bound lies above"):
        asyncio.run(collect(workflow.run_sizing(csv, **inputs)))


def test_empty_profiles_are_refused():
    with pytest.raises(ValueError, match="no numeric rows"):
        asyncio.run(workflow.run_analysis("demand_kw,pv_kw,ev_kw\n", **defaults("run_analysis")))
