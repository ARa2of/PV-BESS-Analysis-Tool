"""PERD's pre-publish build checks, run locally.

The describe step reads perd.toml, imports workflow.py and compiles its contract, then
dry-runs page.py against it. A failure here is a failed publish there.
"""

import asyncio
import struct
import tomllib
from pathlib import Path

from perd_worker.compiler import compile_contract

import workflow

ROOT = Path(__file__).resolve().parents[1]

#: The build's perd.toml schema (perd_api.workflow_manifest).
ALLOWED_CLASSES = {"small", "medium", "large", "gpu_t4"}
WORKFLOW_KEYS = {"summary": str, "tags": list, "category": str, "license": str, "homepage": str}

#: The parameters the page and Python callers rely on, as (name, type, default), after
#: ``profiles_csv``.
SHARED_PARAMS = [
    ("pv_size_kwp", float, 3.3),
    ("pv_cost_gbp_per_kwp", float, 1700.0),
    ("pv_lifetime_years", float, 30.0),
    ("bess_capacity_kwh", float, 6.5),
    ("bess_power_kw", float, 3.3),
    ("bess_dod_pct", float, 94.5),
    ("bess_efficiency_pct", float, 90.25),
    ("bess_warranty_years", float, 10.0),
    ("bess_price_gbp_per_kwh", float, 1421.0),
    ("discount_rate_pct", float, 4.0),
    ("electricity_inflation_pct", float, 4.0),
    ("bess_price_decline_pct", float, 8.0),
    ("installation_year", int, 2026),
    ("night_charge_winter_pct", float, 70.0),
    ("night_charge_spring_pct", float, 23.0),
    ("night_charge_summer_pct", float, 0.0),
    ("night_charge_autumn_pct", float, 45.0),
    ("tariff", str, "DT"),
    ("standing_charge_p_per_day", float, 14.42),
    ("export_price_p_per_kwh", float, 11.88),
    ("export_limit_kw", float, 3.68),
    ("day_rate_p_per_kwh", float, 39.65),
    ("night_rate_p_per_kwh", float, 18.95),
    ("night_start_winter_h", int, 1),
    ("night_end_winter_h", int, 8),
    ("night_start_summer_h", int, 2),
    ("night_end_summer_h", int, 9),
]
HEADS = {
    "run_analysis": [
        ("profiles_csv", str, None),
        ("data_resolution_min", int, 30),
        ("system_type", str, "battery_ev_pv"),
        ("multi_year", bool, False),
    ],
    "optimize_night_charging": [
        ("profiles_csv", str, None),
        ("data_resolution_min", int, 30),
        ("system_type", str, "battery_ev_pv"),
    ],
    "run_sizing": [
        ("profiles_csv", str, None),
        ("data_resolution_min", int, 30),
        ("mode", str, "both"),
        ("pv_lower_kwp", float, 1.0),
        ("pv_upper_kwp", float, 6.0),
        ("bess_lower_kwh", float, 4.5),
        ("bess_upper_kwh", float, 13.5),
        ("pv_step_kwp", float, 0.1),
        ("bess_step_kwh", float, 0.2),
    ],
}


def test_perd_toml_passes_the_build_schema():
    data = tomllib.loads((ROOT / "perd.toml").read_text())
    assert set(data) <= {"compute", "workflow"}
    assert data["compute"] == {"class": "small"}
    assert data["compute"]["class"] in ALLOWED_CLASSES
    meta = data["workflow"]
    assert set(meta) <= set(WORKFLOW_KEYS)
    for key, value in meta.items():
        assert isinstance(value, WORKFLOW_KEYS[key]), key
    assert len(meta["summary"]) <= 500
    assert len(meta["tags"]) <= 12 and all(len(tag) <= 32 for tag in meta["tags"])
    assert all(len(meta[key]) <= 200 for key in ("category", "license", "homepage"))


def test_the_icon_is_one_the_build_accepts():
    data = (ROOT / "favicon.ico").read_bytes()
    assert data[:4] == b"\x00\x00\x01\x00"  # ICO
    assert len(data) <= 256 * 1024
    (count,) = struct.unpack_from("<H", data, 4)
    sizes = []
    for entry in range(count):
        width, height, _, _, _, bits, length, offset = struct.unpack_from("<BBBBHHII", data, 6 + 16 * entry)
        assert width == height and bits == 32
        assert offset + length <= len(data)
        assert data[offset : offset + 8] == b"\x89PNG\r\n\x1a\n"
        sizes.append(width or 256)
    assert sorted(sizes) == [16, 32, 48, 64, 128, 256]


def test_requirements_leave_perd_worker_to_the_build():
    lines = (ROOT / "requirements.txt").read_text().splitlines()
    packages = [line for line in lines if line.strip() and not line.lstrip().startswith(("#", "-"))]
    assert not any(line.lower().startswith(("perd-worker", "perd_worker")) for line in packages)
    assert any(line.startswith("pvbess==") for line in packages)


def test_the_operations_compile_and_describe_as_on_perd():
    from perd.v1 import worker_pb2
    from perd_worker.runtime import WorkerServicer

    contract = compile_contract("pv_bess_tool", workflow.workflow)
    servicer = WorkerServicer(contract, workflow.workflow)
    described = asyncio.run(servicer.Describe(worker_pb2.DescribeRequest(), None))
    assert described.contract_hash == contract.contract_hash
    assert sorted(op.function_name for op in described.contract.operations) == [
        "optimize_night_charging",
        "run_analysis",
        "run_sizing",
    ]


def test_the_operations_keep_their_interfaces():
    ops = workflow.workflow.ops
    assert ops["run_analysis"].mode == "unary"
    assert ops["optimize_night_charging"].mode == "unary"
    assert ops["run_sizing"].mode == "output_stream"
    assert ops["run_analysis"].output_item_types == (str,)
    assert ops["run_sizing"].output_item_types == (str, float, str, str)
    for name, head in HEADS.items():
        params = [(param, kind, default) for param, kind, _, default in ops[name].params]
        assert params == head + SHARED_PARAMS, name


def test_the_page_renders():
    from perdlit._script import check_page

    summary = check_page("page", "workflow")
    assert [button["label"] for button in summary["buttons"]] == ["Run analysis", "Optimise night charging"]
    assert summary["registered_ops"] == ["optimize_night_charging", "run_analysis", "run_sizing"]
