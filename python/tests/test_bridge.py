"""Tests for the browser (Pyodide) JSON bridge."""

import base64
import io
import json
import math
import zipfile

from pvbess import bridge


def _payload() -> dict:
    n = 96
    demand = [1.0 + 0.3 * math.sin(i / 4) ** 2 for i in range(n)]
    pv = [max(0.0, 2.0 * math.sin((i % 48 - 12) / 8)) for i in range(n)]
    return {
        "demand": demand,
        "pv": pv,
        "ev": [0.0] * n,
        "data_resolution_min": 30,
        "pv_size_kwp": 3.3,
        "system_type": "battery_ev_pv",
        "fixed": False,
        "tariff": {
            "name": "TT",
            "hourly_prices": [
                *([7.91] * 6), *([16.27] * 10), *([32.55] * 3), *([16.27] * 4), 7.91
            ],
            "low_tariff_start_hour": 1,
            "low_tariff_end_hour": 6,
            "arbitrage_enabled": True,
        },
    }


def test_bridge_run():
    result = json.loads(bridge.run(json.dumps(_payload())))
    assert result["n_days"] == 2
    assert len(result["cba"]) == 5
    assert "soc" in result["series"]


def test_bridge_run_with_multi_year():
    payload = _payload()
    payload["multi_year"] = True
    result = json.loads(bridge.run(json.dumps(payload)))
    assert "multi_year" in result


def test_bridge_optimize_arbitrage():
    result = json.loads(bridge.optimize_arbitrage(json.dumps(_payload())))
    assert len(result["charge_fractions"]) == 4
    assert result["npv"] >= result["baseline_npv"] - 1e-6


def test_bridge_size():
    payload = _payload()
    payload["sizing"] = {
        "pv_bounds": [2.0, 3.0],
        "bess_bounds": [4.5, 6.0],
        "pv_step": 0.5,
        "bess_step": 1.0,
        "mode": "both",
    }
    result = json.loads(bridge.size(json.dumps(payload)))
    assert 2.0 <= result["pv_size_kwp"] <= 3.0
    assert len(result["bess_units"]) == 3
    assert "project_npv" in result


def test_bridge_parse_xlsx():
    sheet = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        "<sheetData>"
        '<row r="1"><c r="A1"><v>1.5</v></c><c r="B1"><v>2.5</v></c></row>'
        '<row r="2"><c r="A2"><v>3</v></c><c r="B2"><v>1</v></c></row>'
        "</sheetData></worksheet>"
    )
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("xl/worksheets/sheet1.xml", sheet)
    payload = {"content_base64": base64.b64encode(buffer.getvalue()).decode()}
    rows = json.loads(bridge.parse_xlsx(json.dumps(payload)))["rows"]
    assert rows == [[1.5, 2.5], [3.0, 1.0]]
