"""Smoke tests for the local web interface (stdlib HTTP server)."""

import base64
import io
import json
import math
import threading
import urllib.request
import zipfile
from http.server import ThreadingHTTPServer

import pytest

from pvbess.web import Handler


@pytest.fixture(scope="module")
def server():
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()
    httpd.server_close()


def _get(url):
    with urllib.request.urlopen(url, timeout=30) as response:
        return response.read()


def _get_json(url):
    return json.loads(_get(url))


def _post_json(url, payload):
    request = urllib.request.Request(
        url,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.loads(response.read())


def test_index_is_served(server):
    html = _get(server + "/").decode()
    assert "PV-BESS Analysis Tool" in html


def _run_payload() -> dict:
    # Two days of synthetic half-hourly data.
    n = 96
    demand = [1.0 + 0.3 * math.sin(i / 4) ** 2 for i in range(n)]
    pv = [max(0.0, 2.0 * math.sin((i % 48 - 12) / 8)) for i in range(n)]
    ev = [0.0] * n
    return {
        "demand": demand,
        "pv": pv,
        "ev": ev,
        "data_resolution_min": 30,
        "pv_size_kwp": 3.3,
        "system_type": "battery_ev_pv",
        "fixed": False,
        "multi_year": True,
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


def test_run_endpoint(server):
    result = _post_json(server + "/api/run", _run_payload())
    assert result["n_days"] == 2
    assert result["summary"]["bill_pv_bess"] > 0
    assert len(result["cba"]) == 5
    assert len(result["series"]["soc"]) > 0
    for key in ("demand", "net_inc_ev", "pv", "ev", "net", "net_with_bess", "soc"):
        assert key in result["series"]
    assert result["multi_year"]["years"] >= 1
    assert len(result["multi_year"]["soh_end_of_year"]) == result["multi_year"]["years"]


def test_size_endpoint(server):
    payload = _run_payload()
    payload["sizing"] = {
        "pv_bounds": [2.0, 3.0],
        "bess_bounds": [2.4, 4.0],
        "pv_step": 0.5,
        "bess_step": 0.8,
    }
    result = _post_json(server + "/api/size", payload)
    assert 2.0 <= result["pv_size_kwp"] <= 3.0
    assert len(result["bess_units"]) == 3
    assert result["install_years"] == [2026, 2036, 2046]
    assert "project_npv" in result
    assert "project_aroi_pct" in result
    assert "project_npv_soh" in result
    assert "project_aroi_soh_pct" in result
    assert result["soh_lifetime_years"] > 0
    assert len(result["soh_bess_units"]) >= 1


def test_optimize_arbitrage_endpoint(server):
    result = _post_json(server + "/api/optimize-arbitrage", _run_payload())
    assert len(result["charge_fractions"]) == 4
    assert all(0.0 <= f <= 1.0 for f in result["charge_fractions"])
    assert result["npv"] >= result["baseline_npv"] - 1e-6


def test_run_rejects_short_profile(server):
    payload = {"demand": [1.0, 2.0], "tariff": {"hourly_prices": [10.0] * 24}}
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        _post_json(server + "/api/run", payload)
    assert excinfo.value.code == 400


def _tiny_xlsx() -> bytes:
    sheet = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        "<sheetData>"
        '<row r="1"><c r="A1"><v>1.5</v></c><c r="B1"><v>2.5</v></c><c r="C1"><v>0</v></c></row>'
        '<row r="2"><c r="A2"><v>3</v></c><c r="B2"><v>0</v></c><c r="C2"><v>1</v></c></row>'
        "</sheetData></worksheet>"
    )
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("xl/worksheets/sheet1.xml", sheet)
    return buffer.getvalue()


def test_parse_xlsx_endpoint(server):
    payload = {"content_base64": base64.b64encode(_tiny_xlsx()).decode()}
    result = _post_json(server + "/api/parse-xlsx", payload)
    assert result["rows"] == [[1.5, 2.5, 0.0], [3.0, 0.0, 1.0]]
