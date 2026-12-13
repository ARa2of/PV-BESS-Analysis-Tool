"""JSON bridge for the browser (Pyodide) build.

Each function takes a JSON string and returns a JSON string, mirroring the
HTTP endpoints of :mod:`pvbess.web`.  The static web page calls these through
Pyodide instead of ``fetch``.
"""

from __future__ import annotations

import base64
import json

from pvbess.model import run_pvbt
from pvbess.multiyear import simulate_multi_year
from pvbess.pvgis import resample_to_resolution, typical_hourly_power
from pvbess.sizing import SizingOptions, optimize_charge_fractions, optimize_system
from pvbess.web import (
    _jsonable,
    _params_from_request,
    _read_xlsx,
    _serialize_run,
    _system_profiles,
    _tariff_from_request,
)


def run(payload_json: str) -> str:
    """Same as ``POST /api/run``."""
    data = json.loads(payload_json)
    demand, pv, ev = _system_profiles(data)
    params = _params_from_request(data)
    tariff = _tariff_from_request(data)
    results = run_pvbt(demand, pv, ev, tariff, params)
    response = _serialize_run(
        results,
        str(data.get("system_type", "battery_ev_pv")),
        params.bess.warranty_years,
    )
    if data.get("multi_year"):
        response["multi_year"] = _jsonable(
            simulate_multi_year(demand, pv, ev, tariff, params)
        )
    return json.dumps(response)


def size(payload_json: str) -> str:
    """Same as ``POST /api/size``."""
    data = json.loads(payload_json)
    demand, pv, ev = _system_profiles(data)
    params = _params_from_request(data)
    tariff = _tariff_from_request(data)
    if params.pv.size_kwp > 0:
        pv = pv / params.pv.size_kwp
    spec = data.get("sizing") or {}
    options = SizingOptions(
        pv_bounds=tuple(spec.get("pv_bounds", (1.0, 6.0))),
        bess_bounds=tuple(spec.get("bess_bounds", (2.4, 14.0))),
        pv_step=float(spec.get("pv_step", 0.1)),
        bess_step=float(spec.get("bess_step", 0.2)),
        mode=str(spec.get("mode", "both")),
        optimize_charging=bool(spec.get("optimize_charging", True)),
    )
    result = optimize_system(demand, pv, ev, tariff, params, options)
    payload = _jsonable(result)
    payload["project_npv"] = result.project_npv
    payload["project_aroi_pct"] = result.project_aroi_pct
    payload["project_npv_soh"] = result.project_npv_soh
    payload["project_aroi_soh_pct"] = result.project_aroi_soh_pct
    payload["bess_lifetime_years"] = params.bess.warranty_years
    return json.dumps(payload)


def optimize_arbitrage(payload_json: str) -> str:
    """Same as ``POST /api/optimize-arbitrage``."""
    data = json.loads(payload_json)
    demand, pv, ev = _system_profiles(data)
    params = _params_from_request(data)
    tariff = _tariff_from_request(data)
    result = optimize_charge_fractions(demand, pv, ev, tariff, params)
    return json.dumps(_jsonable(result))


def pv_profile(payload_json: str) -> str:
    """Same as ``POST /api/pv-profile`` (only useful outside the browser)."""
    data = json.loads(payload_json)
    resolution = int(data.get("resolution_min", 30))
    hourly = typical_hourly_power(
        lat=float(data["lat"]),
        lon=float(data["lon"]),
        kwp=float(data.get("kwp", 1.0)),
        tilt=float(data.get("tilt", 35.0)),
        azimuth=float(data.get("azimuth", 0.0)),
    )
    values = resample_to_resolution(hourly, resolution)
    return json.dumps(
        {
            "values": values.tolist(),
            "source": "PVGIS",
            "annual_yield_kwh": float(values.sum() * resolution / 60.0),
        }
    )


def parse_xlsx(payload_json: str) -> str:
    """Same as ``POST /api/parse-xlsx``."""
    data = json.loads(payload_json)
    rows = _read_xlsx(base64.b64decode(data["content_base64"]))
    return json.dumps({"rows": rows})
