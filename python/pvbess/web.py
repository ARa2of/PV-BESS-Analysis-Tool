"""Local web interface for the PV-BESS tool.

Run with::

    python -m pvbess.web

and open http://127.0.0.1:8765.  The server only uses the standard library
(plus numpy, already required by the package).
"""

from __future__ import annotations

import argparse
import base64
import dataclasses
import io
import json
import math
import webbrowser
import xml.etree.ElementTree as ET
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

import numpy as np

from pvbess.model import run_pvbt
from pvbess.multiyear import simulate_multi_year
from pvbess.pvgis import resample_to_resolution, typical_hourly_power
from pvbess.sizing import SizingOptions, optimize_charge_fractions, optimize_system
from pvbess.params import (
    BessParams,
    CbaParams,
    ControlParams,
    ModelOptions,
    PvParams,
    SimulationParams,
)
from pvbess.tariffs import Tariff

WEB_DIR = Path(__file__).resolve().parent.parent / "web"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _jsonable(value):
    if isinstance(value, float) and (math.isinf(value) or math.isnan(value)):
        return None
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {
            field.name: _jsonable(getattr(value, field.name))
            for field in dataclasses.fields(value)
        }
    if isinstance(value, np.ndarray):
        return [_jsonable(v) for v in value.tolist()]
    if isinstance(value, (np.floating, np.integer)):
        return _jsonable(value.item())
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def _read_xlsx(blob: bytes) -> list[list[float | None]]:
    """Minimal .xlsx reader (first sheet, numeric cells) using the stdlib."""
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in archive.namelist():
            root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            for item in root.findall("m:si", ns):
                shared.append("".join(t.text or "" for t in item.iter() if t.tag.endswith("}t")))

        sheet_name = next(
            n for n in archive.namelist() if n.startswith("xl/worksheets/sheet")
        )
        root = ET.fromstring(archive.read(sheet_name))

    rows: dict[int, dict[int, float | None]] = {}
    for cell in root.iter():
        if not cell.tag.endswith("}c"):
            continue
        ref = cell.attrib.get("r", "")
        letters = "".join(ch for ch in ref if ch.isalpha())
        row_index = int("".join(ch for ch in ref if ch.isdigit())) - 1
        col_index = 0
        for ch in letters:
            col_index = col_index * 26 + (ord(ch.upper()) - ord("A") + 1)
        col_index -= 1
        value_node = next((c for c in cell if c.tag.endswith("}v")), None)
        if value_node is None:
            continue
        try:
            value: float | None = float(value_node.text)
        except (TypeError, ValueError):
            value = None
        rows.setdefault(row_index, {})[col_index] = value

    if not rows:
        return []
    n_rows = max(rows) + 1
    n_cols = max(max(r) for r in rows.values()) + 1
    table = [[None] * n_cols for _ in range(n_rows)]
    for r, cols in rows.items():
        for c, v in cols.items():
            table[r][c] = v
    # Drop fully empty rows.
    return [row for row in table if any(v is not None for v in row)]


def _tariff_from_request(data: dict) -> Tariff:
    spec = data.get("tariff") or {}
    prices = spec.get("hourly_prices") or [16.6] * 24
    if len(prices) != 24:
        raise ValueError("hourly_prices must contain 24 values")
    summer_start = spec.get("low_tariff_start_hour_summer")
    summer_end = spec.get("low_tariff_end_hour_summer")
    return Tariff(
        name=str(spec.get("name", "custom")),
        standing_charge_p_per_day=float(spec.get("standing_charge_p_per_day", 22.0)),
        export_price_p_per_kwh=float(spec.get("export_price_p_per_kwh", 5.0)),
        export_limit_kw=float(spec.get("export_limit_kw", 3.68)),
        hourly_prices_p_per_kwh=tuple(float(p) for p in prices),
        low_tariff_start_hour=int(spec.get("low_tariff_start_hour", 1)),
        low_tariff_end_hour=int(spec.get("low_tariff_end_hour", 6)),
        arbitrage_enabled=bool(spec.get("arbitrage_enabled", True)),
        low_tariff_start_hour_summer=None if summer_start is None else int(summer_start),
        low_tariff_end_hour_summer=None if summer_end is None else int(summer_end),
    )


def _params_from_request(data: dict) -> SimulationParams:
    bess = data.get("bess") or {}
    cba = data.get("cba") or {}
    fixed = bool(data.get("fixed", True))
    return SimulationParams(
        data_resolution_min=int(data.get("data_resolution_min", 30)),
        bess=BessParams(
            capacity_kwh=float(bess.get("capacity_kwh", 6.5)),
            power_kw=float(bess.get("power_kw", 3.3)),
            dod=float(bess.get("dod", 0.945)),
            round_trip_efficiency=float(bess.get("round_trip_efficiency", 0.95)),
            inverter_efficiency=float(bess.get("inverter_efficiency", 0.95)),
            soh_min=float(bess.get("soh_min", 0.60)),
            warranty_years=float(bess.get("warranty_years", 10.0)),
            price_gbp_per_kwh=float(bess.get("price_gbp_per_kwh", 436.59)),
            fixed_price_gbp_per_kwh=float(bess.get("fixed_price_gbp_per_kwh", 70.875)),
        ),
        pv=PvParams(
            size_kwp=float(data.get("pv_size_kwp", 3.3)),
            cost_gbp_per_kwp=float(data.get("pv_cost_gbp_per_kwp", 1400.0)),
            lifetime_years=float(data.get("pv_lifetime_years", 30.0)),
        ),
        control=ControlParams(
            pth_charge=float(data.get("pth_charge", 0.0)),
            pth_discharge=float(data.get("pth_discharge", 0.0)),
            charge_fractions=tuple(
                float(f) for f in data.get("charge_fractions", (0.7, 0.23, 0.0, 0.45))
            ),
        ),
        cba=CbaParams(
            interest_rate=float(cba.get("interest_rate", 0.035)),
            electricity_inflation=float(cba.get("electricity_inflation", 0.02)),
            bess_price_decline=float(cba.get("bess_price_decline", 0.12)),
            installation_year=int(cba.get("installation_year", 2026)),
        ),
        options=ModelOptions.fixed() if fixed else ModelOptions.legacy(),
    )


def _system_profiles(data: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    demand = np.asarray(data["demand"], dtype=float)
    pv = np.asarray(data.get("pv") or np.zeros_like(demand), dtype=float)
    ev = np.asarray(data.get("ev") or np.zeros_like(demand), dtype=float)
    system = data.get("system_type", "battery_ev_pv")

    if system == "battery_only":
        pv = np.zeros_like(demand)
        ev = np.zeros_like(demand)
    elif system == "battery_pv":
        ev = np.zeros_like(demand)
    return demand, pv, ev


def _serialize_run(
    results, system_type: str = "battery_ev_pv", warranty_years: float = 10.0
) -> dict:
    billing = results.billing
    econ = results.economics
    cba_rows = [
        econ.pv,
        econ.bess_warranty,
        econ.bess_soh,
        econ.pv_bess_warranty,
        econ.pv_bess_soh,
    ]

    soc = results.dispatch.soc[:-1]
    net = results.dispatch.net_power_kw
    # Grid power: positive = import, negative = export.
    net_bess = (
        net + results.dispatch.charge_kw - results.dispatch.discharge_kw
    )
    stride = max(1, int(np.ceil(net.size / 1500)))

    return _jsonable(
        {
            "n_steps": int(net.size),
            "n_days": results.n_days,
            "tau": results.tau,
            "system_type": system_type,
            "pv_energy_kwh": results.pv_energy_kwh,
            "demand_energy_kwh": results.demand_energy_kwh,
            "summary": {
                "bill_no_pv_no_bess": billing.bill_no_pv_no_bess,
                "bill_pv_no_bess": billing.bill_pv_no_bess,
                "bill_pv_bess": billing.bill_pv_bess,
                "annual_saving_pv": results.annual_savings_pv,
                "annual_saving_bess": results.annual_savings_bess,
                "soh_pct": results.degradation.soh * 100,
                "annual_loss": results.degradation.loss,
                "bess_lifetime_years": warranty_years,
                # Linear projection of the annual loss over the entered lifetime.
                "soh_after_lifetime_pct": max(
                    0.0, 1.0 - results.degradation.loss * warranty_years
                )
                * 100,
                "n_cycles": results.degradation.n_cycles,
                "self_consumption_without_bess_pct": billing.self_consumption_without_bess_pct,
                "self_consumption_with_bess_pct": billing.self_consumption_with_bess_pct,
                "self_sufficiency_without_bess_pct": billing.self_sufficiency_without_bess_pct,
                "self_sufficiency_with_bess_pct": billing.self_sufficiency_with_bess_pct,
                "exported_without_bess_kwh": billing.exported_without_bess_kwh,
                "exported_with_bess_kwh": billing.exported_with_bess_kwh,
                "curtailed_without_bess_kwh": billing.curtailed_without_bess_kwh,
                "curtailed_with_bess_kwh": billing.curtailed_with_bess_kwh,
            },
            "cba": [
                {
                    "label": row.label,
                    "total_savings": row.total_savings,
                    "npv": row.npv,
                    "aroi_pct": row.aroi_pct,
                    "payback_years": row.payback_years,
                    "subsidy": row.subsidy,
                    "subsidy_unit": row.subsidy_unit,
                    "capex": row.capex,
                    "annual_saving": row.annual_saving,
                    "details": row.details,
                }
                for row in cba_rows
            ],
            "series": {
                "stride": stride,
                "demand": results.demand_kw[::stride],
                "net_inc_ev": (results.demand_kw + results.ev_kw)[::stride],
                "pv": results.pv_kw[::stride],
                "ev": results.ev_kw[::stride],
                "soc": soc[::stride],
                "net": net[::stride],
                "net_with_bess": net_bess[::stride],
                "charge": results.dispatch.charge_kw[::stride],
                "discharge": results.dispatch.discharge_kw[::stride],
                "soh_daily": results.degradation.daily_soh_percent,
            },
        }
    )


# ---------------------------------------------------------------------------
# HTTP server
# ---------------------------------------------------------------------------
class Handler(BaseHTTPRequestHandler):
    server_version = "PVBESS/0.1"

    def log_message(self, format, *args):  # noqa: A002 - stdlib signature
        print(f"[web] {self.address_string()} - {format % args}")

    # -- helpers -----------------------------------------------------------
    def _send_json(self, payload, status: int = 200) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _send_error_json(self, message: str, status: int = 400) -> None:
        self._send_json({"error": message}, status=status)

    def _send_static(self, path: Path) -> None:
        if not path.is_file():
            self._send_error_json("not found", status=404)
            return
        content_type = {
            ".html": "text/html; charset=utf-8",
            ".js": "application/javascript; charset=utf-8",
            ".css": "text/css; charset=utf-8",
            ".csv": "text/csv; charset=utf-8",
            ".png": "image/png",
            ".jpg": "image/jpeg",
            ".jpeg": "image/jpeg",
            ".svg": "image/svg+xml",
            ".ico": "image/x-icon",
        }.get(path.suffix, "application/octet-stream")
        body = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _read_body(self) -> dict:
        length = int(self.headers.get("Content-Length", 0))
        raw = self.rfile.read(length)
        return json.loads(raw.decode("utf-8")) if raw else {}

    # -- routes ------------------------------------------------------------
    def do_GET(self) -> None:  # noqa: N802 - stdlib signature
        path = urlparse(self.path).path
        if path in ("/", "/index.html"):
            self._send_static(WEB_DIR / "index.html")
            return
        self._send_static(WEB_DIR / path.lstrip("/"))

    def do_POST(self) -> None:  # noqa: N802 - stdlib signature
        path = urlparse(self.path).path
        try:
            data = self._read_body()
            if path == "/api/parse-xlsx":
                blob = base64.b64decode(data["content_base64"])
                rows = _read_xlsx(blob)
                self._send_json({"rows": rows})
                return
            if path == "/api/pv-profile":
                resolution = int(data.get("resolution_min", 30))
                hourly = typical_hourly_power(
                    lat=float(data["lat"]),
                    lon=float(data["lon"]),
                    kwp=float(data.get("kwp", 1.0)),
                    tilt=float(data.get("tilt", 35.0)),
                    azimuth=float(data.get("azimuth", 0.0)),
                )
                values = resample_to_resolution(hourly, resolution)
                self._send_json(
                    {
                        "values": values.tolist(),
                        "source": "PVGIS",
                        "annual_yield_kwh": float(values.sum() * resolution / 60.0),
                    }
                )
                return
            if path == "/api/optimize-arbitrage":
                demand, pv, ev = _system_profiles(data)
                params = _params_from_request(data)
                tariff = _tariff_from_request(data)
                result = optimize_charge_fractions(demand, pv, ev, tariff, params)
                self._send_json(_jsonable(result))
                return
            if path == "/api/size":
                demand, pv, ev = _system_profiles(data)
                params = _params_from_request(data)
                tariff = _tariff_from_request(data)
                # The sizing engine works with a 1 kWp profile: normalise the
                # loaded PV column by the PV size it corresponds to.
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
                self._send_json(payload)
                return
            if path == "/api/run":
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
                self._send_json(response)
                return
            self._send_error_json("unknown endpoint", status=404)
        except ValueError as exc:
            self._send_error_json(f"ValueError: {exc}", status=400)
        except Exception as exc:  # surfaced to the UI
            self._send_error_json(f"{type(exc).__name__}: {exc}", status=500)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pvbess.web", description="Local web UI for the PV-BESS tool."
    )
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args(argv)

    address = (args.host, args.port)
    server = ThreadingHTTPServer(address, Handler)
    url = f"http://{args.host}:{args.port}"
    print(f"PV-BESS web tool running at {url}  (Ctrl+C to stop)")
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping.")
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
