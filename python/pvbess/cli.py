"""Command line interface for the PVBT port."""

from __future__ import annotations

import argparse
import dataclasses
import json
import math

import numpy as np

from pvbess.model import PVBTResults, load_profile, run_pvbt
from pvbess.params import ControlParams, ModelOptions, SimulationParams
from pvbess.report import render_report
from pvbess.tariffs import Tariff


def _to_jsonable(value):
    """Recursively convert results (dataclasses, numpy) to JSON-safe data."""
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {
            field.name: _to_jsonable(getattr(value, field.name))
            for field in dataclasses.fields(value)
        }
    if isinstance(value, np.ndarray):
        return [_to_jsonable(v) for v in value.tolist()]
    if isinstance(value, (np.floating, np.integer)):
        return _to_jsonable(value.item())
    if isinstance(value, float):
        return None if math.isinf(value) or math.isnan(value) else value
    if isinstance(value, (list, tuple)):
        return [_to_jsonable(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _to_jsonable(v) for k, v in value.items()}
    return value


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pvbess",
        description="PV-BESS techno-economic analysis (Python port of PVBT).",
    )
    parser.add_argument(
        "--inputs", required=True, help="CSV with columns demand_kw, pv_kw, ev_kw"
    )
    parser.add_argument(
        "--data-res", type=int, default=30, help="data resolution in minutes (default 30)"
    )
    parser.add_argument(
        "--tariff", default="TT", choices=["FT", "DT", "TT"], help="tariff structure"
    )
    parser.add_argument("--bess", type=float, default=None, help="BESS capacity [kWh]")
    parser.add_argument("--pv", type=float, default=None, help="PV size [kWp]")
    parser.add_argument("--pthc", type=float, default=0.0, help="charge threshold [kW]")
    parser.add_argument("--pthd", type=float, default=0.0, help="discharge threshold [kW]")
    parser.add_argument(
        "--no-arbitrage", action="store_true", help="disable low-tariff charging"
    )
    parser.add_argument(
        "--pcns",
        default=None,
        help="night charge fractions in %% for winter,spring,summer,autumn "
        "(default 70,23,0,45)",
    )
    parser.add_argument(
        "--fixed",
        action="store_true",
        help="use the corrected behaviour instead of the legacy MATLAB quirks",
    )
    parser.add_argument("--json", default=None, help="write all results as JSON")
    parser.add_argument("--plot", action="store_true", help="show result figures")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    demand, pv, ev = load_profile(args.inputs)
    tariff = Tariff.from_name(args.tariff)

    default_control = ControlParams()
    fractions = default_control.charge_fractions
    if args.no_arbitrage:
        fractions = (0.0, 0.0, 0.0, 0.0)
    elif args.pcns:
        parts = [float(v) / 100 for v in args.pcns.split(",")]
        if len(parts) != 4:
            raise SystemExit("--pcns expects four values: winter,spring,summer,autumn")
        fractions = tuple(parts)
    control = ControlParams(
        pth_charge=args.pthc,
        pth_discharge=args.pthd,
        discharge_after_low_tariff=default_control.discharge_after_low_tariff,
        charge_fractions=fractions,
    )
    params = SimulationParams(
        data_resolution_min=args.data_res,
        control=control,
        options=ModelOptions.fixed() if args.fixed else ModelOptions.legacy(),
    )

    results: PVBTResults = run_pvbt(
        demand,
        pv,
        ev,
        tariff,
        params,
        pv_size_kwp=args.pv,
        bess_capacity_kwh=args.bess,
    )
    print(render_report(results))

    if args.json:
        with open(args.json, "w", encoding="utf-8") as handle:
            json.dump(_to_jsonable(results), handle, indent=2)
        print(f"\nResults written to {args.json}")

    if args.plot:
        import matplotlib.pyplot as plt

        from pvbess.report import plot_results

        plot_results(results)
        plt.show()

    return 0
