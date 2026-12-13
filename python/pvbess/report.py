"""Text report and figures for a PVBT run (mirrors the MATLAB console output)."""

from __future__ import annotations

import numpy as np

from pvbess.economics import CbaResult
from pvbess.model import PVBTResults


def _money(value: float) -> str:
    return f"£{value:,.2f}"


def _payback(value: float) -> str:
    return "N/A" if not np.isfinite(value) else f"{value:.0f}"


def _cba_block(title: str, result: CbaResult, lines: list[str]) -> None:
    lines.append("")
    lines.append(f"--- {title} ---")
    lines.append(f"Total savings:                    {_money(result.total_savings)}")
    lines.append(f"Net present value:                {_money(result.npv)}")
    lines.append(f"Annual return on investment:      {result.aroi_pct:.3f} %")
    lines.append(f"Discounted payback period:        {_payback(result.payback_years)} Years")
    lines.append(f"Required subsidy:                 {result.subsidy:.3f} {result.subsidy_unit}")

    details = result.details
    if "soh_at_end_pct" in details:
        lines.append(
            f"SoH at the end of lifetime:       {details['soh_at_end_pct']:.2f} %"
        )
    if "lifetime_years" in details:
        lines.append(f"Years of operation:               {details['lifetime_years']} Years")
    if "n_bess" in details:
        lines.append(f"Number of BESS:                   {details['n_bess']}")
        lines.append(
            "Years of installations:           "
            + " ".join(str(y) for y in details["install_years"])
        )
        lines.append(
            "BESS price for each installation: "
            + " ".join(f"{p:.0f}" for p in details["bess_prices"])
            + " £/kWh"
        )


def render_report(results: PVBTResults) -> str:
    """Build the textual summary of a PVBT run."""
    billing = results.billing
    econ = results.economics
    lines: list[str] = []

    lines.append("=" * 93)
    lines.append("Building data".center(93))
    lines.append("=" * 93)
    lines.append(f"Total annual consumption:              {results.demand_energy_kwh:,.3f} kWh/year")
    lines.append(f"Total PV annual generation:            {results.pv_energy_kwh:,.3f} kWh/year")
    lines.append(f"Tariff structure:                      {results.tariff_name}")
    lines.append(f"Data resolution:                       {60 / results.tau:.0f} minutes")
    lines.append("=" * 93)
    lines.append("Simulation results of the PVBT".center(93))
    lines.append("=" * 93)
    lines.append("One-year results")
    lines.append("-" * 93)
    lines.append(f"Electricity bill w/o PV w/o BESS:       {_money(billing.bill_no_pv_no_bess)}")
    lines.append(f"Electricity bill w/ PV w/o BESS:        {_money(billing.bill_pv_no_bess)}")
    lines.append(f"Electricity bill w/ PV w/ BESS:         {_money(billing.bill_pv_bess)}")
    lines.append(f"Curtailed PV power w/o BESS:            {billing.curtailed_without_bess_kwh:,.3f} kWh")
    lines.append(f"Curtailed PV power w/ BESS:             {billing.curtailed_with_bess_kwh:,.3f} kWh")
    lines.append(f"Exported PV power w/o BESS:             {billing.exported_without_bess_kwh:,.3f} kWh")
    lines.append(f"Exported PV power w/ BESS:              {billing.exported_with_bess_kwh:,.3f} kWh")
    lines.append(f"PV self-consumption w/o BESS:           {billing.self_consumption_without_bess_pct:,.3f} %")
    lines.append(f"PV self-consumption w/ BESS:            {billing.self_consumption_with_bess_pct:,.3f} %")
    lines.append(f"Premises self-sufficiency w/o BESS:     {billing.self_sufficiency_without_bess_pct:,.3f} %")
    lines.append(f"Premises self-sufficiency w/ BESS:      {billing.self_sufficiency_with_bess_pct:,.3f} %")
    lines.append(f"BESS state of health (SoH):             {results.degradation.soh * 100:,.3f} %")
    lines.append(f"BESS capacity loss this year:           {results.degradation.loss * 100:,.3f} %")
    lines.append(f"Rainflow cycles counted:               {results.degradation.n_cycles}")

    lines.append("")
    lines.append("=" * 93)
    lines.append("Annual savings")
    lines.append("-" * 93)
    lines.append(f"Annual saving from PV:                 {_money(results.annual_savings_pv)}")
    lines.append(f"Annual saving from BESS:               {_money(results.annual_savings_bess)}")

    _cba_block("PV cost-benefit analysis", econ.pv, lines)
    _cba_block("BESS CBA - warrantied lifetime", econ.bess_warranty, lines)
    _cba_block("BESS CBA - lifetime based on minimum SoH", econ.bess_soh, lines)
    _cba_block("PV+BESS CBA - warrantied BESS lifetime", econ.pv_bess_warranty, lines)
    _cba_block("PV+BESS CBA - SoH-based BESS lifetime", econ.pv_bess_soh, lines)
    lines.append("=" * 93)
    return "\n".join(lines)


def plot_results(results: PVBTResults):
    """Return the two MATLAB figures as matplotlib figures.

    Figure 1: net demand with and without BESS plus the BESS SoC.
    Figure 2: BESS capacity and SoH trajectory.
    """
    import matplotlib.pyplot as plt

    fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    net = results.dispatch.net_power_kw
    net_with = net + results.dispatch.charge_kw - results.dispatch.discharge_kw
    steps = np.arange(net.size)

    ax1.plot(steps, net_with, "r-", label="w/ BESS")
    ax1.plot(steps, net, "k", label="w/o BESS")
    ax1.set_xlabel("Time")
    ax1.set_ylabel("Power [kW]")
    soc_axis = ax1.twinx()
    soc_axis.step(steps, results.dispatch.soc[:-1], "b--", where="post", label="BESS SoC")
    soc_axis.set_ylabel("SoC [%]")
    ax1.legend(loc="upper right")

    ax2.plot(results.degradation.residual_capacity_kwh, "-", label="BESS capacity")
    ax2.set_xlabel("Cycle progress")
    ax2.set_ylabel("BESS Capacity [kWh]")
    soh_axis = ax2.twinx()
    soh_axis.plot(results.degradation.residual_capacity_percent, "--", label="SoH [%]")
    soh_axis.set_ylabel("SoH [%]")
    ax2.legend(loc="upper right")
    ax2.grid(True)
    fig1.tight_layout()
    return fig1
