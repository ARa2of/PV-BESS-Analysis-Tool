"""The results of the PV-BESS Tool's operations, drawn with perdlit.

Ports of ``renderResults``, ``drawSohChart``, ``renderMultiYear``, ``renderSizing`` and
``decisionSummary`` in the PV-BESS Tool web app's ``app.js``. The functions read the JSON
the operations answer with and draw into the page's current block.
"""

from __future__ import annotations

import base64
import math
from typing import Any
from xml.sax.saxutils import escape

import perdlit as pl

from workflow import SIZING_MODES, SYSTEM_TYPES, TARIFF_PRESETS

#: Bar colours of the sizing timeline, the PERD violet for the PV and orchid shades for
#: the batteries. The SVG is an image, so it cannot read the page's colour tokens.
PV_BAR = "#7150c1"
BESS_BARS = ("#b35fd0", "#d46bd9", "#9358cc", "#c77ddd")
TIMELINE_INK = "#8c8279"
BAR_TEXT = "#fdfbf7"

#: The SoH below which a battery has reached its end of life.
SOH_MIN = 0.6


# ------------------------------------------------------------------------ formatting
def money(value: float | None) -> str:
    """Pounds without pence, as the web app's ``money``."""
    if value is None:
        return "N/A"
    return f"-£{abs(value):,.0f}" if value < 0 else f"£{value:,.0f}"


def money2(value: float | None) -> str:
    """Pounds and pence, as the web app's ``money2``."""
    if value is None:
        return "N/A"
    return f"-£{abs(value):,.2f}" if value < 0 else f"£{value:,.2f}"


def pct(value: float | None) -> str:
    return "N/A" if value is None else f"{value:.1f} %"


def num(value: float | None) -> str:
    return "N/A" if value is None else f"{value:.2f}"


def _round_half_up(value: float) -> int:
    return int(math.floor(value + 0.5))


def payback(row: dict[str, Any]) -> str:
    """Years to repay the investment, or N/A with the analysed horizon."""
    horizon = (row.get("details") or {}).get("payback_horizon_years")
    if row.get("payback_years") is None:
        return f"N/A (> {horizon:g} y)" if horizon else "N/A"
    return f"{row['payback_years']:.0f} y"


def analysis_inputs(inputs: dict[str, Any]) -> str:
    """The analysis's main inputs on one line, as the web app's report header."""
    system = inputs.get("system_type", "battery_ev_pv")
    parts = [
        f"{TARIFF_PRESETS[inputs['tariff']]['label'].split(' (')[0]} tariff",
        SYSTEM_TYPES.get(system, system),
        f"BESS {inputs['bess_capacity_kwh']:g} kWh / {inputs['bess_power_kw']:g} kW",
    ]
    if system != "battery_only":
        parts.append(f"PV {inputs['pv_size_kwp']:g} kWp")
    parts.append(f"discount rate {inputs['discount_rate_pct']:g} %")
    if inputs.get("multi_year"):
        parts.append("multi-year simulation")
    return " · ".join(parts)


def sizing_inputs(inputs: dict[str, Any]) -> str:
    """The sizing's search space and tariff on one line, as the web app's report header."""
    mode = inputs["mode"]
    parts = [SIZING_MODES[mode]]
    if mode != "bess":
        parts.append(f"PV {inputs['pv_lower_kwp']:g} to {inputs['pv_upper_kwp']:g} kWp")
    if mode != "pv":
        parts.append(f"BESS {inputs['bess_lower_kwh']:g} to {inputs['bess_upper_kwh']:g} kWh")
    parts.append(f"{TARIFF_PRESETS[inputs['tariff']]['label'].split(' (')[0]} tariff")
    parts.append(f"discount rate {inputs['discount_rate_pct']:g} %")
    return " · ".join(parts)


# -------------------------------------------------------------------------- analysis
def _days(count: int, stride: int, tau: float) -> list[float]:
    """Day of the year of thinned samples ``0 .. count - 1``, with ``tau`` steps per hour."""
    return [round(i * stride / tau / 24, 3) for i in range(count)]


def _profile_chart(data: dict[str, Any], key: str, title: str, unit: str, scale: float = 1.0) -> None:
    series = data["series"]
    values = series.get(key) or []
    pl.line_chart(
        {
            "Day": _days(len(values), series["stride"], data["tau"]),
            unit: [None if v is None else round(v * scale, 4) for v in values],
        },
        x="Day",
        y=unit,
        labels=[f"{title} · day of the year", unit],
        height=190,
        key=f"chart_{key}",
    )


def soh_projection(summary: dict[str, Any], multi_year: dict[str, Any] | None) -> None:
    """The SoH over the years: the linear decline of the simulated year, the multi-year
    simulation if run, the 60 % end-of-life limit, and the warranty as a dashed rule."""
    loss = summary["annual_loss"] or 0.0
    warranty = max(1, _round_half_up(summary["bess_lifetime_years"]))
    years_to_limit = math.ceil((1 - SOH_MIN) / loss) if loss > 0 else warranty
    simulated = [1.0, *multi_year["soh_end_of_year"]] if multi_year else None
    max_years = min(50, max(warranty, years_to_limit, len(simulated) - 1 if simulated else 0))
    years = list(range(max_years + 1))
    columns: dict[str, list[Any]] = {
        "Year": years,
        "Linear decline": [round(max(0.0, 1 - y * loss) * 100, 3) for y in years],
    }
    if simulated:
        columns["Multi-year simulation"] = [
            round(simulated[y] * 100, 3) if y < len(simulated) else None for y in years
        ]
    columns["60 % lower limit"] = [SOH_MIN * 100] * len(years)
    names = [name for name in columns if name != "Year"]
    pl.line_chart(
        columns,
        x="Year",
        y=names,
        legend=names,
        labels=["Years in service", "SoH [%]"],
        x_marks=[(warranty, f"Warranty {warranty} y")],
        height=260,
        key="chart_soh_projection",
    )


def fixed2(value: float) -> str:
    """A value to two decimals with thousands separators, without a sign on a rounded zero."""
    return f"{round(value, 2) + 0.0:,.2f}"


def analysis(data: dict[str, Any]) -> None:
    """The analysis's cards, tables and charts (``renderResults`` in ``app.js``)."""
    s = data["summary"]
    cards = pl.columns(5, gap="small")
    cards[0].metric("Bill with PV+BESS", money2(s["bill_pv_bess"]), delta="per year")
    cards[1].metric(
        "Saving vs no PV/BESS", money2(s["bill_no_pv_no_bess"] - s["bill_pv_bess"]), delta="per year"
    )
    cards[2].metric("BESS SoH", pct(s["soh_pct"]), delta="after 1 year")
    cards[3].metric(
        "PV self-consumption",
        pct(s["self_consumption_with_bess_pct"]),
        delta=f"w/o BESS {pct(s['self_consumption_without_bess_pct'])}",
    )
    cards[4].metric(
        "Self-sufficiency",
        pct(s["self_sufficiency_with_bess_pct"]),
        delta=f"w/o BESS {pct(s['self_sufficiency_without_bess_pct'])}",
    )

    pl.subheader("One-year results")
    left, right = pl.columns(2)
    left.table(
        [
            {"Bills and battery health": label, "Value": fixed2(value)}
            for label, value in (
                ("Electricity bill w/o PV, w/o BESS [£]", s["bill_no_pv_no_bess"]),
                ("Electricity bill w/ PV, w/o BESS [£]", s["bill_pv_no_bess"]),
                ("Electricity bill w/ PV and BESS [£]", s["bill_pv_bess"]),
                ("BESS state of health after 1 year [%]", s["soh_pct"]),
                (
                    f"BESS SoH after {s['bess_lifetime_years']:g} years (linear decline) [%]",
                    s["soh_after_lifetime_pct"],
                ),
            )
        ]
    )
    right.table(
        [
            {"PV export and curtailment": label, "kWh": fixed2(value)}
            for label, value in (
                ("Exported PV w/o BESS", s["exported_without_bess_kwh"]),
                ("Exported PV w/ BESS", s["exported_with_bess_kwh"]),
                ("Curtailed PV w/o BESS", s["curtailed_without_bess_kwh"]),
                ("Curtailed PV w/ BESS", s["curtailed_with_bess_kwh"]),
            )
        ]
    )
    # The six columns of the cost-benefit table need the full width.
    with pl.container():
        pl.subheader("Cost-benefit analyses")
        rows = data["cba"]
        if data.get("system_type") == "battery_only":
            rows = [row for row in rows if row["label"].startswith("BESS")]
        table = []
        for row in rows:
            detail = row.get("details") or {}
            label = row["label"]
            if detail.get("lifetime_years"):
                if label == "PV":
                    label += f" · {detail['lifetime_years']:g} y lifetime"
                elif label.startswith("BESS (warrantied"):
                    label += f" · {detail['lifetime_years']:g} y warranty"
                elif "SoH-based" in label:
                    label += f" · {detail['lifetime_years']:g} y expected"
            table.append(
                {
                    "Cost-benefit analysis": label,
                    "Total savings": money(row["total_savings"]),
                    "NPV": money(row["npv"]),
                    "AROI": f"{row['aroi_pct']:.2f} %",
                    "Payback": payback(row),
                    "Required subsidy": f"{num(row['subsidy'])} {row['subsidy_unit']}",
                }
            )
        pl.table(table)
        pl.caption(
            "A payback of N/A (> X y) marks an investment not repaid within the analysed "
            "lifetime X, namely the PV lifetime, the BESS warranty, the expected BESS lifetime "
            "or the PV project lifetime."
        )

    multi = data.get("multi_year")
    if multi:
        pl.subheader("Multi-year simulation (capacity fade)")
        lifetime = (
            "not reached within the horizon"
            if multi["lifetime_years"] is None
            else f"{multi['lifetime_years']:g} years"
        )
        pl.caption(
            f"Lifetime to the minimum SoH {lifetime} · NPV {money(multi['npv'])} · "
            f"AROI {multi['aroi_pct']:.2f} % · payback "
            + ("N/A" if multi["payback_years"] is None else f"{multi['payback_years']:.0f} y")
        )
        pl.dataframe(
            [
                {
                    "Year": f"Year {i + 1}",
                    "BESS capacity [kWh]": f"{multi['capacity_start_of_year'][i]:.2f}",
                    "SoH [%]": f"{soh * 100:.2f}",
                    "Annual saving [£]": f"{multi['annual_savings'][i]:,.0f}",
                    "Cumulative NPV [£]": f"{multi['cumulative_npv'][i]:,.0f}",
                }
                for i, soh in enumerate(multi["soh_end_of_year"])
            ],
            height=240,
        )

    pl.subheader("Profiles and battery operation")
    charts = (
        ("demand", "Demand (no PV/EV)", "kW", 1.0),
        ("net_inc_ev", "Net demand (inc EV)", "kW", 1.0),
        ("net", "Net demand (inc EV & PV)", "kW", 1.0),
        ("net_with_bess", "Net demand (inc EV, PV & BESS)", "kW", 1.0),
        ("pv", "PV generation", "kW", 1.0),
        ("soc", "BESS state of charge", "SoC [%]", 100.0),
    )
    for first, second in zip(charts[::2], charts[1::2]):
        a, b = pl.columns(2, gap="small")
        with a:
            _profile_chart(data, *first)
        with b:
            _profile_chart(data, *second)
    soh_daily = data["series"].get("soh_daily") or []
    a, b = pl.columns(2, gap="small")
    with a:
        if len(soh_daily) > 1:
            pl.line_chart(
                {"Day": list(range(1, len(soh_daily) + 1)), "SoH [%]": [round(v, 4) for v in soh_daily]},
                x="Day",
                y="SoH [%]",
                labels=["BESS SoH over the simulated year · day", "SoH [%]"],
                height=190,
                key="chart_soh_year",
            )
    with b:
        soh_projection(s, multi)


# ---------------------------------------------------------------------------- sizing
def timeline_svg(
    units: list[dict[str, Any]], years: list[int], pv_size: float, start_year: int, project_years: float
) -> str:
    """The project timeline as an SVG data URI, the PV over the project and one bar per
    battery from its installation to its replacement (``timeline`` in ``app.js``)."""
    end_year = start_year + project_years
    width, label_width, right, top = 760, 76, 14, 12
    row_height, gap = 26, 8
    track = width - label_width - right
    rows = [("PV", 0.0, float(project_years), f"{pv_size:.1f} kWp", PV_BAR)]
    for k, unit in enumerate(units):
        start = years[k] if k < len(years) else start_year + k * 10
        end = years[k + 1] if k + 1 < len(years) else end_year
        rows.append(
            (
                f"BESS #{k + 1}",
                float(start - start_year),
                float(end - start),
                f"{unit['capacity_kwh']:.1f} kWh · {start:g}-{end:g}",
                BESS_BARS[k % len(BESS_BARS)],
            )
        )
    height = top + len(rows) * (row_height + gap) + 22
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Inter, system-ui, sans-serif" font-size="12">'
    ]
    for index, (label, offset, span, text, colour) in enumerate(rows):
        y = top + index * (row_height + gap)
        x = label_width + track * offset / project_years
        w = max(track * span / project_years, 2.0)
        parts.append(
            f'<text x="{label_width - 10}" y="{y + row_height / 2 + 4}" text-anchor="end" '
            f'fill="{TIMELINE_INK}" font-weight="600">{escape(label)}</text>'
            f'<rect x="{label_width}" y="{y}" width="{track}" height="{row_height}" rx="7" '
            f'fill="{TIMELINE_INK}" fill-opacity="0.12"/>'
            f'<rect x="{x:.1f}" y="{y}" width="{w:.1f}" height="{row_height}" rx="7" fill="{colour}"/>'
        )
        if w > 7 * len(text) + 16:
            parts.append(
                f'<text x="{x + 10:.1f}" y="{y + row_height / 2 + 4}" fill="{BAR_TEXT}" '
                f'font-weight="600">{escape(text)}</text>'
            )
    scale = [start_year, *range(start_year + 10, int(end_year), 10), end_year]
    y = top + len(rows) * (row_height + gap) + 10
    for year in scale:
        x = label_width + track * (year - start_year) / project_years
        anchor = "start" if year == start_year else "end" if year == end_year else "middle"
        parts.append(
            f'<text x="{x:.1f}" y="{y}" text-anchor="{anchor}" fill="{TIMELINE_INK}">{year:g}</text>'
        )
    parts.append("</svg>")
    return "data:image/svg+xml;base64," + base64.b64encode("".join(parts).encode()).decode()


def _units_table(units: list[dict[str, Any]], years: list[int]) -> None:
    pl.table(
        [
            {
                "BESS": f"#{k + 1}",
                "Year": str(years[k]) if k < len(years) else "-",
                "Price [£/kWh]": f"{u['price_gbp_per_kwh']:.0f}",
                "Size [kWh]": f"{u['capacity_kwh']:.2f}",
                "Power [kW]": f"{u['power_kw']:.2f}",
                "Lifetime [y]": f"{u['lifetime_years']:.0f}",
                "Annual saving": money(u["annual_savings_gbp"]),
                "SoH at end": f"{u['soh_at_end_pct']:.1f} %",
                "NPV": money(u["npv"]),
                "AROI": f"{u['aroi_pct']:.2f} %",
            }
            for k, u in enumerate(units)
        ]
    )


def _decision_summary(data: dict[str, Any]) -> None:
    """Extra indicators for the decision (``decisionSummary`` in ``app.js``)."""

    def saving(units: list[dict[str, Any]]) -> float:
        return sum(u["annual_savings_gbp"] for u in units)

    def capex(units: list[dict[str, Any]]) -> float:
        return sum(u["capex"] for u in units)

    rows = [
        ("PV AROI (Only)", f"{data['pv_aroi_pct']:.2f} %"),
        ("Annual saving, PV (Only)", money(data["pv_annual_savings_gbp"])),
    ]
    warranty, soh = data["bess_units"], data["soh_bess_units"]
    if warranty:
        rows += [
            ("Project AROI, warranty lifetime", f"{data['project_aroi_pct']:.2f} %"),
            ("Project AROI, SoH-based lifetime", f"{data['project_aroi_soh_pct']:.2f} %"),
            ("BESS (Only) saving, sum over units (warranty)", money(saving(warranty))),
            ("BESS (Only) saving, sum over units (SoH-based)", money(saving(soh))),
            ("PV+BESS saving, sum over units (warranty)", money(data["pv_annual_savings_gbp"] + saving(warranty))),
            ("PV+BESS saving, sum over units (SoH-based)", money(data["pv_annual_savings_gbp"] + saving(soh))),
            ("BESS (Only) capital cost (warranty)", money(capex(warranty))),
            ("BESS (Only) capital cost (SoH-based)", money(capex(soh))),
            ("Battery vs no battery, warranty", money(data["project_npv"] - data["pv_npv"])),
            ("Battery vs no battery, SoH-based", money(data["project_npv_soh"] - data["pv_npv"])),
        ]
    pl.table([{"Indicator": label, "Value": value} for label, value in rows])


def _scenario(
    data: dict[str, Any],
    label: str,
    lifetime: str,
    units: list[dict[str, Any]],
    years: list[int],
    npv: float,
    aroi: float,
) -> None:
    start_year = years[0] if years else int(data["inputs"]["installation_year"])
    pl.subheader(f"{label} ({lifetime}) · {len(units)} BESS")
    pl.caption(f"Project NPV {money(npv)} · AROI {aroi:.2f} %")
    pl.image(
        timeline_svg(units, years, data["pv_size_kwp"], start_year, data.get("project_years") or 30),
        caption=f"Project timeline, {label if label.startswith('SoH') else label.lower()}",
    )
    _units_table(units, years)


def sizing(data: dict[str, Any]) -> None:
    """The sizing's cards, decision summary and scenarios (``renderSizing`` in ``app.js``)."""
    mode = data["mode"]
    units = data["bess_units"]
    pv_label = "PV+BESS" if mode == "pv" else "PV (Only)"
    cards = pl.columns(4 if units else 2, gap="small")
    cards[0].metric(
        "PV size (fixed)" if mode == "bess" else "Optimal PV size", f"{data['pv_size_kwp']:.1f} kWp"
    )
    cards[1].metric(f"{pv_label} NPV", money(data["pv_npv"]))
    if units:
        cards[2].metric("Project NPV, warranty", money(data["project_npv"]))
        cards[3].metric("Project NPV, SoH-based", money(data["project_npv_soh"]))
    pv_payback = "N/A" if data["pv_payback_years"] is None else f"{data['pv_payback_years']:.0f} y"
    pl.caption(
        f"{pv_label} · NPV {money(data['pv_npv'])} · AROI {data['pv_aroi_pct']:.2f} % · "
        f"payback {pv_payback} · annual saving {money(data['pv_annual_savings_gbp'])}"
    )
    fractions = data.get("charge_fractions") or []
    if fractions and units:
        seasons = ("winter", "spring", "summer", "autumn")
        pl.caption(
            "Night charging (optimised) · "
            + " · ".join(f"{season} {_round_half_up(f * 100)} %" for season, f in zip(seasons, fractions))
        )

    pl.subheader("Decision summary")
    _decision_summary(data)
    if units:
        _scenario(
            data,
            "Warranty lifetime",
            f"{data['bess_lifetime_years']:.0f} y",
            units,
            data["install_years"],
            data["project_npv"],
            data["project_aroi_pct"],
        )
    if data["soh_bess_units"]:
        _scenario(
            data,
            "SoH-based lifetime",
            "per BESS",
            data["soh_bess_units"],
            data["soh_install_years"],
            data["project_npv_soh"],
            data["project_aroi_soh_pct"],
        )


# ----------------------------------------------------------------------------- notes
ANALYSIS_NOTES = """**Method.** The tool takes one year of demand, PV and EV power and simulates the battery step by step under the tariff [1]. A threshold rule charges the battery from surplus PV, discharges it while the household draws from the grid (after the night window if night charging is on), and charges a seasonal share of the free capacity at the night rate. Rainflow counting of the state of charge [3] feeds the Li-ion ageing model of Xu et al. [2], and the bills with and without the system give the savings.
**Your data.** One row per time step holds up to three columns of power in kW, namely demand (heat pump included), PV generation and EV charging, at 10, 30 or 60 minutes. One year is recommended. Excel files are read from the first sheet, small negative readings are clipped to zero, and a coarser resolution averages whole blocks of the original samples without changing the number of days.
**Generated profiles.** The demand estimate is (900 + 950 × occupants) × dwelling factor plus electric heating, calibrated around Ofgem's typical consumption values [8] and shaped after domestic demand models such as CREST [9]. The built-in PV model combines the Haurwitz clear-sky irradiance [11], air-mass attenuation [13] and an isotropic sky [12] with a monthly UK clearness, for about 860 kWh/kWp in Belfast and 975 kWh/kWp in London at 35° facing south. PVGIS [7] averages the last five years of the European Commission's satellite data. EV charging follows the weekly mileage at 3.5 mi/kWh and the ERM charging-behaviour study [5], heavier in winter and not smart-scheduled.
**Tariffs and costs.** The defaults are Power NI's VAT-inclusive rates of November 2026 [15], Naked Solar's installed prices [14] of about £1,421/kWh for the battery and £1,700/kWp for the PV, and current UK economic conditions [16]. 15 % of the battery price is a fixed cost that does not fall over time. Summer runs from April to September, and exports above the export limit are curtailed.
**Battery health.** The state of health (SoH) is the share of the original capacity still available. The single simulated year gives a linear decline, and the optional multi-year simulation re-runs the years with the faded capacity until the SoH reaches 60 %.
**Investment results.** The NPV is the discounted savings minus the cost, the AROI the NPV over the cost and the years, the payback the year in which the savings repay the cost, and the required subsidy the support per kW or kWh that brings the NPV to zero. Five appraisals cover the PV, the BESS over its warranty, the BESS over its expected lifetime from degradation, and the PV+BESS over both lifetimes.
**Limitations.** The same weather and load year repeats, there is no outage, backup or import-limit modelling, and the ageing model is a published approximation, not a guarantee for any product. Prices and tariffs are a snapshot. The results are indicative and no substitute for engineering design or financial advice."""

SIZING_NOTES = """**Method.** For the candidate sizes on a grid, the tool runs the full one-year simulation of the Analysis tab [1] and keeps the size of the largest NPV, the PV first and then the battery for each replacement. The steps are 0.1 kWp for the PV and 0.2 kWh for the battery, and the search is deterministic. The battery power follows the capacity through the UK market regression P = 1.245 + 0.304 E in kW and kWh, and the default bounds of 1 to 6 kWp and 4.5 to 13.5 kWh cover the UK's single-unit market [14].
**Modes.** A new system sizes the PV and then the batteries. The PV-only mode keeps the battery in the sidebar and maximises the combined PV+BESS NPV. The BESS-only mode keeps the PV size of the PV generator and sizes the batteries.
**Two lifetime scenarios.** One scenario replaces the battery at its warranty lifetime, the other at its expected lifetime from degradation, the year the SoH reaches 60 % [2, 3]. In the second scenario the lifetime of the batteries chains the replacements, so the two scenarios can differ in the number and the sizes of the batteries.
**Night charging.** The four seasonal night-charging shares are an output of the sizing, tuned on the first battery for the largest BESS return, so the sidebar hides them in the modes that size the battery.
**Assumptions and limits.** In the modes that size the PV, the PV column is divided by the PV size of the PV generator into a per-kWp profile. The same year repeats over the 30-year project. The project NPV sums the batteries' NPVs as if installed in year 0, without discounting the replacements, so it is optimistic (the Analysis tab discounts them). EV charging is not smart-scheduled, and prices and tariffs [15, 16] are a snapshot."""

REFERENCES = """- [1] A. A. R. Mohamed, R. J. Best, X. A. Liu, D. J. Morrow, "A Comprehensive Robust Techno-Economic Analysis and Sizing Tool for the Small-Scale PV and BESS," IEEE Transactions on Energy Conversion, 2021, [doi:10.1109/TEC.2021.3107103](https://doi.org/10.1109/TEC.2021.3107103)
- [2] B. Xu, A. Oudalov, A. Ulbig, G. Andersson, D. S. Kirschen, "Modeling of Lithium-Ion Battery Degradation for Cell Life Assessment," IEEE Transactions on Smart Grid 9(2), 2018, [doi:10.1109/TSG.2016.2578950](https://doi.org/10.1109/TSG.2016.2578950)
- [3] ASTM E1049-85, "Standard Practices for Cycle Counting in Fatigue Analysis"
- [4] J. A. Duffie, W. A. Beckman, *Solar Engineering of Thermal Processes*, Wiley
- [5] ERM, [*EV Charging Behaviour Study, Final Report*](https://www.erm.com/contentassets/553cd40a6def42b196e32e4d70e149a1/ev-charging-behaviour-study.pdf)
- [6] S. Pfenninger, I. Staffell, "Long-term patterns of European PV output using 30 years of validated hourly reanalysis and satellite data," Energy 114, 2016, [Renewables.ninja](https://www.renewables.ninja/)
- [7] T. Huld et al., "Mapping the performance of PV modules, effects of module type and data averaging," Solar Energy 84, 2010, [PVGIS](https://re.jrc.ec.europa.eu/pvg_tools/)
- [8] Ofgem, *Typical Domestic Consumption Values*, [ofgem.gov.uk](https://www.ofgem.gov.uk/)
- [9] I. Richardson, M. Thomson, D. Infield, C. Clifford, "Domestic electricity use: A high-resolution energy demand model," Energy and Buildings 42(10), 2010
- [10] Low Carbon London household electricity demand data, [London Datastore](https://data.london.gov.uk/)
- [11] B. Haurwitz, "Insolation in relation to cloudiness and cloud density," Journal of Meteorology, 1945
- [12] B. Y. H. Liu, R. C. Jordan, "The interrelationship and characteristic distribution of direct, diffuse and total solar radiation," Solar Energy 4(3), 1960
- [13] A. B. Meinel, M. P. Meinel, *Applied Solar Energy*, Addison-Wesley, 1976
- [14] Naked Solar, [solar battery storage comparison](https://nakedsolar.co.uk/storage/) and [pricing guide](https://nakedsolar.co.uk/pricing/), accessed December 2026
- [15] Power NI, [electricity unit rates](https://powerni.co.uk/compare-electricity-ni/unit-rates/), [Economy 7](https://powerni.co.uk/help/tariffs-rates/economy-7/) and [microgeneration export tariff](https://powerni.co.uk/renewables/microgeneration/tariff-rates/), accessed December 2026
- [16] Bank of England, ["Interest rates and Bank Rate"](https://www.bankofengland.co.uk/monetary-policy/interest-rates-and-bank-rate) and Monetary Policy Report, November 2026"""


def notes(text: str) -> None:
    """The tab's data, resources and assumptions, with the references."""
    with pl.expander("Data, resources and assumptions"):
        for paragraph in text.split("\n"):
            pl.markdown(paragraph)
        pl.markdown("**References**")
        pl.markdown(REFERENCES)
