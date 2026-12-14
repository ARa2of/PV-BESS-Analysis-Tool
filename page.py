"""The PV-BESS Tool's page: the web app's Analysis and Sizing tools as two tabs.

The sidebar holds the inputs both tools share, as the web app's left panel does: the data
(an upload, the generators and the resolution), the battery, the PV, the economic
assumptions, the tariff and the night charging. The tabs hold what is particular to each
tool, its run button and its results. ``run_analysis``, ``run_sizing`` and
``optimize_night_charging`` run as jobs on the workspace, and the results are drawn from
the JSON they answer with (``views.py``).

The tabs are lazy: a switch reruns the page, so the sidebar hides the fields the active
tool decides itself (the battery size and the night charging while the sizing sizes the
battery), as the web app does.
"""

import json
import time

import perdlit as pl

import profiles as pf
import views
from workflow import (
    SIZING_MODES,
    SYSTEM_TYPES,
    TARIFF_PRESETS,
    optimize_night_charging,
    run_analysis,
    run_sizing,
)

RESOLUTION_LABELS = {10: "10 min", 30: "30 min", 60: "60 min"}
HOUSE_LABELS = {spec["label"]: key for key, spec in pf.HOUSE_TYPES.items()}
HEATING_LABELS = {label: key for key, label in pf.HEATING.items()}
SYSTEM_LABELS = {label: key for key, label in SYSTEM_TYPES.items()}
MODE_LABELS = {label: key for key, label in SIZING_MODES.items()}
TARIFF_LABELS = {preset["label"]: key for key, preset in TARIFF_PRESETS.items()}
SEASONS = ("winter", "spring", "summer", "autumn")
NIGHT_DEFAULTS = {"winter": 70, "spring": 23, "summer": 0, "autumn": 45}
MODE_HINTS = {
    "both": "Sizes the PV first, then the BESS for each replacement year.",
    "pv": "Keeps the BESS in the sidebar as it is and finds the best PV size.",
    "bess": "Keeps the PV size of the PV generator and finds the best BESS sizes.",
}
FILE_HELP = "One row per time step, demand, PV and EV in kW."

state = pl.session_state
state.setdefault("session_started", time.time())
if "profile" not in state:
    state["profile"] = pf.typical_example(30)
profile: pf.Profile = state["profile"]


def set_profile(new: pf.Profile, message: str | None = None) -> None:
    """Make ``new`` the session's profile and draw the page again from it."""
    state["profile"] = new
    state["message"] = message
    pl.set_value("resolution", RESOLUTION_LABELS.get(new.resolution, "30 min"))
    pl.rerun()


def profiles_csv() -> str:
    """The session's profile as the operations read it, built once per profile."""
    if state.get("csv_of") is not profile:
        state["csv"], state["csv_of"] = pf.to_csv(profile), profile
    return state["csv"]


def run_line(run: pl.Run, idle: str) -> None:
    """A run's state in words: idle, running, finished with its time, or failed with the error."""
    if run.state == "running":
        pl.caption(f"Running since {time.strftime('%H:%M:%S', time.gmtime(run.started_at))} UTC…")
    elif run.state == "error":
        pl.markdown(f"⚠ **The run failed.** `{run.error}`")
    elif run.state == "done" and run.started_at and run.finished_at:
        pl.caption(f"Finished in {run.finished_at - run.started_at:.1f} s.")
    elif run.state == "detached":
        pl.caption("The page restarted while this run was going. Run it again for its results.")
    else:
        pl.caption(idle)


def result_of(run: pl.Run, kind: str | None = None) -> dict | None:
    """The JSON a finished run answered with, from its last output of ``kind`` if given."""
    if run.state != "done":
        return None
    if kind is None:
        text = run.result
    else:
        text = next((o[3] for o in reversed(run.outputs) if isinstance(o, (list, tuple)) and o[0] == kind), None)
    return json.loads(text) if isinstance(text, str) else None


# ------------------------------------------------------------------------ toolbar
with pl.toolbar:
    if pl.action(
        "Typical example",
        icon="refresh",
        key="example",
        help="A UK household of two (2,800 kWh a year), 3.3 kWp of PV in Belfast and an EV charged weekly",
    ):
        pl.set_value("pv_kwp", 3.3)
        set_profile(pf.typical_example(profile.resolution))

analysis_tab, sizing_tab = pl.tabs(["PV-BESS Analysis", "PV-BESS Sizing"], key="tool", lazy=True)
sizing = sizing_tab.active

if sizing:
    with sizing_tab:
        sizing_card = pl.container(border=True)
        with sizing_card:
            mode = MODE_LABELS[pl.selectbox("What do you want to size?", list(MODE_LABELS), key="sizing_mode")]
            pl.caption(MODE_HINTS[mode])
else:
    mode = "both"
    with analysis_tab:
        analysis_card = pl.container(border=True)
        with analysis_card:
            left, right = pl.columns([3, 2])
            with left:
                system_type = SYSTEM_LABELS[
                    pl.radio("System", list(SYSTEM_LABELS), index=2, horizontal=True, key="system")
                ]
            with right:
                multi_year = pl.checkbox(
                    "Multi-year simulation with capacity fade",
                    key="multi_year",
                    help="Re-simulates the battery year after year with its faded capacity until "
                    "the SoH reaches 60 %. Adds a few seconds.",
                )
        state["_system"] = system_type
sizes_bess = sizing and mode != "pv"
sizes_pv = sizing and mode != "bess"

# Values an optimisation of the night charging found, applied before the fields are drawn.
for season, value in (state.pop("pending_night", None) or {}).items():
    pl.set_value(f"night_{season}", value)

# ------------------------------------------------------------------------ sidebar
with pl.sidebar:
    pl.header("Data")
    pl.caption(pf.status(profile))
    if state.get("message"):
        pl.markdown(f"⚠ {state['message']}")

    upload = pl.file_uploader("Upload a CSV or Excel file", type=["csv", "xlsx"], key="upload", help=FILE_HELP)
    if upload is not None and state.get("upload_id") != (upload.name, upload.size, hash(upload.data)):
        state["upload_id"] = (upload.name, upload.size, hash(upload.data))
        rows = pf.read_table(upload.name, upload.data)
        if not rows:
            state["upload_rows"] = None
            state["message"] = f"{upload.name} holds no numeric rows."
            pl.rerun()
        state["upload_rows"], state["upload_name"] = rows, upload.name
        count = pf.column_count(rows)
        pl.set_value("map_demand", "Column 1")
        pl.set_value("map_pv", "Column 2" if count > 1 else "none")
        pl.set_value("map_ev", "Column 3" if count > 2 else "none")
        demand, pv, ev = pf.map_columns(rows, 0, 1 if count > 1 else None, 2 if count > 2 else None)
        set_profile(pf.from_columns(demand, pv, ev, upload.name, fallback_resolution=profile.resolution))

    rows = state.get("upload_rows")
    if rows:
        with pl.expander(f"Columns of {state['upload_name']}"):
            count = pf.column_count(rows)
            pl.table(
                [{"#": i + 1, **{f"Col {c + 1}": row[c] if c < len(row) else "" for c in range(count)}} for i, row in enumerate(rows[:5])]
            )
            columns = [f"Column {c + 1}" for c in range(count)]
            picked = [
                pl.selectbox("Demand column", columns, key="map_demand"),
                pl.selectbox("PV column", ["none", *columns], key="map_pv"),
                pl.selectbox("EV column", ["none", *columns], key="map_ev"),
            ]
            if pl.action("Apply mapping", icon="check", key="apply_mapping"):
                index = [None if label == "none" else columns.index(label) for label in picked]
                demand, pv, ev = pf.map_columns(rows, *index)
                set_profile(
                    pf.from_columns(demand, pv, ev, state["upload_name"], fallback_resolution=profile.resolution)
                )

    resolution_label = pl.selectbox(
        "Data resolution",
        list(RESOLUTION_LABELS.values()),
        index=1,
        key="resolution",
        help="Detected on loading, a change resamples coarser.",
    )
    resolution = int(resolution_label.split()[0])
    if resolution != profile.resolution:
        try:
            set_profile(pf.resample(profile, resolution), state.get("message"))
        except ValueError as error:
            state["message"] = str(error)
            pl.set_value("resolution", RESOLUTION_LABELS[profile.resolution])
            pl.rerun()

    pl.header("Generate profiles")
    with pl.expander("Demand"):
        a, b = pl.columns(2, gap="small")
        people = a.number_input("People", 1, 8, 3, key="house_people")
        house = HOUSE_LABELS[b.selectbox("House", list(HOUSE_LABELS), index=2, key="house_type")]
        heating = HEATING_LABELS[pl.selectbox("Heating", list(HEATING_LABELS), key="house_heating")]
        estimate = pf.estimate_annual_demand(people, house, heating)
        if state.get("house_signature") != (people, house, heating):
            # The annual demand follows the household settings, as in the web app.
            state["house_signature"] = (people, house, heating)
            pl.set_value("house_kwh", estimate)
        a, b = pl.columns(2, gap="small")
        annual_kwh = a.number_input("Annual kWh", 0, None, 3750, 10, key="house_kwh")
        house_seed = b.number_input("Seed", 0, None, 1, key="house_seed")
        pl.caption(f"Estimated ≈ {estimate:,} kWh/year for this household.")
        if pl.action("Generate demand", icon="play", key="generate_demand"):
            if not annual_kwh > 0:
                state["message"] = "Enter a positive annual demand (or use the estimate)."
                pl.rerun()
            set_profile(
                pf.with_generated(
                    profile,
                    "demand",
                    pf.household_demand(annual_kwh, people, heating, house_seed, profile.resolution),
                    profile.resolution,
                )
            )

    with pl.expander("PV"):
        source = pl.radio("Source", ["Built-in (offline)", "PVGIS (online)"], horizontal=True, key="pv_source")
        city = pl.selectbox("City", list(pf.UK_CITIES), key="pv_city")
        if state.get("pv_city") != city:
            state["pv_city"] = city
            pl.set_value("pv_lat", pf.UK_CITIES[city][0])
            pl.set_value("pv_lon", pf.UK_CITIES[city][1])
        a, b = pl.columns(2, gap="small")
        lat = a.number_input("Latitude", -90.0, 90.0, 54.60, 0.01, key="pv_lat")
        lon = b.number_input("Longitude", -180.0, 180.0, -5.93, 0.01, key="pv_lon")
        pv_kwp = pl.number_input(
            "Size of this PV profile [kWp]" if sizes_pv else "Size [kWp]",
            0.0,
            None,
            3.3,
            0.1,
            key="pv_kwp",
            help="The PV size behind the PV column." if sizes_pv else "For the PV generator and the economics.",
        )
        a, b = pl.columns(2, gap="small")
        tilt = a.number_input("Tilt [deg]", 0, 90, 35, key="pv_tilt")
        azimuth = b.number_input("Azimuth [deg]", -180, 180, 0, 5, key="pv_azimuth")
        pl.caption("An azimuth of 0° faces south, 90° west.")
        if pl.action("Generate PV", icon="play", key="generate_pv"):
            message = None
            values = None
            if source.startswith("PVGIS"):
                try:
                    from pvbess.pvgis import resample_to_resolution, typical_hourly_power

                    hourly = typical_hourly_power(lat, lon, pv_kwp, tilt, azimuth, timeout=45)
                    values = resample_to_resolution(hourly, profile.resolution)
                except Exception as error:  # noqa: BLE001 - any failure falls back, as in the web app
                    message = f"PVGIS unavailable ({error}), the built-in model was used instead."
            if values is None:
                values = pf.pv_generation(lat, lon, pv_kwp, tilt, azimuth, profile.resolution)
            set_profile(pf.with_generated(profile, "pv", values, profile.resolution), message)

    with pl.expander("EV"):
        a, b = pl.columns(2, gap="small")
        charger_kw = a.number_input("Charger [kW]", 0.0, None, 7.4, 0.1, key="ev_kw")
        miles = b.number_input("Miles / week", 0, None, 120, 10, key="ev_miles")
        a, b = pl.columns(2, gap="small")
        home_share = a.number_input("Home share [%]", 0, 100, 75, 5, key="ev_home")
        ev_battery = b.number_input("Battery [kWh]", 0, None, 60, key="ev_battery")
        a, b = pl.columns(2, gap="small")
        arrival = a.number_input("Plug-in hour", 0.0, 23.5, 18.0, 0.5, key="ev_arrival")
        ev_seed = b.number_input("Seed", 0, None, 1, key="ev_seed")
        weekly, per_session, sessions = pf.ev_sessions(miles, home_share, ev_battery)
        pl.caption(
            f"≈ {weekly:.1f} kWh/week charged at home at {pf.EV_EFFICIENCY_MI_PER_KWH} mi/kWh, "
            f"{sessions:.1f} sessions/week of ≈ {per_session:.1f} kWh."
            if weekly > 0
            else "Enter a weekly mileage to derive the charging sessions."
        )
        if pl.action("Generate EV", icon="play", key="generate_ev"):
            if not sessions > 0:
                state["message"] = "Enter a weekly mileage to derive the sessions."
                pl.rerun()
            set_profile(
                pf.with_generated(
                    profile,
                    "ev",
                    pf.ev_charging(charger_kw, sessions, per_session, arrival, ev_seed, profile.resolution),
                    profile.resolution,
                )
            )

    pl.header("BESS")
    if sizes_bess:
        # The sizing decides the capacity and the power, so the hidden fields keep their last values.
        bess_kwh, bess_kw = state.get("_bess_kwh", 6.5), state.get("_bess_kw", 3.3)
    else:
        a, b = pl.columns(2, gap="small")
        bess_kwh = state["_bess_kwh"] = a.number_input("Capacity [kWh]", 0.0, None, 6.5, 0.1, key="bess_kwh")
        bess_kw = state["_bess_kw"] = b.number_input("Power [kW]", 0.0, None, 3.3, 0.1, key="bess_kw")
    a, b = pl.columns(2, gap="small")
    dod = a.number_input("DoD [%]", 0.0, 100.0, 94.5, 0.5, key="bess_dod", help="Depth of discharge")
    efficiency = b.number_input("Efficiency [%]", 0.0, 100.0, 90.25, 0.25, key="bess_eff", help="Round trip")
    a, b = pl.columns(2, gap="small")
    warranty = a.number_input("Warranty [years]", 1, 40, 10, key="bess_warranty")
    bess_price = b.number_input("Price [£/kWh]", 0.0, None, 1421.0, 10.0, key="bess_price", help="Installed")

    pl.header("PV")
    a, b = pl.columns(2, gap="small")
    pv_lifetime = a.number_input("Lifetime [years]", 1, 50, 30, key="pv_lifetime")
    pv_cost = b.number_input("Price [£/kWp]", 0.0, None, 1700.0, 10.0, key="pv_cost")
    pl.caption("The PV size is set in the PV generator.")

    pl.header("Economic assumptions")
    a, b = pl.columns(2, gap="small")
    discount = a.number_input("Discount [%]", 0.0, 50.0, 4.0, 0.1, key="cba_interest", help="Discount rate")
    inflation = b.number_input("Inflation [%/y]", -10.0, 50.0, 4.0, 0.1, key="cba_inflation", help="Electricity prices")
    a, b = pl.columns(2, gap="small")
    decline = a.number_input("Decline [%/y]", -10.0, 50.0, 8.0, 0.5, key="cba_decline", help="BESS price")
    year = b.number_input("Install year", 2000, 2100, 2026, key="cba_year", help="Year zero of the CBA")

    pl.header("Tariff")
    tariff = TARIFF_LABELS[pl.selectbox("Tariff", list(TARIFF_LABELS), index=1, key="tariff")]
    if state.get("tariff_applied", "DT") != tariff:
        preset = TARIFF_PRESETS[tariff]
        state["tariff_applied"] = tariff
        for key, value in (
            ("standing", preset["standing"]),
            ("day_rate", preset["day"]),
            ("night_rate", preset["night"]),
            ("low_start", preset["winter"][0]),
            ("low_end", preset["winter"][1]),
            ("low_start_summer", preset["summer"][0]),
            ("low_end_summer", preset["summer"][1]),
        ):
            pl.set_value(key, value)
    a, b = pl.columns(2, gap="small")
    standing = a.number_input("Standing [p/day]", 0.0, None, 14.42, 0.1, key="standing")
    export = b.number_input("Export [p/kWh]", 0.0, None, 11.88, 0.01, key="export")
    a, b = pl.columns(2, gap="small")
    day_rate = a.number_input("Day [p/kWh]", 0.0, None, 39.65, 0.01, key="day_rate")
    night_rate = b.number_input("Night [p/kWh]", 0.0, None, 18.95, 0.01, key="night_rate")
    export_limit = pl.number_input("Export limit [kW]", 0.0, None, 3.68, 0.01, key="export_limit")
    a, b = pl.columns(2, gap="small")
    low_start = a.number_input("Winter from [h]", 0, 23, 1, key="low_start")
    low_end = b.number_input("Winter to [h]", 0, 24, 8, key="low_end")
    a, b = pl.columns(2, gap="small")
    low_start_summer = a.number_input("Summer from [h]", 0, 23, 2, key="low_start_summer")
    low_end_summer = b.number_input("Summer to [h]", 0, 24, 9, key="low_end_summer")
    pl.caption(
        "The hours bound the night-rate window. Summer runs from April to September. The defaults "
        "are Power NI's VAT-inclusive rates, "
        "flat 34.15 p/kWh or Economy 7 at 39.65 / 18.95 p/kWh with nights from 01:00 to 08:00 in "
        "winter and 02:00 to 09:00 in summer."
    )

    common = {
        "profiles_csv": profiles_csv(),
        "data_resolution_min": profile.resolution,
        "pv_size_kwp": pv_kwp,
        "pv_cost_gbp_per_kwp": pv_cost,
        "pv_lifetime_years": pv_lifetime,
        "bess_capacity_kwh": bess_kwh,
        "bess_power_kw": bess_kw,
        "bess_dod_pct": dod,
        "bess_efficiency_pct": efficiency,
        "bess_warranty_years": warranty,
        "bess_price_gbp_per_kwh": bess_price,
        "discount_rate_pct": discount,
        "electricity_inflation_pct": inflation,
        "bess_price_decline_pct": decline,
        "installation_year": year,
        "tariff": tariff,
        "standing_charge_p_per_day": standing,
        "export_price_p_per_kwh": export,
        "export_limit_kw": export_limit,
        "day_rate_p_per_kwh": day_rate,
        "night_rate_p_per_kwh": night_rate,
        "night_start_winter_h": low_start,
        "night_end_winter_h": low_end,
        "night_start_summer_h": low_start_summer,
        "night_end_summer_h": low_end_summer,
    }

    if sizes_bess:
        # The sizing tunes the night charging itself, from the values the fields last had.
        night = {season: state.get(f"_night_{season}", NIGHT_DEFAULTS[season]) for season in SEASONS}
    else:
        pl.header("BESS control, night charging")
        night = {}
        a, b = pl.columns(2, gap="small")
        for column, season in zip((a, b, a, b), SEASONS):
            night[season] = state[f"_night_{season}"] = column.number_input(
                f"{season.title()} [%]", 0, 100, NIGHT_DEFAULTS[season], 5, key=f"night_{season}"
            )
    common.update({f"night_charge_{season}_pct": night[season] for season in SEASONS})
    if not sizes_bess:
        pl.caption(
            "Shares of the free battery capacity (headroom) charged at the night rate for "
            "time-of-use arbitrage. Higher shares capture more arbitrage and leave less room for PV."
        )
        night_run = pl.button(
            "Optimise night charging",
            callable=optimize_night_charging,
            kwargs={**common, "system_type": state.get("_system", "battery_ev_pv")},
            key="optimise_night",
            type="secondary",
            icon="target",
            help="Searches the four shares of the largest BESS NPV for these inputs, in a few seconds.",
        )
        found = result_of(night_run)
        if night_run.state == "done" and found:
            if night_run.id != state.get("night_applied") and night_run.started_at >= state["session_started"]:
                state["night_applied"] = night_run.id
                state["pending_night"] = {
                    season: views._round_half_up(share * 100) for season, share in zip(SEASONS, found["charge_fractions"])
                }
                pl.rerun()
            pl.caption(
                f"Optimised BESS NPV {views.money(found['npv'])} (from {views.money(found['baseline_npv'])}) "
                f"after {found['evaluations']} simulations."
            )
        else:
            run_line(night_run, "Takes a few seconds.")

# ----------------------------------------------------------------------- the tabs
if sizing:
    with sizing_tab:
        with sizing_card:
            pl.caption(
                f"Profile {profile.steps:,} rows ≈ {profile.days:.0f} days at {profile.resolution} min · "
                f"{TARIFF_PRESETS[tariff]['label'].split(' (')[0]} tariff at {day_rate:g} / {night_rate:g} p/kWh, "
                f"standing charge {standing:g} p/day, export {export:g} p/kWh. The BESS power follows the "
                "capacity through the UK market regression P = 1.245 + 0.304 E."
            )
            bounds = {}
            a, b, c, d = pl.columns(4, gap="small")
            if mode != "bess":
                bounds["pv_lower_kwp"] = a.number_input("PV lower bound [kWp]", 0.0, None, 1.0, 0.1, key="size_pv_lower")
                bounds["pv_upper_kwp"] = b.number_input("PV upper bound [kWp]", 0.0, None, 6.0, 0.1, key="size_pv_upper")
            if mode != "pv":
                bounds["bess_lower_kwh"] = c.number_input("BESS lower bound [kWh]", 0.0, None, 4.5, 0.1, key="size_bess_lower")
                bounds["bess_upper_kwh"] = d.number_input("BESS upper bound [kWh]", 0.0, None, 13.5, 0.1, key="size_bess_upper")
            run = pl.button(
                "Run sizing optimisation",
                callable=run_sizing,
                kwargs={**common, **bounds, "mode": mode},
                key="run_sizing",
                icon="target",
                retain={"kind_field": 0, "keep": {"progress": 1}},
                help="Runs the sizing as a job on this workspace, about a minute at the default bounds.",
            )
            if run.running:
                pl.progress(run, field=1, where=(0, "progress"), label=2, key="sizing_progress")
            run_line(run, "Estimated about a minute on the small compute class at the default bounds.")
        data = result_of(run, "result")
        if data:
            pl.subheader("Results")
            pl.caption(views.sizing_inputs(data["inputs"]))
            views.sizing(data)
        elif not run.running:
            pl.caption("Run the optimisation to see the results.")
        views.notes(views.SIZING_NOTES)
else:
    with analysis_tab:
        with analysis_card:
            run = pl.button(
                "Run analysis",
                callable=run_analysis,
                kwargs={**common, "system_type": system_type, "multi_year": multi_year},
                key="run_analysis",
                icon="play",
                help="Runs the analysis as a job on this workspace, in a few seconds.",
            )
            run_line(run, "Estimated run time a few seconds.")
        data = result_of(run)
        if data:
            pl.subheader("Results")
            pl.caption(views.analysis_inputs(data["inputs"]))
            views.analysis(data)
        elif not run.running:
            pl.caption("Run the analysis to see the results.")
        views.notes(views.ANALYSIS_NOTES)

# ------------------------------------------------------------------ toolbar, status
with pl.toolbar:
    if data:
        pl.divider()
        pl.download(
            "Export results",
            json.dumps(data, indent=2).encode(),
            filename="pv-bess-sizing.json" if sizing else "pv-bess-analysis.json",
            mime="application/json",
            icon="export",
            key="export",
        )

with pl.statusbar:
    pl.text(
        f"{profile.name} · {profile.steps:,} rows at {profile.resolution} min · "
        f"demand {profile.energy_kwh('demand'):,.0f} kWh · PV {profile.energy_kwh('pv'):,.0f} kWh · "
        f"EV {profile.energy_kwh('ev'):,.0f} kWh"
    )
    pl.spacer()
    pl.write(run)
