# PV-BESS Tool (PVBT) — Understanding & Remarks Log

> Source material: repo `ARa2of/PV-BESS-Analysis-Tool` (cloned here), the IEEE TEC paper
> (Mohamed, Best, Liu, Morrow, 2021, doi 10.1109/TEC.2021.3107103) and `PVBTGuide.pdf`.
> Paper text extracted to `docs/paper_text.txt`, guide to `docs/PVBTGuide_text.txt`.
> MIT-licensed code (© 2021 Ahmed Mohamed); the paper itself is © IEEE.

---

## 1. What the tool is

A MATLAB techno-economic analysis + sizing tool for **small-scale PV/BESS** (residential/small commercial).

Two programs:

| Program | Folder | Purpose |
|---|---|---|
| **PVBT** | `PVBT/` | Analysis only: simulate 1 year of BESS operation, degrade the battery, compute bills and 5 CBAs |
| **PVBTOptimization** | `PVBTOptimization/` | Sizing optimization (PV only, BESS only, or PV then BESS sequentially) using PVBT as the objective function |

### File map
- `PVBT/PVBT.m` – all inputs (BESS, PV, tariffs, CBA params, control settings) then calls `MAINCODE.m`
- `PVBT/MAINCODE.m` – simulation + degradation + billing + CBA + plots + console report (~670 lines, script, no functions)
- `PVBT/Inputs.csv` – 17,520 rows = one year at 30-min resolution; columns `Demand kW, PV kW, EV kW`
- `PVBT/Results.xls` – results template
- `PVBTOptimization/PVBTO.m` – inputs for the optimiser, calls `MAINCODE0.m`
- `PVBTOptimization/MAINCODE0.m` – drives the sequential optimization loop (PV first, then each BESS replacement)
- `PVBTOptimization/MAINCODE.m` – `function objec = MAINCODE(x)`: full simulation for a candidate size, returns `-NPV`
- `PVBTOptimization/BCM.m` – the same simulation as a script for the final re-run of optimum sizes
- `PVBTOptimization/GWO.m` – Grey Wolf Optimizer (3rd-party, from Mirjalili et al.)
- `InputsHalfHourly.csv` / `InputsHourly.csv` – 17,520 / 8,760 rows

---

## 2. Core simulation (the "PVBT engine")

### 2.1 Threshold rule-based BESS control (validated against a real rig)
- Net power: `P_net(t) = P_D(t) + P_EV(t) − P_PV(t)`  (Eq. 1 in paper)
- Charge when `P_net < PTHC` and SoC < SoCmax (PTHC = lower threshold, default 0)
- Discharge when `P_net > PTHD` and SoC > SoCmin and after the low-tariff period ends (if DIA=1) (PTHD = upper threshold, default 0)
- SoC update (Eq. 2): `SoC(t) = SoC(t−1) + P_ch τ η_all / E_b − P_dis τ / (E_b η_all)`, with `η_all = η_bess · η_pcs` (code: `RE = 0.95·0.95`)
- Additional **energy arbitrage**: during the low ToUT window, charge a season-dependent % of residual capacity (`PCNS = [winter, spring, summer, autumn]`, e.g. `[0.7 0.23 0 0.45]`).
- Charge/discharge capped by power rating and by remaining energy headroom.
- SoC clamped to `[SoCmin, SoCmax]` (energy lost at the clamp is simply discarded).

**Validation (paper):** 129 days of 1-min measurements from a dwelling in NI (3.6 kWp PV; 11 kWh/3.4 kW BESS, 90% DoD, 93% eff.) → **R² = 0.996, RMSE = 1.96%, MAE = 1.1%** for SoC.

### 2.2 Cycle counting + degradation model
- `rainflow(SOC)` (Xu et al. 2016 model): extracts cycle count, DoD, mean SoC per cycle.
- Semi-empirical model combining calendar aging `FCAL` and cycle aging `FCYC` (Eqs. 3–4 in paper):
  - `L = 1 − (0.0575·e^(−121·FD) + (1−0.0575)·e^(−FD))`, `SoH = 1 − L`
  - Cycle term = `F_DOD · F_SoC · F_C · F_T · |ΔSoC|/DoD`
  - Calendar term uses N_days·24·60 min and mean SoC, 20–25 °C assumption.
- Output: SoH after one year, used in CBA as a linear annual degradation rate (`L(end)` per year) and to find EoL year (SoH ≤ SoH_min, default 60%).

### 2.3 Billing
- Tariffs: **FT** flat, **DT** dual (Economy 7), **TT** tri-level (TIDE) as 24-h profiles `TPR`, expanded with `repelem(TPR, tau)`.
- `tau` = intervals per hour (e.g. 2 at 30-min data); `1/tau` = hours per interval.
- Bill per day = `Σ(P_import·price·Δt)/100 + standing charge/100`; export income at `EX` p/kWh; export limited to `EXP` kW (G98 3.68 kW default).
- Standing charge `SC` is in **pence/day** despite “£/day” comments.
- Metrics: PV self-consumption (SC), self-sufficiency (SS), curtailed and exported energy, bills with/without PV/BESS.

### 2.4 The five CBAs
1. PV only, warrantied PV lifetime
2. BESS only, warrantied lifetime (e.g. 10 y)
3. BESS only, lifetime based on SoH_min
4. PV+BESS, PV lifetime with BESS warrantied lifetime (multiple replacements)
5. PV+BESS, PV lifetime with BESS SoH-based lifetime

Each yields: total savings (TS), **NPV**, **AROI**, discounted payback, required subsidy (£/kW or £/kWh). Key equations (7)–(12) in paper. Defaults from Table I: BESS £507/kWh (2021) declining 12%/yr, 10-y warranty, SoH_min 60%, interest 3.5%, electricity inflation 2%, PV £1400/kWp, 30 y, 0.5%/yr degradation, 1% O&M, inverter £100/kW every 15 y.

### 2.5 Optimization layer
- Decision variables: `PVSize` and/or `BESS capacity`; BESS power is *derived* by regression from UK market units: `P_BESS = 1.245 + 0.304·E_BESS` (R²=0.8, RMSE 0.57 kW).
- Objective `max NPV` (paper used NOMAD from OPTI; repo also offers GWO and Pattern Search).
- PV sized first, then BESS sequentially for each replacement year (BESS price declines with Dr each replacement).

### 2.6 Paper headline results (for parity testing later)
- PV: payback 16–17 y, NPV ≈ £3.2–3.7k, always profitable.
- BESS (2021 prices): not viable → subsidy ≈ £289/kWh needed; with SoH-based EoL ≈ £188/kWh.
- Sizing: optimal PV 5.5–5.7 kWp; BESS 2.4 kWh in 2021, growing in 2031/2041 as prices fall; project NPV up ~120%.
- EV smart charging: ~13% bill cut and smaller PV/BESS.
- BESS becomes attractive ~2023–2025 under modest expectations.

---

## 3. Remarks / issues found in the code (to fix in the rewrite)

1. **Missing dependencies in the repo**
   - `rainflow.m` is *not* included (external File Exchange function), yet both programs call it.
   - `GWO.m` calls `initialization.m`, also not included.
   - OPTI Toolbox + NOMAD needed for the paper's optimiser; Pattern Search needs MATLAB Global Optimization Toolbox.
2. **Optimiser bounds bug** in `MAINCODE0.m`: for the BESS stage it defines `lb2 = [LBS]; ub2 = [UBS];` but the solver calls still use `lb, ub` (the PV bounds 1–6). The BESS search is therefore wrongly bounded 1–6 kWh instead of 2.4–14 kWh (the paper's Table III shows 7.3 kWh results, so the paper version must have used `lb2/ub2`).
3. **Payback-period bug** in `PVBT/MAINCODE.m` (PV CBA `PB11`, PV+BESS `PB4`, `PB5`): the index `hg` advances on every loop iteration and the `else` branch stores the string `"N/A"`, so `PB11(1)` is `"N/A"` unless year 1 is already profitable. The BESS `PB3` loop does it correctly (index advances only on success). Also mixing numbers and strings in a numeric array is fragile.
4. **`SaveR=1` path likely broken**: `PNETW = D+EV-PV+BESSNP'` mixes a 1×T row with a T×1 column → T×T matrix via implicit expansion (error in older MATLAB), then the `RES=[(1:T)' Pnet PNETW ...]` concatenation is dimensionally inconsistent.
5. **Off-by-one in BESS replacement price**: `BPP=[BP BPF(LTY-1)]` etc. use `LTY-1` while the general branch uses `BPF(go+jjp*LTY)`.
6. **Hard-coded horizons**: `DEG` built for 50 years, `SOHY` with `ones(1,60)` in the optimiser variant, `ERRa/IRR` sized `Lifpv*3`. Any lifetime > 50 y crashes.
7. **Float equality** on `Lifpv/LTY == NuB` (and in the SoH-based branch) – fragile.
2. **Global variables everywhere** in `PVBTOptimization` (`global` list of 40+ names) – must become explicit parameters in Python.
3. **Scripts, not functions** – `MAINCODE.m` relies on `clear`-like workspace state; hard to test.
4. **`k` clamped after day 365** (`k=length(PCN)`) – silently reuses autumn percentage for leap years/etc.
5. **Season boundaries** are hard-coded day-of-year (60/150/240/335); leap years unhandled.
6. **Inverter size** enters cost only (`InvSize*InvCost`), not generation (no clipping modelled).
7. **Degradation math to double-check against Xu et al. 2016**: e.g. `FC = exp(0.263·(DOD/(|LL1−LL2|/tau) − 1))` mixes DoD with index distance; also `NCYC`/`NCYCPF` are computed but unused. Port should verify against the source paper before freezing numbers.
8. **Comments vs code inconsistency** on units (standing charge “£/day” but used as p/day; `SC` values differ between the two programs: 22 vs 13.66).
9. **Tariff profile indexing ambiguity**: `TPR` is a 24-entry array but which entry maps to hour 0–1 vs 1–2 is implicit (code assumes index 1 ↔ 00:00–01:00 for `TLS=1`). Must pin this down in the port.
10. Results are written to legacy `.xls` with `writematrix(...'Sheet','Range')` – works better with `.xlsx`; not critical.
11. `SOC` array ends up length T+1 (`SOC(g)` with g starting at 2) – harmless but sloppy.

---

## 4. Python rewrite considerations

- **Drop-in numerical parity first, improvements second.** Keep the exact control logic and degradation formulas, then fix the bugs above in a documented, versioned way (provide a "legacy mode" for reproducing the paper).
- Suggested layout:

```
pvbess/
  __init__.py
  io.py            # CSV/JSON input parsing + validation (pydantic)
  tariffs.py       # FT / DT / TT + arbitrary user tariff profiles
  control.py       # threshold rule-based BESS dispatch (+ ToU arbitrage)
  degradation.py   # rainflow counting (pure numpy) + Xu et al. model
  billing.py       # bill, export, curtailment, SC/SS metrics
  economics.py     # CBA functions -> TS, NPV, AROI, payback, subsidy
  sizing.py        # optimisation wrappers (scipy differential_evolution, NLopt NOMAD, GWO)
  report.py        # tables + plots
tests/
  test_control.py, test_degradation.py, test_economics.py
  golden/          # numbers extracted from the paper's Tables II-IV
web/               # see next section
```

- Use `numpy`/`pandas`; vectorise where possible but keep the simulation loop readable first (it's only 17,520 steps).
- Rainflow: implement in pure numpy (port of the standard ASTM algorithm) or use the `rainflow` PyPI package; keep our own for testability.
- Validate against the paper's Table II/III (Inputs.csv reproduces the London case study) with tolerances (e.g. ±1% on money metrics), since we can't run MATLAB here.
- Keep units explicit (kW, kWh, pence vs £) – a common source of errors in the original.

---

## 5. Web tool considerations

Goal: open-access web calculator for battery/PV sizing and CBAs.

Possible shapes (to discuss):
1. **Server-side** (FastAPI + worker for the optimiser; React/Plotly front-end): full power, handles heavy multi-year optimisations, easy to extend to accounts/saved projects.
2. **Pure client-side** (Python compiled to WASM via Pyodide, or a JS re-implementation): zero server cost, data never leaves the user's machine (nice for privacy), but optimization is slow in-browser.
3. **Hybrid**: analysis in-browser, optimization server-side.

Minimum UI flow:
1. Upload/choose load & PV profiles (CSV) or use bundled example dataset.
2. BESS + PV specs (with defaults from the UK market).
3. Tariff builder (flat / dual / tri-level / custom 24-h profile + export tariff + standing charge).
4. CBA assumptions (interest, inflation, BESS decline, lifetimes, SoH_min).
5. Run → dashboard: dispatch & SoC chart, SoH/degradation, bills, savings, SC/SS, 5 CBA cards, sizing optimisation button.
6. Export PDF/CSV report.

Non-functional: reproducibility (cite paper + repo), MIT licence notice, validation disclaimer (not a substitute for engineering design), unit tests, i18n/currency support later.

---

## 6. Open questions for discussion

1. Scope of v1: pure analysis or analysis + optimization? Web only, or also a Python library/CLI?
2. Fidelity vs improvement: reproduce the paper exactly first (legacy mode) or fix known bugs immediately?
3. Hosting model for the web tool (server-side vs WASM) and who pays for it.
4. Target users (researchers / installers / homeowners) → affects UI depth.
5. Do we want multi-country tariffs and currencies from day one?
6. Should we add new features the paper lists as future work (ancillary services, DC-coupled systems, heat pumps)?
7. Licensing/attribution: AGPL-3.0 for V2 (V1 releases remain MIT), credit
   original author and paper.

---

## 7. Python port - reproduction status

Package: `python/pvbess` (v2.0.0b1), CLI `python -m pvbess`, tests in
`python/tests` (49 tests, including Table II reproduction for FT/DT/TT).

### Results vs the paper (TT tariff shown, FT/DT similar)

| Metric (TT) | Paper | Port |
|---|---|---|
| Exported PV w/o BESS [kWh] | 2,243.23 | 2,243.23 |
| PV self-consumption w/o BESS [%] | 44.74 | 44.74 |
| Premises self-sufficiency w/o BESS [%] | 31.98 | 31.99 |
| Exported PV w/ BESS [kWh] | 789 | 789.03 |
| PV self-consumption w/ BESS [%] | 80.56 | 80.56 |
| Premises self-sufficiency w/ BESS [%] | 64.63 | 64.64 |
| BESS SoH after 1 year [%] | 96.82 | 97.26 |
| Annual saving from PV [GBP] | 435.27 | 435.27 |
| Annual saving from BESS [GBP] | 195.01 | 195.01 |
| PV CBA NPV / AROI / payback | 3,702 / 2.3% / 16 y | 3,701.83 / 2.30% / 16 y |
| BESS CBA NPV / AROI / subsidy | -1,700 / -5.15% / 261.54 | -1,690.04 / -5.12% / 260.01 |
| BESS SoH-based NPV / years / subsidy | -1,162 / 15 / 178.79 | -1,047.56 / 16 / 161.16 |
| PV+BESS warranty average NPV / AROI | 2,339 / 0.727% | 2,370 / 0.736% |
| PV+BESS SoH-based average NPV | 2,704 | 2,105 |

### Conclusions
- Billing, export, self-consumption/sufficiency and all PV CBA values match
  the paper essentially exactly -> the data, tariff profile indexing and
  billing formulas are pinned down correctly.
- BESS SoH is within 0.2-0.5 pp for all tariffs. The remaining gap comes from
  the missing original `rainflow.m` (our ASTM E1049 implementation is
  independent). The SoH-based lifetime is consequently 1-2 years longer and
  the SoH-based combined CBA is ~20% lower than the paper's average.
- Fixes applied in the port (documented, paper-neutral): corrected payback
  indexing, no string/number mixing, explicit n_days validation, no implicit
  matrix expansion. Legacy quirks preserved where they affect the paper
  numbers (export dropping above the limit, off-by-one BESS replacement
  prices, `kPF=0` in the first combined CBA).

### Remaining parity work
1. Rainflow calibration: the exact cycle distribution can only be compared
   against the original MATLAB output (not available - user has no MATLAB).
   The SoH gap vs the paper is 0.2-0.5 pp (analysis) and 1-3 pp (sizing), so
   the current tolerance is documented rather than calibrated.
2. Replace the grid-search optimizer with a better solver (NOMAD via
   pyNomad, GWO, scipy ...) - the interface is pluggable in `sizing.py`.
3. Only afterwards, fix the documented bugs in the legacy behaviour.

### Table III (sizing) reproduction - done
`pvbess/sizing.py` implements the sequential PV-then-BESS optimisation
(BESS power from Eq. 13 regression, BESS price declining per unit). The
optimizer is pluggable; the default deterministic grid search is used as a
stand-in for NOMAD (the solver actually used in the paper).

| Metric | Paper (FT/DT/TT) | Port |
|---|---|---|
| Optimal PV size [kWp] | 5.5 / 5.7 / 5.5 | 5.5 / 5.7 / 5.5 |
| PV NPV [GBP] | 4,233 / 4,538 / 4,766 | 4,233 / 4,539 / 4,766 |
| BESS #2 size [kWh] | 2.4 / 2.42 / 3.0 | 2.4 / 2.4 / 3.0 |
| BESS #2 NPV [GBP] | 262 / 310 / 418 | 261 / 307 / 417 |
| BESS #3 size [kWh] | 4.45 / 6.2 / 7.3 | 4.4 / 6.0 / 7.4 |
| BESS #3 NPV [GBP] | 568 / 672 / 887 | 560 / 660 / 874 |
| Project NPV [GBP] | 4,609 / 5,114 / 5,762 | 4,608 / 5,106 / 5,757 |

BESS sizes on the flat part of the NPV curve can wobble by a few 0.1 kWh;
SoH-driven differences of 1-3 pp remain (rainflow). Everything else is
within ~0.2%.

---

## 8. Fixes and web tool

### Fixes (opt-in via `ModelOptions.fixed()` / `--fixed`)
The default remains the legacy behaviour so the paper reproduction is
untouched. Corrected behaviour:
1. Export above the limit is clipped instead of the whole interval being
   dropped from the bill.
2. Seasons follow calendar months (leap years handled) instead of hard-coded
   day-of-year boundaries.
3. Low-tariff charging delivers exactly the planned energy (the legacy code
   charges one extra interval).
4. BESS replacement prices use exact `k * lifetime` years (no off-by-one).
5. PV+BESS CBAs: discounting offsets follow the real installation years,
   payback series use the proper per-year BESS savings, the fifth payback is
   discounted against its own capex, and an exact lifetime remainder no
   longer zeroes the last BESS period.
6. The discharge power limit accounts for the battery efficiency: the legacy
   code compared delivered energy with stored energy, so the battery could
   deliver more than it held (an energy-balance check found ~21 kWh/year
   created, ~1% of the charged energy, on the case-study profile). The
   corrected mode conserves energy.

### Web tool V 2.0 (Beta) (`python -m pvbess.web`)
Local stdlib HTTP server + vanilla HTML/CSS/JS in `python/pvbess/webui`:
- CSV/XLSX upload (XLSX parsed server-side with a minimal stdlib reader), a
  help circle describing the file format, a first-rows preview and column
  mapping (demand / PV / EV / none);
- data resolution auto-detected from the row count, and changing it
  *resamples* the same period (coarser, whole multiples only) so the number
  of simulated days never changes;
- built-in profile generators:
  - household demand from annual kWh (typical UK residential shape) with an
    estimator for users who don't know their consumption (occupants x house
    type x heating),
  - PV from a location (city presets or lat/lon, tilt, azimuth) using a
    solar-geometry + UK monthly clearness model (validated annual yields:
    Belfast ~880, London ~970, Edinburgh ~845 kWh/kWp),
  - EV charging derived from charger power, weekly mileage (fixed
    3.5 mi/kWh efficiency), home charging share and battery size (plug-in
    hour, winter uplift and an earlier weekend peak following the ERM EV
    charging behaviour study: 1,760 kWh/year per average EV, 75% charged at
    home, weekday 18-19h peak),
- system type selector, editable BESS/PV/tariff parameters (flat and Economy 7
  with Power NI defaults, winter/summer night windows);
- optional multi-year simulation: capacity fades year after year
  (`SoH(y+1) = SoH(y)·(1−L(y))`), dispatch is re-simulated with the reduced
  capacity and the NPV/payback come from the simulated cash flow (for a
  single BESS, same load/PV year repeated);
- full analysis results: cards, bills, the five CBAs and dispatch/SoC charts.
A "Data, Resources & Assumptions" tab documents every profile source,
formula and assumption with references.
Next: map-based location selection, Northern Ireland tariff defaults,
profile-import presets for the external datasets (HEDGE, NISMOD, MODERATE,
UK ERC) and sizing optimisation from the UI.

Profile-generation strategy: do not embed the external research codebases;
import their CSV outputs through the generic upload/mapping, provide our own
lightweight generators, and use renewables.ninja exports for accurate PV.
The map needs either internet tiles (Leaflet/OSM) or an offline UK outline.

### Later additions
- **PVGIS source** for the PV tab: the local server queries the JRC API
  (browser/AJAX is forbidden by PVGIS), averages the last five available
  years into a typical year and resamples to the chosen resolution; the
  built-in model is the offline fallback (`pvbess/pvgis.py`).
- **Northern Ireland tariffs**: the web UI offers flat and Economy 7 only
  (TIDE is kept in the Python API for the paper), with Power NI rates,
  summer/winter night windows and an 11.88 p/kWh export rate.
- **Night-charge fractions** are editable in the UI, with a pattern-search
  **"Optimise night charging"** button that maximises the BESS NPV
  (`pvbess.sizing.optimize_charge_fractions`).
- **Multi-year simulation** (optional) and the **BESS SoH chart** with the
  linear decline, multi-year curve, 60% limit and warranty line.

---

## 9. V2.0 (Beta) work log - December 2026

### Released
- V2 committed on branch `v2.0-beta`, tag `v2.0.0-beta`, GitHub release
  (marked latest) and merged into `main` (PR #2). V1 remains at tags 1.2-1.5.
- Relicensed V2 under **AGPL-3.0** (V1 releases stay MIT).
- Published to **PyPI** as `pvbess 2.0.0b1` (trusted publishing via
  `publish.yml`); install with `pip install --pre pvbess`.
- CI workflow (`tests.yml`) runs the suite on Python 3.11/3.12/3.13.

### Engine (Python)
- Full port of the PVBT analysis engine; reproduces Tables II and III.
- Corrected mode (`ModelOptions.fixed()`): export clipping, calendar seasons,
  exact night-charge energy, exact replacement pricing, corrected combined
  CBAs, and an efficiency-aware discharge limit (energy conservation).
- Seasonal tariff windows (winter/summer) and per-day price profiles.
- Multi-year simulation with capacity fade.
- Night-charging fraction optimiser (pattern search).
- Sizing: PV / BESS / both modes, warranty and per-battery SoH lifetime
  scenarios, night-charging optimisation inside the sizing.
- PVGIS client (typical year averaged over the last five years).
- JSON bridge for the browser build.

### Web UI
- Landing page with Home / PV-BESS Analysis / PV-BESS Sizing navigation and
  per-tool sub-tabs; logo; V2.0 badge; footer with copyright and citation.
- CSV/XLSX upload with preview and column mapping; resolution
  auto-detection and resampling.
- Three-column profile generators (demand / PV / EV), Power NI flat and
  Economy 7 tariffs with winter/summer windows, editable economic assumptions.
- Charts: demand, net demand (EV / EV+PV / EV+PV+BESS), PV, SoC, yearly SoH
  by day; SoH lifetime chart with linear decline, multi-year curve, 60% limit
  and warranty line.
- PDF export (print report including chart images).
- PVGIS as an online PV source; negative values clipped.

### Static deployment (free)
- Pyodide build: `static/pyodide-boot.js` + `scripts/build_static.py` +
  `.github/workflows/pages.yml`; runs the Python engine in the browser from a
  159 KB wheel (Pyodide and numpy dominate the download).
- PVGIS and fine optimisation grids are disabled in the browser build
  (CORS, speed).

### Tests
- 95 automated tests: unit, fixed-mode, seasonal tariffs, multi-year,
  arbitrage optimisation, sizing modes, paper reproduction, bridge and web API.

### Open items
- Enable the `pages` push trigger once GitHub Pages is enabled.
- In-browser computations block the UI thread (the spinner now paints
  first); a Web Worker would remove the freeze.
- Replace the grid search with NOMAD/GWO if desired.
- Map-based location picker not implemented.






