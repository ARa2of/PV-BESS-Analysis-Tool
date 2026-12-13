<p align="center">
  <img src="https://raw.githubusercontent.com/ARa2of/PV-BESS-Analysis-Tool/v2.0-beta/docs/logo.png" alt="PVBT logo" width="240">
</p>

# V 2.0 (Beta) - release notes

Python + web implementation of the PV-BESS Tool, built on top of the original MATLAB V1
(`PVBT/`, `PVBTOptimization/`), which stays unchanged in this repository.

## What's new

- **Complete Python port** (`python/pvbess`) of the analysis engine: threshold rule-based
  BESS dispatch with ToU arbitrage, rainflow cycle counting, the Xu et al. Li-ion ageing
  model, electricity billing, and the five cost-benefit analyses (PV, BESS by warranty,
  BESS by SoH-based lifetime, PV+BESS both ways) with NPV, AROI, payback and required
  subsidy.
- **Local web application** (`python -m pvbess.web`, standard library only): CSV/Excel
  upload with column mapping, help and preview, three-column profile generators
  (demand / PV / EV), editable BESS, PV and tariff parameters, result cards, tables and
  charts, and PDF export of the results.
- **PV-BESS Sizing**: sequential PV+BESS optimisation, PV-only and BESS-only modes,
  two lifetime scenarios (warranty vs. per-battery SoH-based), a project timeline, and
  optimisation of the night-charging fractions.
- **Profile generators**: household demand (with an annual-consumption estimator),
  PV from a location (built-in solar model or live **PVGIS**), and EV charging derived
  from mileage/charger/battery inputs.
- **Northern Ireland tariffs**: Power NI flat and Economy 7 rates, winter/summer night
  windows and the 11.88 p/kWh export tariff.
- **Optional multi-year simulation** with capacity fade affecting dispatch.
- **Documentation**: Data, Resources & Assumptions pages for both tools with references.

## Compatibility and validation

- V1 (MATLAB) is untouched: same files, same tags (`1.2` ... `1.5`).
- The Python engine reproduces Tables II and III of the paper within documented
  tolerances (the original `rainflow.m` was never published, so the cycle counting is an
  independent ASTM E1049 implementation).
- 90 automated tests (`cd python && python -m pytest`).

## Install and run

```bash
pip install --pre pvbess      # or: pip install -e "./python[test,plot]" from source
python -m pvbess.web          # web tool at http://127.0.0.1:8765
python -m pvbess --inputs ../PVBT/Inputs.csv --tariff DT   # command line
```

## Notes

- Licence: AGPL-3.0-or-later for V2; the V1 MATLAB releases (tags 1.2-1.5) remain MIT.
- Default assumptions use current UK values (Power NI tariffs, Naked Solar market prices,
  Bank Rate). The 2021 paper values remain available and are pinned by the tests.
- Not financial or engineering advice; see the in-app limitations.
