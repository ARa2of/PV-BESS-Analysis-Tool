# Changelog

## 0.1.0

The first version brings the PV-BESS Analysis and PV-BESS Sizing tabs of the PV-BESS Tool's web app to PERD, on its `pvbess` engine (2.0.0b1).

### Added

- `run_analysis` simulates a year of the battery with or without PV and EV charging, appraises it five ways (PV, BESS by warranty and by SoH-based lifetime, PV+BESS by both lifetimes) and optionally simulates the capacity fade year after year.
- `run_sizing` searches the PV and battery sizes of the largest NPV for a new system, a PV beside an installed battery or a battery beside an installed PV array, and streams its progress before the result.
- `optimize_night_charging` searches the seasonal night-charging shares of the largest BESS NPV.
- A two-tab app page with the web app's data generators, inputs and result views, in the PERD theme.
- The battery-only analysis sends a nominal PV size, because the web app's size of 0 fails in `pvbess` with a division by zero.
