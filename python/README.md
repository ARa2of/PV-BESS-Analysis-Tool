# pvbess - Python port of the PV-BESS Tool (PVBT)

<img src="../docs/logo.png" alt="PVBT logo" width="220">

This package is the Python implementation of the **PVBT** tool (originally
MATLAB, kept in `../PVBT/` and `../PVBTOptimization/`), which accompanies the
paper:

> A. A. R. Mohamed, R. J. Best, X. A. Liu and D. J. Morrow,
> "A Comprehensive Robust Techno-Economic Analysis and Sizing Tool for the
> Small-Scale PV and BESS," *IEEE Transactions on Energy Conversion*, 2021,
> doi: 10.1109/TEC.2021.3107103.

It reproduces the paper's published results and extends the original with PVGIS data, Northern Ireland tariffs, a multi-year simulation, a sizing optimiser and an optimiser for the night-charging settings (see `../docs/NOTES.md` for the details and known issues). The app on top of it is the PERD workflow at the root of this repository (see [`../README.md`](../README.md)), which replaces the former local web interface.

## Install

From PyPI (beta):

```powershell
pip install --pre pvbess
```

Or from a source checkout (for development):

```powershell
cd python
pip install -e ".[test,plot]"
```

## Run the analysis on the bundled case-study data

```powershell
python -m pvbess --inputs ..\PVBT\Inputs.csv --tariff TT
```

Add ``--fixed`` to use the corrected behaviour instead of the legacy
MATLAB quirks (see ``../docs/NOTES.md``).

Options:

```text
--inputs PATH     CSV with columns: demand_kw, pv_kw, ev_kw (any resolution)
--data-res MIN    data resolution in minutes (default 30)
--tariff {FT,DT,TT} tariff structure (default TT)
--bess KWH        BESS capacity in kWh (default 6.5)
--pv KWP          PV size in kWp (default 3.3)
--pthc / --pthd   charge / discharge thresholds in kW (default 0)
--no-arbitrage    disable low-tariff charging
--json PATH       also dump all results as JSON
--plot            show the dispatch / degradation figures
```

## Reproduce the paper

`tests/test_paper_reproduction.py` encodes the published Table II values and
checks the port against them with documented tolerances (the original data
resolution and the missing `rainflow.m` dependency prevent an exact match).

## Package layout

```
pvbess/
  params.py       input dataclasses with the PVBT.m defaults
  tariffs.py      FT / DT / TT tariff profiles
  control.py      threshold rule-based BESS dispatch
  rainflow.py     ASTM E1049 rainflow cycle counting
  degradation.py  Xu et al. semi-empirical Li-ion ageing model
  billing.py      electricity bill, export/curtailment, SC/SS metrics
  economics.py    the five cost-benefit analyses
  model.py        orchestration (one call -> all results)
  report.py       text report and matplotlib figures
  cli.py          command line entry point
  pvgis.py        PVGIS API client
  sizing.py       PV/BESS sizing optimisation
  multiyear.py    multi-year simulation with capacity fade
```

## Citation

If you use this tool in research, please cite the paper above. The tool is
released under the AGPL-3.0 licence (the V1 MATLAB releases remain MIT).