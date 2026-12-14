<img src="assets/favicon.svg" width="88" height="88" alt="" align="right">

# PV-BESS Tool, a PERD workflow

The PV-BESS Tool (PVBT) appraises small-scale photovoltaic (PV) generation and battery energy storage systems (BESS) for households. It simulates a year of battery dispatch, degradation and billing on profiles of the household demand, the PV generation and the electric vehicle (EV) charging, appraises the investment by its net present value (NPV), annualised return on investment (AROI) and payback, and searches the PV and battery sizes of the largest NPV, battery replacements over the project's life included. This repository holds the [PV-BESS Tool (PVBT)](https://github.com/ARa2of/PV-BESS-Analysis-Tool) by Ahmed A.Raouf Mohamed, namely its MATLAB original, its Python engine [`pvbess`](https://pypi.org/project/pvbess/), and a PERD workflow that brings the PV-BESS Analysis and PV-BESS Sizing tabs of the tool's former web app to PERD, with `pvbess` running the simulations.

On PERD it is the workflow `pv_bess_tool`, namely a Python API of three operations and an app page with the two tabs.

## Files

| File | Purpose |
| --- | --- |
| `workflow.py` | The three operations PERD serves, thin adapters over `pvbess`. |
| `page.py` | The app page, written with perdlit. |
| `views.py` | The page's result views, namely the cards, tables, charts and replacement timelines. |
| `profiles.py` | The former web app's profile generators for the household demand, the PV output and the EV charging, ported from its JavaScript to NumPy, and the reading of uploaded CSV and Excel files. |
| `perd.toml` | The compute class (`small`) and the Store listing. |
| `requirements.txt` | `pvbess` and NumPy. The build installs `perd-worker` itself. |
| `favicon.ico` | The icon on the desktop and in the Store. `assets/` holds its SVG sources and `build_favicon.py`. |
| `CHANGELOG.md` | Shown on the workflow's Changelog tab. |
| `tests/` | The build's checks, the generators against the former web app's JavaScript, and the operations against the web handlers of `pvbess`. |
| `python/` | The `pvbess` package, the Python port of the tool, with its own tests. |
| `PVBT/`, `PVBTOptimization/`, `PVBTGuide.pdf` | The original MATLAB tool (V1) and its guide. |
| `docs/` | The tool's documentation ([`docs/PVBT.md`](docs/PVBT.md)) and development notes. |

## Publishing it on PERD

In the PERD console, open your project, then **Workflows › Publish new**, paste this repository's address (a public https remote) and name the workflow `PV-BESS Tool` (its id is the slug `pv_bess_tool`). Later versions go through **Publish new version** on the workflow's page. A terminal does the same with the commands below.

```bash
pip install perd
export PERD_API_KEY=pak_...
python -m perd workflow publish --git https://github.com/Mechtanium/PV-Analysis-Tool --name "PV-BESS Tool" --version 0.1.0
```

PERD builds the image from its own Dockerfile (`python:3.12-slim`, `requirements.txt`, then `perd-worker`), reads `perd.toml`, describes the contract, dry-runs the page and lists the version. API keys are issued under **Settings › Account › API keys** in the console. The repository needs nothing from PERD beyond the public `perd-worker` package, so any PERD project can publish it.

## Using it from Python

```python
import asyncio
import json
import os

from perd import Workstation


async def main():
    ws = await Workstation.connect(api_key=os.environ["PERD_API_KEY"], workflows=["pv_bess_tool"])
    tool = ws.workflows.pv_bess_tool
    try:
        with open("profiles.csv") as file:  # demand_kw,pv_kw,ev_kw, one row per 30 min
            csv = file.read()

        analysis = json.loads(await tool.run_analysis(profiles_csv=csv, data_resolution_min=30, multi_year=True))
        print("Bill with PV and BESS", analysis["summary"]["bill_pv_bess"])

        async for kind, fraction, message, payload in tool.run_sizing(profiles_csv=csv, mode="both"):
            if kind == "progress":
                print(f"{fraction:.0%} {message}")
            else:
                sizing = json.loads(payload)
        print("PV", sizing["pv_size_kwp"], "kWp, BESS", [unit["capacity_kwh"] for unit in sizing["bess_units"]])
    finally:
        await ws.delete()


asyncio.run(main())
```

`help(tool.run_sizing)` lists the parameters, which carry the units of the former web app's forms and its defaults (Power NI's tariffs and current UK prices). With a clone of this repository, `profiles.typical_example(30)` builds the former web app's typical example and `profiles.to_csv` turns it into `profiles_csv`.

### The operations

`run_analysis` simulates the year and answers with the JSON of the former web app's `/api/run`, namely `summary` (bills, savings, state of health, self-consumption, self-sufficiency, exported and curtailed energy), `cba` (the cost-benefit analyses with total savings, NPV, AROI, payback and required subsidy), `series` (the power, state of charge and daily state of health, thinned to at most 1,500 points) and, on request, `multi_year`, a simulation of the capacity fade until the state of health reaches 60 %. `system_type` selects the battery alone, the battery with PV, or the battery with the EV and PV.

`run_sizing` streams `(kind, fraction, message, payload)` items. Items of kind `"progress"` carry the estimated share done and the step in progress, and the last item, of kind `"result"`, carries the JSON of the former web app's `/api/size` in `payload`. `mode` is `both` for a new system, `pv` for a PV beside an installed battery, or `bess` for a battery beside an installed PV array. A grid search covers the bounds in steps of `pv_step_kwp` and `bess_step_kwh`, and two scenarios replace the batteries at their warranty and at their own SoH-based lifetimes. The battery power follows the capacity through the UK market regression

$$
P = 1.245 + 0.304\,E
$$

where:

 - $P$: the BESS power in kW
 - $E$: the BESS capacity in kWh

`optimize_night_charging` searches the four seasonal shares of the free battery capacity charged at the night rate for the largest BESS NPV, and answers with the shares, the NPV before and after, and the number of simulations.

All three take `profiles_csv`, one year of power in kW in the columns `demand_kw,pv_kw,ev_kw` at the resolution of `data_resolution_min` (10, 30 or 60 minutes). A header row is optional, a missing PV or EV column reads as zeros, and negative values are clipped to zero.

## The app page

[`page.py`](page.py) gives the workflow a face. It is a **perdlit** page, the Streamlit-shaped UI library inside `perd-worker`, and it runs on the workspace's own compute. On a workspace's desktop, the workflow's icon opens it in a tab. The sidebar holds the data (an upload of CSV or Excel files with a column mapping, or the generators of the household demand, the PV output from a built-in clear-sky model or PVGIS, and the EV charging), the battery, the PV, the economic assumptions, the tariff and the night charging. The two tabs run the analysis and the sizing as jobs on the workspace, the same durable path a Python caller takes, and draw the results for all viewers of the page.

PVGIS needs the workspace to reach the European Commission's PVGIS service, and without it the PV generator falls back to the built-in model and says so, as the former web app did. The sizing at the default bounds takes about a minute on the small compute class. Its progress bar follows the stream, and the step in progress names the battery and the scenario being sized.

## Testing

```bash
python -m venv .venv && source .venv/bin/activate
pip install "perd-worker[page]" pytest -r requirements.txt
pytest
```

From the repository root, the tests run the checks of PERD's build (`perd.toml`, the contract, the page and the icon), compare the profile generators with sums and samples of the former web app's JavaScript, and compare the operations with the web handlers of `pvbess` on the same requests. GitHub Actions runs them on pushes and pull requests.

To serve the worker locally, run the command below.

```bash
python -m perd_worker.serve --module workflow --name pv_bess_tool --port 50051
```

## Differences from the former web app

- The Home view is left out, and its notes on the data, the resources and the assumptions sit in an expander under each tab.
- The PDF report gives way to an **Export results** download of the JSON in the toolbar.
- The battery-only analysis sends a nominal PV size of 1 kWp instead of 0, because `pvbess` 2.0.0b1 divides by the PV size for the required subsidy of the PV and fails on 0. The engine zeroes the PV profile of this system, so the battery results do not depend on the size, and the PV rows of the cost-benefit table are left out.

## Citation

If you use this tool in research, please cite the paper below.

> A. A. R. Mohamed, R. J. Best, X. A. Liu and D. J. Morrow, "A Comprehensive Robust Techno-Economic Analysis and Sizing Tool for the Small-Scale PV and BESS," *IEEE Transactions on Energy Conversion*, 2021, [doi:10.1109/TEC.2021.3107103](https://doi.org/10.1109/TEC.2021.3107103).

## License

The [PV-BESS Tool (PVBT) 2.0](https://github.com/ARa2of/PV-BESS-Analysis-Tool) and its `pvbess` engine are © Ahmed A.Raouf Mohamed under the GNU Affero General Public License, version 3 or later (AGPL-3.0-or-later). This PERD workflow adapts the tool's analysis and sizing tabs, modified in December 2026, and is distributed under the same licence. See [LICENSE](LICENSE). The V1 MATLAB releases in `PVBT/` and `PVBTOptimization/` remain under the MIT licence.

The complete source code of this workflow, its app page included, is available at [github.com/Mechtanium/PV-Analysis-Tool](https://github.com/Mechtanium/PV-Analysis-Tool). The AGPL asks a network service to offer its source to its users, and this listing and its homepage link carry that offer for the app page.
