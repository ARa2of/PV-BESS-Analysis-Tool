"""Cost-benefit analyses (CBAs) - port of the CBA section of
``PVBT/MAINCODE.m``.

Five analyses are performed, as described in the paper:

1. PV investment over the warrantied PV lifetime.
2. BESS investment over the warrantied BESS lifetime.
3. BESS investment over the lifetime derived from the minimum SoH.
4. PV + BESS over the PV lifetime with BESS replacements (warranty).
5. PV + BESS over the PV lifetime with BESS replacements (SoH-based).

Each CBA reports total savings (TS), net present value (NPV), annual return
on investment (AROI), discounted payback period and the subsidy required for
the investment to break even.

Known quirks of the legacy implementation are preserved and documented in
``../docs/NOTES.md`` (e.g. the BESS replacement price off-by-one).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from pvbess.params import BessParams, CbaParams, ModelOptions, PvParams


@dataclass
class CbaResult:
    """Outcome of a single cost-benefit analysis."""

    label: str
    total_savings: float
    npv: float
    aroi_pct: float
    payback_years: float  # inf when the investment never pays back
    subsidy: float
    subsidy_unit: str
    capex: float = 0.0
    annual_saving: float = 0.0
    details: dict = field(default_factory=dict)


@dataclass
class EconomicsResult:
    """The five CBAs of the PVBT tool."""

    pv: CbaResult
    bess_warranty: CbaResult
    bess_soh: CbaResult
    pv_bess_warranty: CbaResult
    pv_bess_soh: CbaResult


def _first_payback(cashflows: np.ndarray, capex: float, max_years: int = 50) -> float:
    """First year index (1-based) where the cumulative NPV turns positive.

    This is the intended logic of the paper's payback metric.  The legacy
    MATLAB code has an indexing bug for the PV and PV+BESS paybacks (see
    NOTES.md); the corrected logic is used here.
    """
    cumulative = 0.0
    for year in range(1, min(max_years, cashflows.size) + 1):
        cumulative += cashflows[year - 1]
        if cumulative - capex >= 0:
            return float(year)
    return float("inf")


def _safe_aroi(npv: float, capex: float, years: float) -> float:
    """Annual ROI, guarding against a zero capital cost (e.g. a dummy BESS)."""
    if capex <= 0 or years <= 0:
        return float("nan")
    return 100.0 * npv / (capex * years)


def _soh_trajectory(loss_per_year: float, years: int) -> np.ndarray:
    """Linear SoH trajectory ``[1, 1-cumsum(L*ones(1, years-1))]``."""
    return np.concatenate([[1.0], 1.0 - np.cumsum(np.full(years - 1, loss_per_year))])


def _pv_series(
    bill_base: float, bill_old: float, pv: PvParams, cba: CbaParams
) -> tuple[np.ndarray, float]:
    """Annual discounted PV cash flows (50 years) and the PV capital cost."""
    deg = np.concatenate([[0.0], np.cumsum(np.full(49, pv.degradation_per_year))])
    capex = pv.cost_gbp_per_kwp * pv.size_kwp + (
        pv.inverter_size_kw
        * pv.inverter_cost_gbp_per_kw
        * pv.lifetime_years
        / pv.inverter_lifetime_years
    )
    years = np.arange(deg.size)
    annual = (
        (bill_base - bill_old)
        * (1 + cba.electricity_inflation) ** years
        * (1 - deg)
        - pv.cost_gbp_per_kwp * pv.size_kwp * pv.om_fraction
    ) / (1 + cba.interest_rate) ** years
    return annual, capex


def _bess_replacement_prices(
    bess: BessParams,
    cba: CbaParams,
    n_units: int,
    lifetime_years: float,
    legacy: bool = True,
) -> np.ndarray:
    """BESS price at each replacement year (BPRi/BPRii in the MATLAB code).

    In ``legacy`` mode the off-by-one of the original code is reproduced: the
    price of unit ``k`` is the price after ``k * lifetime - 1`` years of
    decline.  Otherwise unit ``k`` is priced after exactly ``k * lifetime``
    years.
    """
    lty = int(round(lifetime_years))
    if not legacy:
        return np.array(
            [
                bess.price_gbp_per_kwh
                * (1 - cba.bess_price_decline) ** (k * lty)
                + bess.fixed_price_gbp_per_kwh
                for k in range(n_units)
            ]
        )

    n_years = lty * (n_units - 1)
    declining = np.array(
        [
            (1 - cba.bess_price_decline) ** i * bess.price_gbp_per_kwh
            for i in range(1, n_years + 1)
        ]
    )
    shifted = (
        np.concatenate([[bess.price_gbp_per_kwh], declining[:-1] if n_years else []])
        + bess.fixed_price_gbp_per_kwh
    )
    prices = np.empty(n_units)
    for k in range(n_units):
        prices[k] = shifted[0] if k == 0 else shifted[k * lty - 1]
    return prices


def _pv_cba(
    bill_base: float, bill_old: float, pv: PvParams, cba: CbaParams
) -> CbaResult:
    annual, capex = _pv_series(bill_base, bill_old, pv, cba)
    n_pv_years = int(pv.lifetime_years)
    total_savings = float(annual[:n_pv_years].sum())
    npv = total_savings - capex
    aroi = _safe_aroi(npv, capex, pv.lifetime_years)
    payback = _first_payback(annual, capex)
    subsidy = abs(npv) / pv.size_kwp if npv < 0 else 0.0

    return CbaResult(
        label="PV",
        total_savings=total_savings,
        npv=float(npv),
        aroi_pct=float(aroi),
        payback_years=payback,
        subsidy=float(subsidy),
        subsidy_unit="£/kW",
        capex=float(capex),
        annual_saving=float(bill_base - bill_old),
        details={"lifetime_years": pv.lifetime_years, "payback_horizon_years": pv.lifetime_years},
    )


def _bess_cbas(
    bill_old: float,
    bill_new: float,
    bess: BessParams,
    cba: CbaParams,
    loss_per_year: float,
) -> tuple[CbaResult, CbaResult]:
    lty = int(round(bess.warranty_years))
    capex = (bess.price_gbp_per_kwh + bess.fixed_price_gbp_per_kwh) * bess.capacity_kwh
    saving = bill_old - bill_new

    # --- CBA 2: warrantied lifetime ---------------------------------------
    sohy = _soh_trajectory(loss_per_year, lty)
    years = np.arange(lty)
    ts1 = saving * (1 + cba.electricity_inflation) ** years * sohy / (
        1 + cba.interest_rate
    ) ** years
    npv1 = float(ts1.sum()) - capex
    aroi1 = _safe_aroi(npv1, capex, lty)
    subsidy1 = abs(npv1) / bess.capacity_kwh if npv1 < 0 else 0.0

    # --- CBA 3: lifetime based on the minimum SoH --------------------------
    sohyy = _soh_trajectory(loss_per_year, 100)
    below = np.nonzero(sohyy <= bess.soh_min)[0]
    ltyn = int(below[0]) + 1 if below.size else sohyy.size
    years_n = np.arange(ltyn)
    ts2 = saving * (1 + cba.electricity_inflation) ** years_n * sohyy[:ltyn] / (
        1 + cba.interest_rate
    ) ** years_n
    npv2 = float(ts2.sum()) - capex
    aroi2 = _safe_aroi(npv2, capex, ltyn)
    subsidy2 = abs(npv2) / bess.capacity_kwh if npv2 < 0 else 0.0

    # --- Payback (MATLAB PB3 loop - the correctly indexed one) ------------
    years_pb = np.arange(50)
    ts_pb = saving * (1 + cba.electricity_inflation) ** years_pb * sohyy[:50] / (
        1 + cba.interest_rate
    ) ** years_pb
    payback = _first_payback(ts_pb, capex)
    payback_warranty = payback if payback <= lty else float("inf")
    payback_soh = payback if payback <= ltyn else float("inf")

    warranty = CbaResult(
        label="BESS (warrantied lifetime)",
        total_savings=float(ts1.sum()),
        npv=npv1,
        aroi_pct=float(aroi1),
        payback_years=payback_warranty,
        subsidy=float(subsidy1),
        subsidy_unit="£/kWh",
        capex=float(capex),
        annual_saving=float(saving),
        details={"lifetime_years": lty, "soh_at_end_pct": float(sohy[-1] * 100), "payback_horizon_years": lty},
    )
    soh_based = CbaResult(
        label="BESS (SoH-based lifetime)",
        total_savings=float(ts2.sum()),
        npv=npv2,
        aroi_pct=float(aroi2),
        payback_years=payback_soh,
        subsidy=float(subsidy2),
        subsidy_unit="£/kWh",
        capex=float(capex),
        annual_saving=float(saving),
        details={
            "lifetime_years": ltyn,
            "payback_horizon_years": ltyn,
            "soh_at_end_pct": float(sohyy[ltyn - 1] * 100),
        },
    )
    return warranty, soh_based


def _combined_cbas(
    bill_base: float,
    bill_old: float,
    bill_new: float,
    pv: PvParams,
    bess: BessParams,
    cba: CbaParams,
    loss_per_year: float,
    ltyn: float,
    legacy: bool = True,
) -> tuple[CbaResult, CbaResult]:
    lifpv = int(pv.lifetime_years)
    lty = int(round(bess.warranty_years))
    saving = bill_old - bill_new
    capacity = bess.capacity_kwh

    annual, capex1 = _pv_series(bill_base, bill_old, pv, cba)
    ts11 = annual[:lifpv]

    sohyy = _soh_trajectory(loss_per_year, 100)
    err = (1 + cba.electricity_inflation) ** np.arange(lifpv * 3)
    irr = (1 + cba.interest_rate) ** np.arange(lifpv * 3)

    # ===================== CBA 4: warranty lifetime =======================
    n_units = int(np.ceil(lifpv / lty))
    ratio = lifpv / lty
    residual = n_units - ratio if ratio < n_units else 0.0
    tsm = np.ones(n_units)
    tsm[-1] = 1 - residual
    lyy = tsm * lty
    # Discounting offset (in years) of each BESS period.  The original code
    # leaves GF at zero, i.e. every replacement is discounted from year 0.
    gf = (
        np.zeros(n_units)
        if legacy
        else np.concatenate([[0.0], np.cumsum(lyy)[:-1]])
    )
    prices = _bess_replacement_prices(bess, cba, n_units, lty, legacy=legacy)

    tst = []
    for lp in range(n_units):
        offset = int(gf[lp])
        n_years = min(int(lyy[lp]), sohyy.size, err.size - offset)
        ts1a = saving * err[offset : offset + n_years] * sohyy[:n_years] / irr[
            offset : offset + n_years
        ]
        tst.append(float(ts1a.sum()))

    tots1 = float(ts11.sum()) + sum(tst)
    capex_t1 = capex1 + float((prices * capacity).sum())
    npvt1 = tots1 - capex_t1
    aroit1 = _safe_aroi(npvt1, capex_t1, lifpv)
    subsidy4 = abs(npvt1) / capacity if npvt1 < 0 else 0.0

    if legacy:
        # Legacy payback series: TOTB1(b) = TS11(b) + TS1B(1)
        # (TS1B(1) is the first-year BESS saving and is added every year -
        # this replicates the behaviour of the original MATLAB loop).
        totb1 = ts11 + saving
        pb4 = _first_payback(totb1, capex_t1, max_years=lifpv)
    else:
        # Correct per-year BESS savings: each BESS unit contributes its own
        # SoH-degraded saving during its operating period.
        unit_years = np.arange(lty)
        unit_savings = (
            saving
            * (1 + cba.electricity_inflation) ** unit_years
            * _soh_trajectory(loss_per_year, lty)
            / (1 + cba.interest_rate) ** unit_years
        )
        bess_series = np.tile(unit_savings, n_units)[:lifpv]
        pb4 = _first_payback(ts11 + bess_series, capex_t1, max_years=lifpv)

    years_in = [cba.installation_year] + [
        cba.installation_year + k * lty for k in range(1, n_units)
    ]

    warranty = CbaResult(
        label="PV+BESS (warranty lifetimes)",
        total_savings=tots1,
        npv=float(npvt1),
        aroi_pct=float(aroit1),
        payback_years=pb4,
        subsidy=float(subsidy4),
        subsidy_unit="£/kWh",
        capex=float(capex_t1),
        annual_saving=float(saving),
        details={
            "n_bess": n_units,
            "install_years": years_in,
            "bess_prices": prices.tolist(),
            "payback_horizon_years": lifpv,
        },
    )

    # ===================== CBA 5: SoH-based lifetime =====================
    n_units2 = int(np.ceil(lifpv / ltyn))
    if legacy:
        ratio2 = lifpv / ltyn
        residual2 = 0.0
        if ratio2 < n_units2:
            resp = lifpv - ltyn
            if resp >= ltyn:
                residual2 = ratio2 - np.floor(ratio2)
            else:
                residual2 = resp / ltyn
        elif ratio2 == n_units2:
            residual2 = 1.0
        tsm2 = np.ones(n_units2)
        tsm2[-1] = 1 - residual2
        lyy2 = tsm2 * ltyn
        gf2 = np.concatenate([[1.0], np.cumsum(lyy2)[:-1]])
    else:
        # Full periods plus the exact remainder of the PV lifetime.
        lyy2 = np.array([ltyn] * (n_units2 - 1) + [lifpv - (n_units2 - 1) * ltyn])
        gf2 = np.concatenate([[0.0], np.cumsum(lyy2)[:-1]])
    prices2 = _bess_replacement_prices(bess, cba, n_units2, ltyn, legacy=legacy)

    tst2 = []
    for lp in range(n_units2):
        offset = int(gf2[lp])
        n_years = min(int(lyy2[lp]), sohyy.size, err.size - offset)
        ts1a = saving * err[offset : offset + n_years] * sohyy[:n_years] / irr[
            offset : offset + n_years
        ]
        tst2.append(float(ts1a.sum()))

    tots12 = float(ts11.sum()) + sum(tst2)
    capex_t12 = capex1 + float((prices2 * capacity).sum())
    npvt12 = tots12 - capex_t12
    aroit12 = _safe_aroi(npvt12, capex_t12, lifpv)
    subsidy5 = abs(npvt12) / capacity if npvt12 < 0 else 0.0

    if legacy:
        # Legacy payback series TOTB2(b) = TS11(b) + TS2B(1), discounted
        # against CapexT1 (quirks of the original code, kept for parity).
        totb2 = ts11 + saving
        pb5 = _first_payback(totb2, capex_t1, max_years=lifpv)
    else:
        unit_years2 = np.arange(int(ltyn))
        unit_savings2 = (
            saving
            * (1 + cba.electricity_inflation) ** unit_years2
            * sohyy[: int(ltyn)]
            / (1 + cba.interest_rate) ** unit_years2
        )
        bess_series2 = np.tile(unit_savings2, n_units2)[:lifpv]
        pb5 = _first_payback(ts11 + bess_series2, capex_t12, max_years=lifpv)

    years_in2 = [cba.installation_year] + [
        cba.installation_year + k * int(round(ltyn)) for k in range(1, n_units2)
    ]

    soh_based = CbaResult(
        label="PV+BESS (SoH-based BESS lifetime)",
        total_savings=tots12,
        npv=float(npvt12),
        aroi_pct=float(aroit12),
        payback_years=pb5,
        subsidy=float(subsidy5),
        subsidy_unit="£/kWh",
        capex=float(capex_t12),
        annual_saving=float(saving),
        details={
            "n_bess": n_units2,
            "lifetime_years": ltyn,
            "install_years": years_in2,
            "bess_prices": prices2.tolist(),
            "payback_horizon_years": lifpv,
        },
    )
    return warranty, soh_based


def run_economics(
    bill_base: float,
    bill_old: float,
    bill_new: float,
    pv: PvParams,
    bess: BessParams,
    cba: CbaParams,
    loss_per_year: float,
    options: ModelOptions | None = None,
) -> EconomicsResult:
    """Run the five cost-benefit analyses.

    Parameters
    ----------
    bill_base:
        Annual bill without PV and BESS (BILL0).
    bill_old:
        Annual bill with PV only (BILL1).
    bill_new:
        Annual bill with PV and BESS (BILL2).
    loss_per_year:
        Annual capacity-loss fraction from the degradation model (``L``).
    options:
        Behaviour switches (legacy quirks vs fixes).
    """
    options = options or ModelOptions()
    pv_result = _pv_cba(bill_base, bill_old, pv, cba)
    bess_warranty, bess_soh = _bess_cbas(bill_old, bill_new, bess, cba, loss_per_year)
    combined_warranty, combined_soh = _combined_cbas(
        bill_base,
        bill_old,
        bill_new,
        pv,
        bess,
        cba,
        loss_per_year,
        ltyn=float(bess_soh.details["lifetime_years"]),
        legacy=options.legacy_combined_cba,
    )
    return EconomicsResult(
        pv=pv_result,
        bess_warranty=bess_warranty,
        bess_soh=bess_soh,
        pv_bess_warranty=combined_warranty,
        pv_bess_soh=combined_soh,
    )
