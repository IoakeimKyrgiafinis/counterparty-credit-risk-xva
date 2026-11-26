# Phase 1b: Real market data

Read `docs/PLAN.md` and the Phase 1 code (curve, calibrator, market loaders) first.

## Goal
Replace the synthetic market inputs with real, free, public data for the demos and studies, while
the unit tests keep using the small committed synthetic fixtures (reproducible and licence-clean).

| Input | Source | Used by |
|---|---|---|
| USD SOFR discount curve | Eris Futures daily EOD discount factors (`Eris_<yyyymmdd>_EOD_DiscountFactors_SOFR.csv`, files.erisfutures.com/ftp/, plus the "Latest" file) | Phases 1–5 demos (risk-neutral pricing) |
| USD swaption ATM normal vols | DTCC Public Price Dissemination, CFTC cumulative reports, RATES asset class (pddata.dtcc.com) — real swaption trades with strike, premium, expiry and underlying tenor | Phase 1 calibration on real data |
| Credit spreads | FRED (fred.stlouisfed.org/graph/fredgraph.csv?id=...) ICE BofA option-adjusted spreads: by rating (AAA/AA/A/BBB/BB) and by maturity bucket (1-3y, 3-5y, 5-7y, 7-10y, 10-15y, 15y+) | Phase 5 proxy CDS curves |
| Treasury par yields history | home.treasury.gov daily par yield curve CSVs | Phase 6 backtests |

Downloads go to `data/` (gitignored, never committed). FRED's ICE series are licensed: personal use
only, no redistribution, so **no derived ICE numbers are committed either** (results/ files built
from them stay local; the README reports them in prose only if needed). Each downloader is stdlib
Python (`urllib`), caches what is already on disk, waits ≥ 1 s between requests, sends a generic
User-Agent, and only talks to the hosts in the table.

## 1. SOFR curve — `python/eris_curve.py` + C++ loader
- Download a given date (default: latest available business day) and optionally a date range.
- Inspect the actual CSV layout first and document it in the script docstring. Convert to
  (t in ACT/365F years from the file's valuation date, discount factor) and load into
  `DiscountCurve` (C++ `ccr::market::load_eris_discount_factors(path)`).
- Check: the curve is decreasing, zero rates in a plausible range, and the curve reprices the
  par swap rates implied by itself (sanity print of 1y/2y/5y/10y/30y annual-fixed SOFR par rates).

## 2. Swaption vols from DTCC — `python/dtcc_swaptions.py`
- Download the CFTC RATES cumulative report(s) for a chosen trade date (and optionally the previous
  4 business days to get enough trades). Inspect and document the real column layout.
- Filter: USD, underlying = fixed-vs-SOFR swap, European, physically or cash settled (record which),
  non-cancelled/non-corrected (handle the action-type field), with strike, premium, notional,
  expiry date and underlying swap tenor all present. Drop packages/strategies when flagged.
- Normalise premiums to price per unit notional (check the currency and whether premium is
  upfront amount or bp of notional; document how each case is detected).
- Using the Eris SOFR curve for the same date, compute forward swap rate and annuity for each trade,
  then the Bachelier implied normal vol (Phase 1 `implied_normal_vol`, via the Python binding).
- Keep near-ATM trades (|K − F| ≤ 25 bp, configurable), bucket into the expiry × tenor grid
  (1,2,3,5,7,10y × 1,2,5,10y; nearest-bucket with tolerance), take a notional-weighted median per
  bucket, and report counts. Empty buckets → left empty (calibrator must accept missing cells;
  coordinate with the Phase 1 CSV format, fix the loader if needed).
- Output `data/derived/swaption_normal_vols_<date>.csv` in the same format as the synthetic fixture
  plus a count column, and a diagnostic SVG (vol vs expiry per tenor, dot size = trade count).

## 3. Credit proxies — `python/fred_credit.py`
- Download the rating-level and maturity-bucket OAS series. Build a proxy spread term structure for
  rating R: s_R(T) = OAS_R × (OAS_bucket(T) / OAS_all-IG) (document this proxy; it is the standard
  "rating × tenor" proxy method). Output par-spread CSV in the Phase 5 fixture format for a
  counterparty (BBB) and own name (A).
- Note in the README that OAS is a bond spread, not a CDS spread (basis, liquidity), and that the
  FRED history for these series is limited to about the last 3 years.

## 4. Treasury history — `python/treasury_history.py`
As specified in Phase 6 §1 (download only; Phase 6 builds the backtest on it). Build it here so the
data is in place early.

## 5. Real-data calibration demo
`examples/calibrate_real.cpp` (or Python): Eris curve + DTCC vol grid for the same date → G2++
calibration → per-bucket fit table and RMSE → `results/calibration_real_<date>.csv` (DTCC and Eris
derived numbers may be committed; ICE ones may not).

## Acceptance tests
Unit tests use small committed fixtures that **imitate the real file layouts** (a few rows each,
synthetic numbers), not real downloaded data:
1. Eris loader on a fixture: times/DFs parsed correctly, valuation date handled.
2. DTCC filter/normalisation on a fixture with deliberately bad rows (cancelled, wrong currency,
   missing premium, package leg, non-SOFR) → only the valid ones survive; premium normalisation
   cases each covered; implied vol of a fixture trade matches a hand computation.
3. Bucketing and weighted median on a hand-built example; empty bucket stays empty.
4. Calibrator accepts a grid with missing cells.
5. FRED proxy construction on a fixture.
Then, run the real pipeline once for the latest available date and report: number of DTCC trades
before/after each filter, filled buckets, calibration RMSE, and any data problems found.
