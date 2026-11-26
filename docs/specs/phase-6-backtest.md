# Phase 6: Point-in-time (PIT) backtesting on US Treasury history

Read `docs/PLAN.md` and the Phase 1–5 code first.

## Goal
Test whether the exposure model's **forecast distributions** are consistent with what actually
happened, in the regulatory IMM backtesting style: at each historical forecast date, simulate
forward, record the probability integral transform (PIT) of the realised value, and test the PITs
for uniformity per horizon.

## 1. Data — `python/treasury_history.py`
- Downloads the US Treasury daily par yield curve CSVs (home.treasury.gov, "Daily Treasury Par Yield
  Curve Rates", one CSV per year) into `data/treasury/` (gitignored), stdlib only (`urllib`), with a
  polite delay and a cache (skip years already on disk). Merges into `data/treasury_par.csv`
  (date, tenor columns). Handles missing tenors (e.g. 2M/4M/20Y/30Y gaps in history).
- The script itself is built in Phase 1b, so the history should already be in `data/` when this
  phase starts; Phase 6 uses it and extends the script only if needed. Tests use a small committed fixture
  `tests/fixtures/treasury_sample.csv` (a few hundred synthetic but realistic rows).
- C++ loader `ccr/backtest/history.hpp` reading the merged CSV into dated curves (bootstrapped with
  Phase 1 `bootstrap_par_curve`).

## 2. Real-world model fit — `ccr/backtest/historical_fit.hpp`
- Risk-neutral calibration needs implied vols we do not have historically, and backtests are about
  the real-world (P) distribution anyway. Fit G2++ (a, b, σ, η, ρ) **point-in-time** at each
  forecast date from a lookback window (default 3y) of daily changes in zero yields at tenors
  {1,2,5,10,30}y: match the model covariance of yield changes (G2++ zero yields are affine in
  (x,y), so their covariance is closed form) to the sample covariance (weighted least squares, LM).
  Use only data up to and including the forecast date.
- Real-world simulation: add an option to the Phase 1 simulator for a drift adjustment so that the
  expected short rate follows (a) the risk-neutral forward curve (default, "RN drift") or (b) no
  drift in rates ("martingale-in-yields", x,y mean-reverting to the value implied by keeping the
  curve unchanged). The backtest reports both; this is a key finding of the project.

## 3. Backtests — `ccr/backtest/pit.hpp`
- Forecast dates: every 4 weeks (configurable) across history; horizons {1w, 2w, 1m, 3m, 6m, 1y}.
- **Risk-factor backtest**: for each forecast date and horizon, simulate N paths (default 2,000),
  compute the forecast distribution of 2y, 5y, 10y zero yields at horizon, PIT u = F̂(realised).
- **Portfolio backtest**: a fixed set of hypothetical swaps (e.g. 5y and 10y payer/receiver,
  re-struck at each forecast date at par) — PIT of the realised MtM at horizon.
- Overlapping windows: for horizons longer than the forecast spacing, PITs are autocorrelated; use
  non-overlapping subsamples for the test statistics, and report how many observations each test has.
- Statistics: Anderson-Darling, Kolmogorov-Smirnov, Cramér-von Mises on the PITs with p-values
  (asymptotic formulas; AD/CvM p-values via published approximations — cite which). Also the
  Basel-style count of exceedances of the 1% and 99% quantiles vs a binomial test.
- **Traffic light** per (risk factor or trade, horizon): green p ≥ 0.05, amber 0.01 ≤ p < 0.05,
  red p < 0.01 (AD as the primary statistic); summary score = weighted count.

## 4. Report
`examples/backtest_demo.cpp` / `python/run_backtest.py`: CSV of PITs and statistics, SVG PIT
histograms and QQ plots per horizon (stdlib SVG), and `results/backtest_report.md` with the traffic
light table, plus the README "Findings" section written from the results (RN drift vs no drift,
which horizons fail, crisis periods such as 2008, 2020, 2022 hikes).

## Acceptance tests
1. Statistic implementations: KS/AD/CvM p-values vs known tabulated values; on 10k U(0,1) samples
   p-values are not systematically small (run 200 replications, check the rejection rate at 5% is
   within binomial bounds); on Beta(2,2) samples they reject.
2. **Self-consistency**: generate a synthetic history *from the G2++ model itself* (known params),
   run the full backtest pipeline on it → PITs uniform (all green at the stated sample size); with a
   deliberately mis-specified vol (×0.5) → red.
3. Historical fit recovers known params from model-generated yield-change data (tolerances stated).
4. Point-in-time hygiene: a test that the fit at date d is unchanged if all data after d is removed.
5. Loader handles missing tenors and non-trading days.
6. Overlap handling: number of observations used per horizon equals the expected non-overlapping count.

## Out of scope
Regulatory approval formalities, multi-currency.

## Design decisions

Already built (Phase 1b): `python/treasury_history.py`, `data/treasury_par.csv` (1990-01-02 …
2026-11-20, public-domain US Treasury data, so derived results may be committed),
`market::load_treasury_zero_history`, `calib::fit_g2pp_history` / `g2pp_yield_change_cov`. Reuse
them; do not re-download.

- **G1 Curve history.** `ccr/backtest/history.hpp`: `CurveHistory {dates, curves}` with one
  `curve::DiscountCurve` per trading day (bootstrapped with `bootstrap_par_curve` from the par row,
  as the existing loader does) plus `zero_yields(tenors)` → `ZeroYieldHistory`. Loader
  `load_curve_history(path, from, to)`; a synthetic constructor from (dates, zero-yield grid) for
  tests. Tests use the committed synthetic fixture `tests/fixtures/treasury_sample.csv`
  (a few hundred rows, gaps in 2M/20Y/30Y, a weekend gap and a holiday).
- **G2 Fit.** Point-in-time at each forecast date d: daily changes of zero yields at tenors
  **{2, 3, 5, 7, 10}y** (always quoted 1990–2026; 1y is excluded because it pulls in a very fast
  factor, see the Phase 1b log; 20y/30y have gaps) over a 3y lookback ending at d inclusive,
  dt = 1/252, `fit_g2pp_history`. The fitted σ, η are P-measure vols and are used as such.
- **G3 Drift variants (no simulator change needed).** G2++ zero yields and discount factors are
  affine / log-affine in the Gaussian state (x, y), which is a zero-mean OU pair with the fitted
  (a, b, σ, η, ρ). At horizon h, with τ = T − h:
  - `RnDrift`: P(h, T) from the G2++ formula with φ fitted to the forecast-date curve
    (`model::G2pp` on that curve).
  - `NoDrift` (martingale in yields): P(h, T) = P_0(τ) · exp(−B_a(τ) x(h) − B_b(τ) y(h)), with P_0
    today's discount curve at maturity τ (curve shape unchanged, only the state moves).
  Both reported; this comparison is a headline finding.
- **G4 Risk-factor PIT.** Zero yields 2y, 5y, 10y. They are affine in (x(h), y(h)), whose joint law
  is exact bivariate normal, so F̂ is the exact normal CDF (no MC noise). A test checks that a
  2,000-path simulation from the Phase 1 simulator gives the same PIT within its sampling error.
- **G5 Portfolio PIT.** Two hypothetical payers, 5y and 10y, notional 1, annual fixed and annual
  float (single curve), struck at par on the forecast-date curve. The forecast distribution of the
  MtM at h comes from 2,000 simulated (x(h), y(h)) draws (seeded per forecast date, so the run is
  deterministic), priced with the G3 discount factors. The realised MtM is the same swap valued on
  the realised curve at the horizon date. Ex-coupon at h; the first float coupon is fixed at the
  forecast date. Receiver PIT = 1 − payer PIT, so only payers are reported (state this).
- **G6 Calendar.** Horizons {7, 14, 30, 91, 182, 365} calendar days, labelled 1w, 2w, 1m, 3m, 6m, 1y.
  Forecast dates every 28 calendar days (configurable), starting at the first date with a full
  lookback. Each date snaps to the first trading day on or after it. The horizon date is the first
  trading day on or after d + h days. The model horizon is ACT/365 between the two snapped dates.
  Forecast dates whose horizon date is beyond the data are dropped.
- **G7 Overlap.** Stride k(h) = max(1, ceil(h_days / spacing_days)). Statistics use the forecast
  dates with index ≡ 0 mod k (non-overlapping subsample). The PIT CSV keeps all dates plus an
  `in_test` flag, and each statistic row reports its n.
- **G8 Statistics.** `ccr/backtest/stats.hpp`:
  - KS with the asymptotic Kolmogorov distribution and Stephens' finite-n modification
    (√n + 0.12 + 0.11/√n).
  - AD p-value from Marsaglia & Marsaglia (2004) `ADinf` plus their finite-n correction.
  - CvM p-value from Csörgő & Faraway (1996), or from Stephens' modified statistic with the
    tabulated-fit formula (D'Agostino & Stephens 1986). Cite whichever is used.
  - Exceedances of u < 0.01 and of u > 0.99, each with an exact two-sided binomial p-value.
- **G9 Traffic light.** Per (variant, factor or trade, horizon), on the AD p-value:
  - green if p ≥ 0.05;
  - amber if 0.01 ≤ p < 0.05;
  - red if p < 0.01.

  The score per variant is amber + 2 × red. Lower is better.
- **G10 Self-consistency test (acceptance 2).** Synthetic history: 15y of daily (x, y) simulated
  exactly under known parameters (a = 0.3, b = 0.03, σ = 0.012, η = 0.008, ρ = −0.6). The curves are
  the G2++ curve at each day, built from a fixed initial curve and the model's own φ (time-consistent,
  so the RN-drift forecast is exact in law). Run the full pipeline with PIT fitting. Assertions:
  - with the true dynamics: every AD p-value ≥ 0.001 (fixed seed, about 18 tests; this is a
    Bonferroni-style family bound, state it);
  - with σ and η scaled by 0.5 in the forecast: AD p < 0.01 at every horizon ≤ 3m for the yields.
  Keep it within the test budget (fewer dates or paths are fine, stated).
- **G11 Packages.**
  - **A** (this run): G1–G10 in C++, with tests for acceptance 1–6, and a small `run_backtest`
    API that returns PIT rows and statistic rows.
  - **B** (a later run): `examples/backtest_demo.cpp` on the real history (1993-onwards forecast
    dates, both variants), CSVs in `results/`, `python/run_backtest.py` (SVG histograms and QQ
    plots, stdlib only), `results/backtest_report.md`, and the README "Findings".
- **G12 Budgets.** New C++ tests may add at most 6 s to the suite (about 18 s now, limit 30 s). No
  Python binding changes.
