# Phase log

One entry per phase: build summary, independent review findings (High / Medium / Low), what the
fixes changed, and the final build/test state.

## Phase 0 + 1: scaffold, curve, G2++, calibration, exact simulator (2026-11-21)

**Built:** discount curve + UST-style par bootstrap, G2++ closed forms (V, zcb with
precomputable ZcbCoeffs, ZCB options, caplets, Brigo-Mercurio 1-D swaption integral incl. conditional
form), Bachelier pricer/implied vol, bounded LM calibration to ATM normal vols, exact (x, y, I)
simulator (date-major ScenarioSet, pseudo/Sobol+bridge, antithetics, thread-count independent),
Sobol `skip_to`, Python bindings, synthetic fixtures, `ccr_bench`.

**Independent review** (maths verified against Brigo & Mercurio §4.2 and 2-D quadrature to ~1e-14 on 20 cases):
- H1 g2_C/g2_E cancellation for tiny mean reversion (calibrator drove b to 1e-96; 6% swaption error,
  martingale off by 13 s.e.). **Fixed**: three-regime evaluation, ≤ 2e-14 rel. error for rates
  1e-300..20, τ ≤ 50; regression tests incl. MC martingale at b = 1e-16.
- H2 segfault in forward_swap_rate/value on an empty spec. **Fixed**: validate first; test added.
- M1 calibrator unbounded, `converged` reported when stuck. **Fixed**: bounded maps (a, b ∈ [1e-4, 5],
  σ, η ∈ [1e-5, 0.2], |ρ| ≤ 0.999), MINPACK gtol test, status Converged/Stalled/MaxIter, `at_bound`.
- M2 no tests for tiny a/b or calibrator boundaries. **Fixed**: range tests to 1e-300, flat/humped/
  ρ→1 surfaces, bad starts, shared honesty check on every calibration result.
- Lows (not fixed, carry forward): swaption pricing ~180 µs (Phase 2 table cost); zcb_coeffs ~370 ns
  per pair (cache in Phase 2); quadrature silent on max_segments; Bachelier spurious vol when time
  value is lost to rounding; s_cond guard; Sobol > 15 dims random directions, no direct skip_to test;
  bootstrap rejects negative bill yields / extrapolated DF > 1 (relevant to Phase 6); Eigen
  AVX-512 warnings; minor exception types.

**Final check:** clean rebuild, 58/58 tests (6.6 s), Simulator tests pass with 1 thread,
bench: calibration 0.30 s, RMSE 0.2775 bp converged, no bound hit; 10k×120 simulation 16 ms.

## Phase 1b: real market data (2026-11-22)

**Built:** `ccr::market` dates (ACT/365F) and `load_eris_discount_factors` (+ binding),
`python/ccr_download.py` (https only, allowed-host check incl. redirects, ≥ 1 s spacing, generic UA,
cache), `eris_curve.py`, `fred_credit.py` (rating × maturity-bucket OAS proxy, output kept in
`data/` only: ICE licence), `treasury_history.py` (9,229 rows 1990-01-02..2026-11-20),
`dtcc_swaptions.py` (CFTC cumulative RATES, action chains, package/flag filters, FISN option type
CALL = payer, Bachelier implied vols on the Eris curve, ATM ±25 bp, expiry × tenor grid,
notional-weighted median), vol loader with missing cells + count column, calibrator throws on
< 5 quotes, `ccr_calibrate_real`. Real Eris 2026-11-20 par rates 1y/2y/5y/10y/30y:
4.514 / 4.519 / 4.467 / 4.576 / 4.716 %.

**Independent review:**
- H1 corrections (CORR, empty Event type) of novations/compressions survived the lifecycle filter;
  the whole 5y×10y cell (20 "trades") was one novation. **Fixed**: chain dropped if any version is
  lifecycle; identical slices of one event collapsed; tests added.
- M1 straddles reported as two unflagged legs (same time/strike/notional/premium) priced as
  vanillas. **Fixed**: pairs merged and inverted as one Bachelier straddle (31 pairs); tests added.
- M2 calibration CSV lacked RMSE/params/status. **Fixed**: `#` summary header + WARNING when a
  parameter is at a bound or < 8 quotes; `--min-count` option.
- Lows (not fixed, carry forward): annuity uses τ = 1 not ACT/360 (vols ~1.4 % high, F ~6 bp high;
  consistent with calibrator); tenor rounding vs bucket tolerance (1.5y/4.5y); no 0 < vol < 1000 bp
  sanity; capped notionals kept (110 priced); package-leg docstring wording; README OAS caveat not
  written (in `fred_credit.py` docstring); "NA/Swap Fxd Flt USD" and plain "USD-SOFR" underliers
  rejected; option-type evidence wording; ~615 MB peak memory, extra erisfutures.com host, past
  Treasury years never refreshed, int(id) on non-numeric ids; test gaps (vol = 0, eris sanity()).

**Real pipeline 2026-11-20 (5 days pooled):** 113,303 rows → 3,361 USD European SOFR swaptions →
1,577 after actions → 736 after package/flags → 382 fields → 345 premium → 327 option type →
308 priced → 304 slices → 273 after straddle merge → 240 ATM → 32 bucketed. Filled 6/24 cells:
1y10y 99.2 bp (16), 2y1y 111.0 (4), 2y5y 114.1 (2), 2y10y 107.1 (6), 3y10y 115.7 (1),
10y10y 150.7 (3). Calibration: 6 quotes, RMSE 5.04 bp, status stalled, b/σ/ρ at bounds —
poorly constrained (most traded swaptions expire ~3m, off the grid); flagged in the CSV.

**Final check:** clean rebuild, 76/76 C++ tests (6.9 s), 57/57 Python tests,
`ccr_calibrate_real` reproduces `results/calibration_real_2026-11-20.csv`; nothing under `data/`
tracked; no ICE-derived numbers outside `data/` (review token scan).

### Phase 1b follow-up: real-data fit (2026-11-22)

No review round.
- **More data:** `--days 20` (446,226 rows, 2026-10-26..11-20); `read_rows` keeps only the ~26 used
  columns (outputs identical on the 5-day run) so pooling stays light.
- **Short expiries:** grid 0.25, 0.5, 1, 2, 3, 5, 7, 10y × 1, 2, 5, 10y (32 cells); expiry window
  max(min(0.25, b/3), 0.15 b), windows disjoint (tested).
- **Calibrator weights:** `CalibrationOptions::weights` (w_i > 0, validated), `weighted_rmse_bp`;
  test: integer weights ≡ duplicated quotes (same parameters to 1e-6). Default starts are clamped
  into a tighter `rho_max`. Binding takes `weights`, `rho_max`. `ccr_calibrate_real --weights
  count|equal --rho-max X` (both recorded in the CSV header).
- **Bug found on the 20-day run:** per-leg vol failures were dropped before straddle pairing, so the
  in-the-money leg of a straddle quoting half its premium per leg was lost and its partner priced
  alone. Fixed: pairing first, vanilla vol failures dropped at new step g4; regression test.
- **Option-type guard:** the absolute 20% stop tripped on 20 days (29% of ITM vanilla trades below
  intrinsic) although the swapped mapping is far worse (48%); the guard now stops only when CALL=payer
  is not clearly better (decided ≥ 0.75 × swapped) and warns above 20%. Failures skew to payers
  (89 vs 21), consistent with noisy labels plus the known +6 bp forward bias (Low L1).
- **Vol band:** new step i2 drops trades whose vol is outside [m/2, 2m] of the all-bucket median
  (17 of 197; e.g. a 6 bp "vol" from a 5.85 bp-of-notional ATM 1y×2y premium, straddles quoting the
  full premium per leg); `--min-count 3` default.

**Result 2026-11-20 (20 days):** 180 trades in the grid, 19/32 cells. Calibration (count weights,
|ρ| ≤ 0.95): a = 0.060, b = 1e-4 (bound), σ = 0.037, η = 0.031, ρ = −0.95 (bound), converged,
weighted RMSE 10.95 bp (unweighted 15.76). Equal weights / ρ ≤ 0.999 give 14.9 bp with a = 5 (bound).
The degenerate σ, η ≈ 0.2 with ρ → −1 of the 6-quote fit is gone, but RMSE is now set by cell
noise: neighbouring cells differ by 40–60 bp (0.5y×2y 66 bp vs 127/128 bp around it, one 650M trade
dominating its notional median), and 10y×10y at 150 bp needs b → 0 (possibly forward-premium trades;
the files have no premium payment date). Remaining options: count-weighted rather than notional-weighted
cell medians, a broker vol surface, or a smoother parametric fit of the grid before calibrating.

**Check:** 79/79 C++ tests (10.0 s), 63/63 Python tests, demo reproduces
`results/calibration_real_2026-11-20.csv`.

### Phase 1b follow-up 2: industry-style calibration split (2026-11-22)

Mean reversions and correlation are estimated from rate history and held fixed; only the vol levels
are calibrated to swaptions (common XVA practice when the vol grid cannot identify all five).
- `ccr::market::load_treasury_zero_history` (`treasury_history.hpp`): merged Treasury par CSV →
  per-day `bootstrap_par_curve` → zero yields at chosen tenors; rows whose longest tenor is too short
  or whose bootstrap fails are skipped and counted.
- `ccr::calib::fit_g2pp_history` / `fit_g2pp_yield_covariance` (`g2pp_historical.hpp`): G2++
  covariance of daily zero-yield changes (closed form, exact OU step covariances) fitted to the sample
  covariance on the correlation scale, bounded LM, multi-start. Tests: model covariance vs finite-
  difference loadings of the closed-form bond price + Simpson-integrated factor covariances (1e-8),
  exact recovery from the model covariance, recovery from 3y of simulated history (4 s.d. over 40
  seeds), loader against a hand bootstrap. Phase 6 (§1–2) can build on both.
- `CalibrationOptions::fixed` (`FixedParams`): any subset of (a, b, σ, η, ρ) held fixed; fixed
  values come back exactly, are validated inside the bounds, and are excluded from `at_bound`;
  quote count must cover the free parameters. Bounded parameter map moved to `src/calib/param_map.hpp`.
- `ccr_calibrate_real --historical data/treasury_par.csv [--lookback-years 3]`.

**Tenor choice (sensitivity, 2026-11-20):** with the 1y Treasury included the fit finds a very fast
factor (a = 2–19, corr-scale RMSE ≈ 0.13); with {2, 5, 10, 20, 30}y it is stable across 3/5/10y
lookbacks (a 0.12–0.14, b 0.047–0.055, ρ −0.93 to −0.94, RMSE ≈ 0.05). {2, 3, 5, 7, 10, 30}y drives
ρ to −1, so the estimate is not fully tenor-robust. Default: {2, 5, 10, 20, 30}y, 3y lookback.

**Result 2026-11-20:** historical a = 0.1217, b = 0.0471, ρ = −0.9347 (P-measure σ = 0.0285,
η = 0.0266, not used); calibrated σ = 0.0339, η = 0.0320 (implied above realised: the usual vol
risk premium). Converged, no parameter at a bound, weighted RMSE 12.39 bp (unweighted 17.22) on 19
cells. Free 5-parameter fit: 10.95 bp but b and ρ at bounds. Best-populated cells fit to within a
few bp (3m×10y −0.6, 1y×10y +8.1, 2y×10y −1.3); the large errors are the noisy thin cells
(0.5y×2y +47, 10y×10y −39, 5y×1y −26). Not done: piecewise-constant σ(t) (would fit chosen
instruments near exactly; needs time-dependent G2++ closed forms and simulator).

**Check:** 87/87 C++ tests (9.5 s), 63/63 Python tests; `results/calibration_real_2026-11-20.csv`
now holds this split fit.

## Phase 2: trades, netting sets and the MtM cube (2026-11-22)

**Built:** `ccr/trade/` schedule (backward, short front stub), `InterestRateSwap` (separate
fixed/float frequencies, spread, single-curve float, per-path fixings at resets, `FixingHistory`
for seasoned resets, ex-coupon at payment times), `EuropeanSwaption` (physical; holder exercises iff
underlying > 0; pre-expiry value from per-date tensor Chebyshev tables of `G2pp::swaption` over the
simulated (x, y) range, direct formula near expiry), `Trade` interface with per-run state and a
`prepare()` hook; `ccr/sim/grid.hpp` (weekly → 3m, monthly → 1y, quarterly; resets, expiries and
extras merged at 1e-10); `ccr/exposure/mtm_cube.hpp` (netting sets × dates × paths, opt-in
per-trade cube, block-major OpenMP over 128-path blocks, bit-identical for any thread count);
Python `portfolio_exposure` (summaries only). Bench: 100 swaps × 5,000 paths × 139 dates 0.35 s
(16 threads; 4.7 s on 1 thread), budget 5 s; +10 swaptions 3.3 s (tables 2.7 s).

**Independent review:** no High. The receiver-swaption martingale failure at seed 17 (z 3–4) was checked over
300 seeds × 20k paths and 12 × 200k: mean z ≈ 0, sd ≈ 1 at every date; a 1-in-300 outlier, no bias.
- M1 dense ZCB coefficient table (grid × cash-flow times) is O(trades²) for non-aligned dates
  (100 swaps → 978 MB, 300 → bad_alloc). **Fixed**: full rows only at exposure dates, declared
  (t, T) pairs elsewhere (`Trade::zcb_requests`), undeclared lookup throws; results bit-identical
  (FNV hashes of 4 portfolios before/after); 100 swaps 9.3 MB, 300 swaps 28 MB / 1.7 s; tests added.
- Lows (not fixed, carry forward): swaption table check lattice sees ~0.4 of the max error (true
  max 4.3e-6 vs 1e-5 bound, margin ~2x not 5x); martingale test seed-tuned (use 5 s.e. / more
  paths); failed table attempts near expiry and the n² ≤ n_paths rule waste time, t = 0 builds a
  degenerate table; `portfolio_grid` extends to the last trade date past the exposure horizon;
  huge frequencies give bad_alloc in Python; unknown-trade fixings ignored; no ScenarioSet size
  checks in `compute_mtm_cube`; Phase 4 helpers (t − MPoR as exposure dates, clamp ≥ 0, no
  grid→cube index map, no per-trade cash-flow accessor); test gaps (stub swaption martingale, swap
  martingale to maturity, thread test with tables active). Known limitation: the ScenarioSet grows
  with the grid (every reset is a grid point): 300 non-aligned swaps × 5,000 paths = 2.3 GB.

**Final check:** clean rebuild, 122/122 C++ tests (16.2 s; Calibration suite slower than
before, unrelated code), Cube/Swaption tests pass on 1 thread, 71/71 Python tests, bench as above,
probe hashes identical.

## Phase 3: exposure aggregation (2026-11-22)

**Built:** `ccr/exposure/profiles.hpp` (EE, ENE, discounted dEE / dENE, MtM mean, PFE at
chosen quantiles with Hyndman-Fan type 7 and an order-statistic CI, standard errors per date from
path pairs (antithetic) or RQMC replicate batch means, compensated sums); `regulatory_metrics`
(Basel EffEE, EPE, EEPE over min(M, 1y), EAD = 1.4 × EEPE, peak PFE); `allocation.hpp` (Euler /
marginal EE allocation that sums to the netting-set EE, incremental EE of a trade, EE with a new
trade); `report.hpp` (CSV with `#` metadata header); `SimConfig::rqmc_replicates` (scrambled Sobol
replicates, ScenarioSet carries rng / n_replicates / antithetic); Python
`portfolio_exposure_report`; `ccr_exposure_demo` (three netting sets, 10,000 antithetic paths) and
`python/plot_exposure.py` (stdlib SVG charts). Key test: the Sorensen-Bollier identity (swap EE =
payer-swaption values) holds within Monte Carlo error.

**Demo (results/exposure_*.csv):** BANK_A M 10y EPE 1.59mm, EEPE 1.66mm, EAD 2.33mm, peak PFE95
35.0mm at 3y; FUND_B M 7y EPE 8.09mm, EEPE 8.85mm, EAD 12.39mm, peak PFE95 27.5mm at 0.92y;
CORP_C M 15y EPE 2.45mm, EEPE 2.51mm, EAD 3.52mm, peak PFE95 20.5mm at 3.75y.

**Independent review:** no High. The review recomputed every metric from the CSVs independently, checked
the quantile hand cases, the finite-difference derivative of EE (7e-6), incremental EE against
brute force and against a full re-run (2e-16), and that the CSVs reproduce with 1 thread.
- M1 netting-set id and other CSV metadata went into the SVG unescaped (`AT&T <desk>` gave
  invalid XML). **Fixed**: `xml.sax.saxutils.escape` on every metadata string and the unit, with a
  regression test; the committed SVGs are byte-identical.
- Lows (not fixed, carry forward): L1 right-endpoint rule against the ex-coupon jump at M for
  netting sets with M ≤ 1y (profiles.cpp:298-301; about 6% on EPE / EEPE for such books; decided
  convention, revisit in Phase 4); L2 Euler identity edge case; L3 the PFE CI can exclude the point
  estimate at extreme q or tiny n (profiles.cpp:44-55); L4 the s.e. uses 1.96 and under-covers for
  few RQMC replicates (a Student-t factor would fix it); L5 smaller points; L6 demo observation,
  not a bug.

**Final check:** 141/141 C++ tests (19.5 s), 80/80 Python tests, `plot_exposure.py`
regenerates the three committed SVGs byte-identically.

## Phase 4: collateral and margining (2026-11-22)

**Built:** `ccr/collateral/csa.hpp` (`Csa`: thresholds, MTA, signed IA, rounding, MPoR,
margin frequency, one/two-way; validation) and `collateral.hpp` (credit support target, transfer
rule, effective lag L = MPoR + max(F − 1d, 0), per-set margin dates, `collateral_cube_dates`,
`collateral_report_dates`, `apply_csa` → `CollateralisedSet` with C_vm and X = V − C_vm − IA,
classical and instantaneous models); `NettingSet::csa`; `compute_profiles` overload;
`ReportOptions::report_dates`; `# collateralised` / `# csa_*` CSV lines; `ccr_collateral_demo`;
`plot_exposure.py --compare`. Phase 3 outputs byte-identical.

**Decision during the run (D12/D12b):** under the classical model X(t) jumps or dips by the net
cash flow for L after each payment. Plain quarterly reporting dates on payment dates gave that value
a quarter's weight (VM_MPOR10 EPE above NOCSA). Reporting dates now bracket every cash-flow time T
with {T − ε, T + L − ε, T + L}: 1y swap, zero threshold, 10d MPoR, EPE vs a daily reference
+2.7% (H 0.9y) and +0.2% (H 1y), against +402% / +452% on quarterly dates.

**Tests:** MPoR scaling (independent 40k-path simulation; EE/EE ratios 20d/5d 2.01–2.05, 10d/5d
1.41–1.44, within 4%; σ/√(2π) and normal(μ, σ) checks); MTA coarse vs daily margining EPE −0.7%
(MTA 50k); all eight acceptance tests; 1 vs 4 threads bit-identical.

**Demo (results/collateral_*.csv, BANK_A book, 10,000 antithetic paths, 179 reporting dates):**
NOCSA EPE 1.49mm, EEPE 1.59mm, EAD 2.22mm, peak PFE95 35.7mm; VM_MPOR10 1.16 / 1.28 / 1.79,
PFE95 17.9mm (t = 4, a net-pay coupon jump); THR10M 1.20 / 1.32 / 1.84, PFE95 23.1mm. The small
VM reduction is a property of the book (mostly out of the money, NOCSA EE ≈ 1.46mm vs the 10-day
√MPoR level ≈ 1.26mm); the review confirmed it with a daily-date run and showed EE_VM(t) equals
mean((V(t) − V(t − L))⁺) from the uncollateralised cube to 2.5e-8.

**Independent review:** no High, no Medium. Brute-force path recursion matched `apply_csa` bit for bit
(400 random CSAs, 12.8M comparisons); validation, determinism, Phase 3 byte-identity verified.
- Fixed (doc): L1 comments said "spike" though the move is a dip when we receive; L2
  `ReportOptions::report_dates` now says CSA sets need `collateral_report_dates` (plain dates
  overstate VM_MPOR10 EPE: 1.68m vs 1.16m).
- Lows not fixed: L3 shared bracket dates make a set's EPE depend on the date set (NOCSA 1.49m here
  vs BANK_A 1.59m in Phase 3); a guard in `make_exposure_report` could throw for unbracketed CSA
  sets. L4 the MTA test uses MTA 50k against ~0.7m moves (review: MTA 0.5m on the demo book moves
  EPE +0.15% daily, +0.04% demo grid). L5 `render_compare` writes `Lnan` for NaN points; palette
  repeats after 5 runs. L6 rounding ties use floor(x/r + 0.5): non-dyadic ties (0.35/0.1) round
  down; exact for integer roundings.

**Final check:** 170/170 C++ tests (18.9 s), 81/81 Python tests, collateral demo and SVG
reproduce byte-identically, Phase 3 demo CSVs byte-identical.

## Phase 5: credit curves and XVA (2026-11-22)

**Built:** `ccr/credit/hazard_curve.hpp` (piecewise-constant hazard, CDS bootstrap per E1 with
quarterly premium, accrual on default, ≤ 1/52y protection sub-steps, arbitrage throw naming the
tenor, `load_cds_spreads_csv`); `ccr/xva/xva.hpp` (CVA, DVA, first-to-default BCVA/BDVA, FCA/FBA
with term and asymmetric funding curves, midpoint or right-endpoint rule, per-unit contributions
and s.e. that keep the correlation across sets, CS01 per tenor and parallel, CRN rates delta with
`shifted_curve` and `simulate_exposures`); E6 (`collateral_report_dates` also adds T); synthetic
`market/sample_cds_spreads.csv`; `ccr_xva_demo` and `python/run_xva_report.py`; README "Limitations"
on wrong-way risk.

**Tests:** bootstrap reprices to 4e-15 of notional, credit triangle within 0.6%; single 5y payer
CVA 376.47 ± 2.38 vs Sorensen-Bollier 377.30 (−0.35 s.e.); zero spread / R = 1 / linearity exact;
own spread → 0 gives BCVA = CVA; instantaneous zero-threshold CSA gives XVA = 0, ordering
0 < 1d < 10d MPoR < uncollateralised; Σ tenor CS01 = parallel within 1%; CRN delta s.e. 2.19 vs
525 without CRN (ratio 0.004); 1 vs 4 threads bit-identical.

**Demo (results/xva_*.csv, sample fixtures, 10,000 antithetic paths, flat 100 bp symmetric
funding, thousands):** BANK_A CVA 429.5 ± 4.1, DVA 631.7, FCA 225.9, total −64.4; FUND_B CVA 660.0,
DVA 81.3, FCA 287.7, total −850.4; CORP_C CVA 1063.9, DVA 254.2, FCA 249.2, total −1050.3;
BANK_A_VM (10d MPoR CSA) CVA 122.6, DVA 66.6, FCA 69.4, total −125.1. Rates delta of CVA per +1 bp
(CRN, hazards fixed): BANK_A +4.1k, FUND_B −4.2k, CORP_C −9.2k. E6 left the committed collateral
outputs byte-identical (payment dates were already base dates).

**Independent review:** no High. Independent pricer, bootstrap, XVA, s.e., CS01 and CRN recomputations agree
to 1e-10 or better; arbitrage throw matches an independent solver on 1000 random curves (562/562).
Implementation choices accepted: hazards fixed in the rates delta (re-bootstrapping off the shifted
curve moves it ~0.1%); negative single-tenor CS01s are a genuine bootstrap sawtooth; total =
−BCVA + BDVA − FCA.
- M1 the `--out-dir` licensed-data guard compared paths case-sensitively, so `RESULTS`,
  lower-case drive-letter paths and `//?/` prefixes reached `results/`. **Fixed**: prefix stripped, case-insensitive
  match, plus an `fs::equivalent` walk over every existing ancestor; 9 path variants (case, 8.3 short
  name, trailing slash, `..`, `//?/`) refused, a scratch out-dir still works. (The pre-fix `//?/`
  probe wrote fixture-only output into results/, regenerated from a normal run; the report is
  byte-identical.)
- L1 fixed: the CS01 comment in xva.hpp now explains negative single-tenor CS01s. L6 fixed:
  `--paths` parsed strictly.
- Lows not fixed: L2 the TOTAL row adds BANK_A and BANK_A_VM (same book twice, per E9); L3 no unit
  test of the midpoint rule on a bracketed jump (review probe: 746.9 ± 1.0 vs daily 750.9 ± 0.5);
  L4 term / asymmetric funding and right-endpoint BCVA untested against an independent reference
  (review probe agrees to 1e-15); L5 loose tolerance in the per-tenor bump-size test; L7
  mismatched own / counterparty tenors fail only at CSV write; L8 a grid short of maturity silently
  understates XVA (documented); L9 rates delta printed only; L10 `shifted_curve` throw message
  comes from `DiscountCurve`.

**Final check:** 198/198 C++ tests, 87/87 Python tests, Phase 3 demo CSVs byte-identical,
xva report reproduces byte-identically, guard probes as above.

## Phase 6: point-in-time backtesting on US Treasury history (2026-11-22)

**Built (C++ core):** `ccr/backtest/history.hpp` (`CurveHistory`, one bootstrapped curve per trading day),
`stats.hpp` (KS with Stephens' finite-n form, AD with Marsaglia & Marsaglia 2004, CvM, exact
two-sided binomial exceedance tests, traffic light), `pit.hpp` (point-in-time G2++ fit on 3y of
daily zero-yield changes at {2,3,5,7,10}y; RnDrift and NoDrift forecast variants; exact normal PIT
for zero yields, 2,000-draw MC PIT for 5y/10y par payers; 28-day forecast spacing, horizons
1w–1y, non-overlapping subsample per horizon). Tests: tabulated p-values; 200 × 10k uniform
rejection rates (KS 11, AD 11, CvM 9 of 200); Beta(2,2) rejected; self-consistency on a 15y
model-generated history (min AD p 0.237, 0 / 360 below 0.001 over 12 seeds; 0.5× vol red at every
yield horizon ≤ 3m); fit recovery; look-ahead hygiene (bit-identical fit with later data removed);
overlap counts; 1 vs n threads bit-identical.

**Built (real-data demo, report, README):** `ccr_backtest_demo` on data/treasury_par.csv (public domain), 442 forecast dates
1993-01-04 … 2026-10-26, n = 442/442/221/110/63/31 for 1w…1y; `python/run_backtest.py` (PIT
histograms, QQ plots, `results/backtest_report.md`); README "Findings".

**Results (after fixes):** RN drift 8 green / 16 amber / 6 red (score 28); no drift 27 / 2 / 1
(score 4). RN drift is rejected: mean PIT < 0.5 in all 30 cells and falling with horizon
(forwards over-predict rates, the term premium). No drift fails only zero_2y 2w (red) and is amber
at zero_2y 1w and 1y. About 80% of the extreme PITs fall in five windows: 1994, 2000–02, 2007–08,
2019–early 2020, 2021–22.

**Independent review:** no High. Independent recomputation of all 60 statistic rows, hand PITs at 8 dates, 188
realised swap values, a 400k-draw swap MC, the calendar and the subsample counts all matched.
- M1 an MC PIT of exactly 0 / 1 (realised MtM outside all draws) was clamped to 1e-15 and
  dominated A². **Fixed**: mid-rank PIT (less + equal/2 + 1/2)/(N + 1), `n_saturated` per cell
  (18 of 2,618 swap observations per variant). Scores 31 → 28 (RN), 5 → 4 (no drift).
- M2 14 fits were demonstrably suboptimal (11 dates 2024-09 … 2025-06 and 2004-07-06 at a = 5, plus
  2013-04-29, 2014-03-31), some labelled converged. **Fixed**: `HistoricalFitOptions::extra_starts`
  (default empty, Phase 1b path bit-identical), four extra starts in the backtest default; all 14 now
  at or below the tight-box optimum (e.g. 2025-03-17 rmse_corr 0.0259 → 0.0145); a at bound 12 → 0;
  scores unchanged; "a at bound" added to the report's edge statistics.
- Also fixed: `run_backtest` throws if every fit fails; a hand-computed single-PIT unit test; README
  wording (start date, 2022 tail split, vol-bound threshold).
- Lows not fixed: the ρ → −1 ridge comes from the fit-tenor set (with 1y added 3 / 442 fits
  non-converged, scores 25 / 2); G2 kept, because choosing tenors on backtest scores would be tuning
  to the outcome, and the README says so. KS / CvM p-values slightly conservative at n = 31 (lights
  use AD, unaffected). Parameters still drift along the flat ridge on unchanged dates (rmse within
  1e-6); 202 fits Stalled / MaxIter on that ridge with an identified forecast spread (tight-box
  refit moves the 1y s.d. by a median 0.07–0.23%).

**Final check:** 239/239 C++ tests (13.5 s), 101/101 Python tests, backtest CSVs and report
reproduce byte-identically on 1 thread, Phase 3 demo CSVs byte-identical.
