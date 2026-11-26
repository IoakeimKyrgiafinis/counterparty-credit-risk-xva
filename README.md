# CCR-XVA Engine: counterparty credit risk and XVA for interest-rate books (C++20)

![CI](https://github.com/IoakeimKyrgiafinis/counterparty-credit-risk-xva/actions/workflows/ci.yml/badge.svg)

A Monte Carlo engine for books of interest-rate swaps and swaptions. It answers four questions: how much
counterparty exposure does the book carry, how much do collateral and margining reduce it, what does the
remaining credit and funding risk cost as CVA / DVA / FVA, and do the model's forecast distributions survive
1993-2026 US Treasury history?

The engine is a two-factor Hull-White (G2++) model with exact simulation, calibrated to a SOFR curve and swaption
volatilities, feeding a netting-set MtM cube, exposure metrics (EE / PFE / EPE / EEPE / EAD), a CSA collateral
model, CDS-bootstrapped XVA and a point-in-time backtest.

## Headline results

The exposure, collateral and XVA demos below run on small **synthetic sample fixtures** in `market/`
(a par curve, ATM normal vols and CDS spreads), so their numbers illustrate the machinery and are not market
quotes. The backtest runs on **real, public** US Treasury par-yield history (1990-2026).

### Exposure and collateral

`ccr_collateral_demo` collateralises the same Bank A book (4 swaps and a payer swaption) three ways. 10,000
antithetic paths, alpha = 1.4, EPE / EAD over a 1-year horizon, PFE95 is the peak over the life of the book.

| CSA for the BANK_A book | EPE | EAD | PFE 95% (peak) |
|---|---:|---:|---:|
| No CSA | 1.49m | 2.22m | 35.7m |
| Zero-threshold variation margin, 10-day MPoR | 1.16m | 1.79m | 17.9m |
| 10m threshold each way, 0.5m MTA, 10-day MPoR | 1.20m | 1.84m | 23.1m |

![EE and PFE 95% of the three CSA variants](results/collateral_compare.svg)

The three-netting-set exposure demo produces one chart per set, for example BANK_A (on its plain date grid its
EPE / EAD / PFE95 are 1.59m / 2.33m / 35.0m, slightly different from the collateral demo's collateral-bracketed
grid above):

![Exposure profile of BANK_A](results/exposure_BANK_A.svg)

### XVA

`ccr_xva_demo`, values in thousands of currency units, 40% recovery, flat 100 bp funding spread, no FBA in the
total (Total = -BCVA + BDVA - FCA):

| Netting set | CVA | DVA | FCA | Total |
|---|---:|---:|---:|---:|
| BANK_A (no CSA) | 429.5 | 631.7 | 225.9 | -64.4 |
| FUND_B (no CSA) | 660.0 | 81.3 | 287.7 | -850.4 |
| CORP_C (no CSA) | 1063.9 | 254.2 | 249.2 | -1050.3 |
| BANK_A with VM CSA | 122.6 | 66.6 | 69.4 | -125.1 |

The CVA and DVA columns are the unilateral numbers; the total uses the bilateral BCVA and BDVA. The full table
with Monte Carlo standard errors, BCVA / BDVA / FBA and the CS01 ladders is in
[`results/xva_report.md`](results/xva_report.md).

### Backtest against US Treasury history

Anderson-Darling traffic lights over 30 (subject, horizon) cells per variant; score = amber + 2 x red, lower is
better.

| Drift variant | Green | Amber | Red | Score |
|---|---:|---:|---:|---:|
| Risk-neutral forward-curve drift (`rn_drift`) | 8 | 16 | 6 | 28 |
| No drift (`no_drift`) | 27 | 2 | 1 | 4 |

Forward-curve drift is rejected (realised yields did not follow the forwards, the signature of a term premium)
and no drift largely passes.

| `no_drift` PIT histograms | `rn_drift` PIT histograms |
|---|---|
| ![PIT histograms, no drift](results/backtest_pit_hist_no_drift.svg) | ![PIT histograms, risk-neutral drift](results/backtest_pit_hist_rn_drift.svg) |

## What it does

The pipeline has six stages. Each stage lives in its own header folder under `include/ccr/`.

### 1. Market data and the G2++ model

- **Curves.** `ccr/curve/discount_curve.hpp`: log-linear interpolation on discount factors (piecewise-flat
  forwards, flat extrapolation). `bootstrap_par_curve` bootstraps a Treasury-style par curve (bills as
  money-market yields, notes and bonds as semi-annual par bonds) and reprices every input to 1e-10.
  `ccr/market/eris_curve.hpp` reads the Eris Futures SOFR end-of-day discount factors.
- **Swaption volatilities.** `python/dtcc_swaptions.py` turns public DTCC swaption trade reports into ATM normal
  vols (the grid may have missing cells and a trade-count column). `ccr/model/bachelier.hpp` prices in the normal
  model and inverts for the implied normal vol.
- **Model.** `ccr/model/g2pp.hpp` (Brigo-Mercurio, section 4.2): `r = x + y + phi(t)` with `phi` fitted to the
  curve, closed-form zero-coupon bonds, ZCB options, caplets and European swaptions (one-dimensional integral over
  x, Newton for the exercise boundary in y), also conditionally on a simulated state. The integrals of B behind the
  variance term stay accurate to about 1e-14 for mean reversions down to 1e-300.
- **Calibration.** `ccr/calib/g2pp_calibrator.hpp`: bounded Levenberg-Marquardt on ATM normal-vol errors in bp,
  four starting points, with an honest status (`converged`, `stalled`, `max_iter`) and the list of parameters
  sitting at a box edge. `ccr/calib/g2pp_historical.hpp` estimates the shape parameters (a, b, rho) from the
  covariance of daily Treasury zero-yield changes, as is common practice for XVA models: mean reversions and
  correlation are weakly identified by a sparse swaption grid, so they are fixed from history and only sigma and
  eta are calibrated to the swaption surface (`ccr_calibrate_real`). The historical sigma and eta are real-world
  (P-measure) vols and are not used for pricing.
- **Simulation.** `ccr/sim/g2pp_simulator.hpp` propagates (x, y, integral of x + y) with the exact conditional 3x3
  covariance per step, so there is no time-discretisation error on any grid. Path discount factor
  `D(0,t) = P(0,t) exp(-V(0,t)/2 - I(t))`. Pseudo-random or Sobol with a Brownian bridge and random digital shift,
  optional antithetics, OpenMP over path blocks, bit-identical for any thread count. 10,000 paths x 120 steps take
  about 16 ms.

The framework is single-curve: discounting and forwarding use the same curve.

### 2. Portfolio and MtM cube

`ccr/trade/` holds the instruments (`InterestRateSwap`, `EuropeanSwaption`, schedules, fixing histories, a pricing
context). `ccr/exposure/mtm_cube.hpp` groups trades into netting sets (`Portfolio`, `NettingSet`) and values every
trade on every date and path into an `MtmCube`. Swaps are priced with the model's closed-form bonds on each path;
swaptions use the conditional G2++ swaption formula. Netting sets net the trade values per path.

### 3. Exposure metrics

`ccr/exposure/profiles.hpp` computes from the cube, per date and netting set, with Monte Carlo standard errors
(adapted to antithetic and quasi-random samples):

- EE(t) = E[D(t) max(V, 0)], ENE(t) = E[D(t) min(V, 0)], PFE(t, q) as an order-statistic quantile with an interval;
- Basel IMM style metrics: EPE, effective EE (a running maximum), EEPE, and `EAD = alpha x EEPE` with alpha = 1.4
  and a one-year horizon cap, plus the peak PFE and its date.

`ccr/exposure/allocation.hpp` gives the Euler allocation of EE to trades, `EE_i(t) = E[V_i(t) 1{V(t) > 0}]`, which
sums exactly to the netting-set EE; `ee_without_trade` gives the EE of the set without one trade for incremental
comparison. `ccr/exposure/report.hpp` writes the CSV
profiles that `python/plot_exposure.py` draws.

### 4. Collateral

`ccr/collateral/csa.hpp` defines the CSA terms (`Csa`): thresholds for both parties, minimum transfer amount,
independent amount, rounding, margin period of risk (MPoR), remargining frequency and one-way or two-way.
`ccr/collateral/collateral.hpp` implements the **classical model**: the collateral held at t is the credit-support
amount computed on the exposure at t - MPoR (so the net exposure is `V(t) - C(t)` with `C(t)` set from `V(t - L)`),
with an `Instantaneous` model for comparison. Two details matter in practice:

- **Coupon jumps.** Payment dates make the collateralised EE jump or dip by about the net coupon for a window of
  width MPoR after each payment, because the collateral lags the cash-flow.
- **Bracketed dates.** `collateral_report_dates` adds `p - eps`, `p`, `p + MPoR - eps` and `p + MPoR` around every
  payment date p, and `collateral_cube_dates` adds the margin dates `t - MPoR`, so each jump gets its true width
  MPoR in EPE and XVA under both the midpoint and the right-endpoint rule. On plain quarterly dates that fall on
  payment dates, a 10-day jump would be weighted as if it lasted the whole quarter (EPE overstated about fivefold in
  the 1y-swap test).

### 5. Credit curves and XVA

- **CDS bootstrap.** `ccr/credit/hazard_curve.hpp` bootstraps piecewise-flat hazard curves from CDS par spreads
  (`CdsQuote`, `cds_legs`, `cds_par_spread`; quote files are read by `load_cds_spreads_csv`).
- **XVA.** `ccr/xva/xva.hpp` integrates the discounted exposure profiles against default probabilities:

  ```
  CVA  = (1 - R_c) sum_i  dEE_i   [S_c(t_{i-1}) - S_c(t_i)]
  DVA  = (1 - R_b) sum_i -dENE_i  [S_b(t_{i-1}) - S_b(t_i)]
  BCVA = CVA with each term times S_b(t_i*);  BDVA = DVA with each term times S_c(t_i*)    (first to default)
  FCA  = sum_i s_f(t_i*)  dEE_i   dt_i S_c(t_i*) S_b(t_i*)     FBA: the same with -dENE and the lend spread
  ```

  Here `dEE = E[D max(X, 0)]`, `dENE = E[D min(X, 0)]` for the (collateralised) net value X, `S` are survival
  probabilities of the counterparty (c) and the bank (b), exposure and default are independent, and
  `t_i*` is the interval midpoint. `Cva`, `Dva`, `Bcva`, `Bdva`, `Fca`, `Fba` and `Total` are reported per netting
  set and in total with Monte Carlo standard errors; `Total = -BCVA + BDVA - FCA` (FBA is excluded by default
  because it overlaps with BDVA). Midpoint (default) and right-endpoint integration rules are provided.
- **Sensitivities.** `Cs01Options` / `SetCs01`: CS01 by re-bootstrapping the hazard curve on +1 bp CDS bumps, per
  tenor and parallel, on the same exposures. The rates delta re-runs the exposures on a curve shifted by +1 bp
  (`shifted_curve`) with **common random numbers** (`xva_change`), so Monte Carlo noise cancels in the difference.

### 6. Point-in-time backtest

`ccr/backtest/` backtests the real-world G2++ forecasts against `data/treasury_par.csv` (1990-2026, public
domain). At every forecast date (every 28 days from 1993-01-04, 442 dates up to 2026-10-26) the G2++ parameters
(a, b, sigma, eta, rho) are fitted to the daily changes of the 2, 3, 5, 7 and 10y zero yields of the previous
three years only; the model is built on that day's curve; and for horizons of 1w, 2w, 1m, 3m, 6m and 1y it
forecasts the 2y, 5y and 10y zero yields (exact bivariate normal) and the MtM of 5y and 10y ATM payer swaps (2,000
seeded simulated states). The probability integral transform (PIT) of what happened is tested for uniformity on
the non-overlapping subsample with Anderson-Darling, Kolmogorov-Smirnov and Cramer-von Mises, plus 1% / 99%
exceedance counts (`ccr/backtest/pit.hpp`, `stats.hpp`, `history.hpp`). Two drift variants are compared: `rn_drift`
(risk-neutral G2++, phi fitted to the forecast-date curve) and `no_drift` (the curve shape stays, only the
Gaussian state moves). Receiver PIT = 1 - payer PIT. The full tables are in
[`results/backtest_report.md`](results/backtest_report.md); QQ plots are in `results/backtest_qq_<variant>.svg`.

**Findings.** Traffic lights on the Anderson-Darling p-value (green p >= 0.05, amber 0.01 <= p < 0.05, red
p < 0.01); score = amber + 2 x red.

| Variant | Green | Amber | Red | Score | Zero yields | Payers |
|---|---:|---:|---:|---:|---:|---:|
| rn_drift | 8 | 16 | 6 | 28 | 19 | 9 |
| no_drift | 27 | 2 | 1 | 4 | 4 | 0 |

- **Risk-neutral drift is rejected, no drift is not.** `rn_drift` fails 22 of 30 cells (6 red), `no_drift` 3
  (1 red). The failure has one direction: the mean PIT is below 0.5 everywhere and falls with the horizon (zero_2y
  0.48 at 1w, 0.42 at 3m, 0.38 at 1y; zero_5y 0.47, 0.43, 0.39), and the 1% lower-tail exceedances outnumber the
  upper ones (zero_2y 1w: 14 lower against 5 upper, expected 4.4 each). Realised yields did not follow the
  forwards. That is consistent with forwards embedding a term premium, but the backtest cannot separate that from
  the sample's mostly falling rates. With `no_drift` the mean PIT stays within 0.47-0.52.
- **Which `no_drift` cells fail.** The two amber cells and the one red cell are all the 2y zero yield: 1w (AD
  p = 0.010), 2w (red, 0.005) and 1y (0.047). At 1w and 2w the PITs have a hump in the middle and too many tail
  hits: the forecast is too wide for ordinary weeks and too narrow for large moves, which is what a
  constant-volatility Gaussian fitted to a 3y window gives against fat tails and volatility clustering. The 5y and
  10y zero yields and both payers are green at every horizon (AD p 0.074-0.847).
- **Crisis clusters.** About 80% of the extreme PITs (below 0.01 or above 0.99) fall in five windows: 1994 (bond
  sell-off, upper tail), 2000-2002 (easing, lower tail), 2007-2008 (lower tail, yields falling faster than any
  forecast), 2019-2020 (lower tail, including the dates just before the pandemic fall) and 2021-2022 (upper tail,
  the hiking cycle). Hits from overlapping horizons are strongly dependent, so these are not independent events.
  These are persistent directional moves that a zero-mean model cannot anticipate; the drift variants differ in
  size, not in where the clusters are.
- **Caveats.**
  1. Power falls with the horizon: n is 442 at 1w and 2w, 221 at 1m, 110 at 3m, 63 at 6m and 31 at 1y, so a green
     at 1y is weak evidence.
  2. 60 cells are tested and they share data across horizons, so a few amber cells are expected even from a
     correct model.
  3. sigma and eta are fitted to the real-world covariance of yield changes and are constant within a window, so
     volatility regimes show up as clusters of extremes.
  4. The historical fit often sits on the edge of the parameter box: 202 of 442 fits are not `converged`, all with
     rho below -0.99. This is the near-degenerate two-factor ridge: two almost cancelling factors with similar mean
     reversion whose difference reproduces the slope. The fits are not poor (median covariance rmse 0.0195 against
     0.0223 for converged fits; 40 random starts find an rmse at most 0.003% lower) and refitting with tight bounds
     moves the model's 1y standard deviation of the 2y, 5y and 10y yields by a median of 0.07-0.23%. The forecast
     spread is identified, the individual parameters are not. Adding the 1y yield to the fit tenors gives scores
     of 25 and 2 instead of 28 and 4; the tenor set {2, 3, 5, 7, 10}y was kept because choosing it to improve the
     scores would be tuning to the outcome the backtest is meant to test.
  5. Four extra optimiser starts (`HistoricalFitOptions::extra_starts`) fix 14 dates where the first version ended
     in a worse local minimum; the scores did not change.
  6. The Monte Carlo swap PIT is the mid-rank `(less + equal/2 + 1/2) / (N + 1)`, strictly inside (0, 1), so a
     realised MtM outside all 2,000 draws does not become an infinite Anderson-Darling term.
  7. The curve is the bootstrapped Treasury par curve in a single-curve framework, and a swap MtM at these horizons
     is mostly one rate move, so payer PITs resemble yield PITs.
  8. Neither variant has a real-world drift or term premium: that `no_drift` passes says the sample had no large
     persistent drift relative to its volatility, not that none exists.

## Repository layout

```
include/ccr/   public headers: curve, model, calib, sim, trade, exposure, collateral, credit, xva, backtest, market, math
src/           implementation of the library
examples/      demo executables (exposure, collateral, XVA, backtest, real-data calibration)
bench/         performance checks against the phase budgets (ccr_bench)
bindings/      pybind11 module _ccr (portfolio construction from Python)
tests/         GoogleTest suite and fixtures
python/        data downloaders, SVG / Markdown report scripts and their unittest suite (stdlib only)
market/        small synthetic sample fixtures: par curve, swaption vols, CDS spreads
results/       committed outputs of the demos: CSVs, SVG charts, Markdown reports
docs/          design specs (docs/specs/) and the validation log (docs/phase-log.md)
data/          downloaded market data (gitignored, created by the python/ downloaders)
```

## Build and run

### Dependencies

- CMake 3.20 or newer and a C++20 compiler (CI builds with GCC on Ubuntu 24.04).
- Eigen3 and GoogleTest.
- OpenMP (optional; used when found).
- pybind11 and Python development files (optional, for the `_ccr` module).
- The Python scripts use only the standard library (Python 3).

CMake options:

| Option | Default | Meaning |
|---|---|---|
| `CCR_NATIVE` | ON | optimise for the host CPU (`-march=native`); use `OFF` for portable binaries |
| `CCR_BUILD_TESTS` | ON | build the GoogleTest suite (`ccr_tests`) |
| `CCR_BUILD_PYTHON` | ON | build the pybind11 module `_ccr`; use `OFF` to skip it |

### Linux (Debian / Ubuntu)

```bash
sudo apt-get install -y cmake ninja-build g++ libeigen3-dev libgtest-dev pybind11-dev python3-dev
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCCR_NATIVE=OFF -DPython_EXECUTABLE=$(which python3)
cmake --build build
```

### Windows (MSYS2 UCRT64)

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-{gcc,cmake,ninja,eigen3,gtest,pybind11,python}
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=C:/msys64/ucrt64/bin/python.exe
cmake --build build
```

The `_ccr` module must be built against the same Python flavour as the toolchain (a MinGW-built extension cannot
be loaded by the MSVC-built Windows Python), so use MSYS2's Python on Windows. Executables get an `.exe` suffix
there.

### Tests

```bash
./build/ccr_tests .
python3 -m unittest discover -s python/tests
```

### Demos

The exposure, collateral and XVA demos need no downloads. Run them from the repository root; outputs go to `results/` by default.

```bash
# exposure: 3 netting sets (10 swaps, 2 swaptions); CSVs, then SVG charts
./build/ccr_exposure_demo [out_dir] [n_paths]            # defaults: results/, 10000
python3 python/plot_exposure.py                          # results/exposure_<set>.svg

# collateral: NOCSA, VM_MPOR10 and THR10M netting sets
./build/ccr_collateral_demo [out_dir] [n_paths]          # defaults: results/, 10000
python3 python/plot_exposure.py --compare                # results/collateral_compare.svg

# XVA: CVA / DVA / BCVA / BDVA / FCA / FBA, CS01 and rates delta
./build/ccr_xva_demo [--paths N] [--cds <csv> --out-dir <dir>]
python3 python/run_xva_report.py [DIR]                   # results/xva_report.md

# point-in-time backtest (needs data/treasury_par.csv, see Data), about 0.5 s
./build/ccr_backtest_demo [--data <treasury_par.csv>] [--out-dir <dir>] [--paths N] [--first YYYY-MM-DD]
python3 python/run_backtest.py [DIR]                     # SVG histograms, QQ plots, backtest_report.md

# real-data calibration of G2++ (needs the Eris curve and DTCC vols, see Data)
./build/ccr_calibrate_real <eris_csv> <vols_csv> <out_csv> [--weights count|equal] [--rho-max X] \
    [--historical data/treasury_par.csv] [--lookback-years N]

./build/ccr_bench                                        # timings against the phase budgets
```

## Data

The downloaders are standard-library Python scripts that write into a gitignored `data/` folder. They contact
only a fixed allow-list of hosts, send a generic User-Agent, rate-limit their requests and cache existing files.

| Script | Downloads | Writes |
|---|---|---|
| `python/eris_curve.py [--date D] [--start D --end D]` | Eris Futures USD SOFR end-of-day discount factors | `data/eris/Eris_<yyyymmdd>_EOD_DiscountFactors_SOFR.csv` |
| `python/dtcc_swaptions.py [--date D] [--days N] [--atm-bp X]` | DTCC public price-dissemination swaption trades, converted to ATM normal vols | `data/derived/swaption_normal_vols_<date>.csv` |
| `python/treasury_history.py [--start-year Y] [--end-year Y]` | US Treasury daily par yield curve history, 1990 onwards | `data/treasury_par.csv` |
| `python/fred_credit.py [--date D] [--refresh]` | FRED / ICE BofA option-adjusted spread series (rating and maturity buckets), turned into proxy CDS curves (OAS x maturity bucket / all-IG OAS; counterparty BBB, own A) | `data/derived/cds_proxy_spreads_<date>.csv` |

A full real-data run:

```bash
python3 python/eris_curve.py --date 2026-11-20
python3 python/dtcc_swaptions.py --date 2026-11-20 --days 20
python3 python/treasury_history.py
python3 python/fred_credit.py
./build/ccr_calibrate_real data/eris/Eris_20261120_EOD_DiscountFactors_SOFR.csv \
    data/derived/swaption_normal_vols_2026-11-20.csv results/calibration_real_2026-11-20.csv \
    --weights count --historical data/treasury_par.csv
./build/ccr_xva_demo --cds data/derived/cds_proxy_spreads_<date>.csv --out-dir data/derived/xva
```

Licensing:

- The **FRED ICE BofA OAS series are licensed**. Their raw values and anything derived from them (the proxy CDS
  spreads and XVA numbers computed from them) are never committed. `ccr_xva_demo` enforces this: `--cds` requires
  an explicit `--out-dir`, and it refuses an `--out-dir` that is inside `results/`. The XVA numbers in this
  repository come from the synthetic `market/sample_cds_spreads.csv`. The proxy is also only illustrative: OAS is a
  bond spread, not a CDS spread, and the bond-CDS basis can be tens of bp.
- The **US Treasury par yield curve data is public domain**, so the backtest and its results are committed.
- The Eris SOFR discount factors and the DTCC public dissemination files are public; only the derived calibration
  summary (`results/calibration_real_2026-11-20.csv`) is committed.

## Validation

The repository has about 239 C++ tests (GoogleTest) and 101 Python tests (unittest). The principles:

- Tests compare against **closed forms or independent computations**: for example the G2++ bonds, caplets and
  swaptions against numerical integration and Monte Carlo, the swap CVA against a semi-analytic reference, XVA on
  a constant exposure against its closed forms, CS01 against a smaller bump and an analytic derivative, and XVA
  values against a per-path reference for every sampling scheme.
- Tolerances are **justified by Monte Carlo error** (standard errors of the estimator at the test's path count)
  rather than tuned until the test passes.
- Results are **bit-identical for any thread count**: the simulator, the cube, the allocation and the XVA tests
  check that results do not depend on the number of threads.
- Every stage was **independently reviewed** against its specification. Findings, fixes and the checks run after
  each stage are recorded in [`docs/phase-log.md`](docs/phase-log.md), the validation log; the design specs for each
  stage are in [`docs/specs/`](docs/specs/).

## Limitations

- **No wrong-way risk.** The XVA (`ccr/xva/xva.hpp`) assumes the exposure and the default times of the counterparty
  and of the bank are independent: CVA, DVA and the funding adjustments are discounted expected exposures weighted
  by default probabilities from the CDS curves, with no dependence between the exposure scenarios and the credit
  spread. Wrong-way risk (exposure growing when the counterparty's credit quality deteriorates, for example a
  counterparty that is short the rates it pays on) is therefore not captured and CVA is understated for such
  names; right-way risk would be overstated by the same assumption. Stochastic credit and WWR models are out of
  scope.
- **Single curve.** Discounting and forwarding use the same curve; there is no OIS discounting, no SOFR / Treasury
  basis and no tenor basis. Swap and swaption values ignore the funding / collateral-rate distinction a production
  multi-curve setup would make.
- **Constant volatility.** G2++ has constant sigma and eta; there is no time-dependent sigma(t), so the swaption
  surface is fitted with one set of parameters (the fit RMSE on real data is of the order of 10-20 bp).
- **Single currency.** No FX, cross-currency or multi-currency netting.
- **No IM, MVA or KVA.** Initial margin (SIMM or schedule), MVA and capital (KVA) are not modelled; collateral is
  variation margin with thresholds, MTA, independent amount and rounding.
- **Backtest scope.** The backtest tests marginal forecast distributions of yields and swap MtMs, not full
  exposure profiles, and has no real-world drift or term-premium model (see the caveats above).

## License

MIT, see [LICENSE](LICENSE).
