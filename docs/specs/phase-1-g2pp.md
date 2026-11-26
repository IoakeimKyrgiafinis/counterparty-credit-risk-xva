# Phase 1: Discount curve and G2++ (2-factor Hull-White) model

Read `docs/PLAN.md` first (conventions, build commands, severity rules).

## Goal
A single-curve rates model that later phases use to simulate the yield curve along Monte Carlo paths:
an initial discount curve, the G2++ model with its closed-form bond, bond-option and swaption prices,
calibration to an ATM swaption matrix, and an **exact** (no time-discretisation error) path generator.

Single-curve framework: discounting and forwarding from the same curve (no OIS/basis). State this in
the README as a known limitation.

## 1. Discount curve — `ccr/curve/discount_curve.hpp`
- `DiscountCurve` built from pillar times `t_i > 0` (strictly increasing) and discount factors
  `P(0,t_i)` in (0, 1]; also a factory from continuously-compounded zero rates.
- Interpolation: **log-linear on discount factors** (piecewise-flat instantaneous forwards).
  Before the first pillar: flat forward equal to the first segment. After the last: flat extrapolation
  of the last forward.
- Methods: `df(t)`, `zero_rate(t)`, `fwd(t)` (instantaneous, right-continuous),
  `fwd_rate(t1, t2)` (simple), `df(0) == 1`.
- `bootstrap_par_curve(tenors, par_yields, coupon_freq = 2)`: US-Treasury style. Tenors below 1y are
  treated as zero-coupon money-market yields (simple compounding over the tenor); tenors ≥ 1y as par
  bonds with semi-annual coupons, par yields linearly interpolated on the semi-annual coupon grid,
  bootstrapped sequentially. Must reprice every input par bond to 1e-10.
- Fixture: `market/sample_par_curve.csv` (tenor_years, par_yield) with a realistic UST-like shape
  (1M..30Y, 4.2%–4.8% range, mildly humped). Mark it synthetic in a header comment.

## 2. G2++ model — `ccr/model/g2pp.hpp`
dx = −a x dt + σ dW1, dy = −b y dt + η dW2, d⟨W1,W2⟩ = ρ dt, r(t) = x + y + φ(t), x(0)=y(0)=0,
with φ fitted to the input curve (Brigo & Mercurio, *Interest Rate Models*, §4.2).

- `G2ppParams {a, b, sigma, eta, rho}` with validation (a, b, sigma, eta > 0, |rho| < 1, a ≠ b
  within 1e-8; document the a ≈ b limit handling or forbid it explicitly).
- `V(t, T)` (variance of ∫_t^T (x+y) du), `B(z, t, T) = (1 − e^{−z(T−t)})/z`.
- `zcb(t, T, x, y)` = P(0,T)/P(0,t) · exp{½[V(t,T) − V(0,T) + V(0,t)] − B(a,t,T) x − B(b,t,T) y}.
  Must be cheap and allocation-free: Phase 2 calls it ~10⁸ times. Provide a way to precompute the
  deterministic part for a fixed (t, T) pair (e.g. `ZcbCoeffs {log_A, Ba, Bb}`).
- Closed forms at time 0:
  - ZCB call/put `zbo(T, S, K, is_call)` (Brigo-Mercurio eq. 4.22 style, with Σ² for two factors).
  - Caplet/floorlet via ZCB put/call.
  - **European payer/receiver swaption** via the Brigo-Mercurio one-dimensional integral
    (§4.2.5: integrate over x, root-find ȳ(x) per x, Gauss-Hermite or adaptive quadrature).
    Swap: fixed leg with given year fractions and payment times, floating leg at par (single curve),
    so value = annuity form. Accuracy target: 1e-7 relative to notional.
- Bachelier (normal) swaption price and implied normal vol (robust inversion; return NaN outside
  no-arbitrage bounds rather than throwing).

## 3. Calibration — `ccr/calib/g2pp_calibrator.hpp`
- Input: ATM swaption normal vols on an expiry × tenor grid + the curve. Fixture
  `market/sample_swaption_normal_vols.csv` (expiries 1,2,3,5,7,10y × tenors 1,2,5,10y, USD-like
  80–120 bp, marked synthetic).
- Levenberg-Marquardt (`ccr::math::levenberg_marquardt`) on **normal-vol** errors in bp (convert model
  price → implied normal vol), parameters mapped to an unconstrained space (log for positive params,
  tanh/atanh for rho). Multi-start from 3–5 seeds, keep best. Report RMSE in bp, per-instrument
  errors, parameters, iterations, convergence flag.
- Must run in < 2 s for the 24-instrument fixture.

## 4. Exact path generator — `ccr/sim/g2pp_simulator.hpp`
- Simulate under the risk-neutral (bank-account) measure on an arbitrary increasing time grid
  `0 = t_0 < t_1 < … < t_n`.
- **Exact transition** of the Gaussian vector (x, y, I) where I(t) = ∫_0^t (x+y) du: derive the 3×3
  conditional covariance over each step [s, t] analytically (document the formulas in a comment),
  Cholesky it once per step, drive with 3 standard normals per step. No Euler steps anywhere.
- Path discount factor: D(0,t) = exp(−∫_0^t r du) = P(0,t) · exp(−½ V(0,t) − I(t)).
- Output `ScenarioSet`: `grid`, `n_paths`, and date-major contiguous arrays `x`, `y`, `log_disc`
  indexed `k * n_paths + p` (so Phase 2 can price one date across all paths in a tight loop).
  Accessors for x/y/D at (k, p).
- RNG: pseudo-random (`mt19937_64`, seeded per block of paths so output is identical for any thread
  count) or Sobol with random shift. Option for antithetic pairs. OpenMP over path blocks.
- Budget: 10,000 paths × 120 steps in < 0.5 s Release.

## 5. Python bindings
Expose: curve construction/bootstrap and `df`, G2++ params, `zcb`, `zbo`, `swaption`, calibration
(returns dict), and a simulator call returning grid, x, y, discount as nested lists (keep it small:
for diagnostics only).

## Acceptance tests (must exist and pass)
1. Bootstrap reprices all input par yields (1e-10); log-linear interpolation exact at pillars,
   `fwd` piecewise constant between pillars.
2. Model fits the curve: `zcb(0, T, 0, 0) == P(0,T)` to 1e-14 for many T.
3. **MC martingale test**: mean of D(0,t_k) over 50k paths equals P(0,t_k) within 4 standard errors
   at every grid date up to 30y; also E[D(0,t) P(t,T)] = P(0,T).
4. Exact-transition check: sample variance of I(t) matches V(0,t); covariance of (x, y) matches the
   closed form; results independent of grid refinement (coarse vs fine grid give the same
   distribution at a common date, within MC error).
5. ZCB option closed form vs MC within 4 s.e.; put-call parity to 1e-12.
6. Swaption: (a) one-payment swaption equals the corresponding ZCB option; (b) multi-period swaption
   vs MC within 4 s.e. for ITM/ATM/OTM, payer and receiver; (c) payer − receiver = forward swap value.
7. Bachelier implied-vol round trip across strikes and vols.
8. Calibration recovers synthetic data generated from known parameters to < 0.05 bp RMSE, and fits
   the fixture to a reported RMSE (assert < 5 bp).
9. Thread-count independence: the simulator output is bit-identical with 1 and N threads.
10. Invalid inputs (non-increasing grid, negative vols, |rho| ≥ 1, non-monotone pillars) throw.

## Out of scope
Multi-curve, real-world measure (Phase 6 adds it), stochastic vol, calendars.
