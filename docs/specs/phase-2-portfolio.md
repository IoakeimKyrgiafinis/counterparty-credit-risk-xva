# Phase 2: Trades, netting sets and the MtM cube

Read `docs/PLAN.md` and the Phase 1 code (`ccr/curve`, `ccr/model`, `ccr/sim`) first.

## Goal
Value a portfolio of rates trades on every simulation date and path, grouped by netting set: the
**MtM cube** V[netting set][date][path] that every later phase consumes.

## 1. Schedules — `ccr/trade/schedule.hpp`
- Generate periods from (start, maturity, frequency per year) in year fractions, backward from
  maturity with a short front stub when needed. Each period: accrual start, end, payment time
  (= end), reset time (= start), year fraction (= end − start).
- Forward-starting trades (start > 0) and seasoned trades (start < 0, i.e. already running at
  valuation) must both work.

## 2. Trades — `ccr/trade/`
- `InterestRateSwap`: notional, payer/receiver of fixed, fixed rate, fixed and float schedules
  (separate frequencies, e.g. fixed 1/y, float 4/y), optional float spread. Float coupon =
  simple forward over the period set at reset (single curve).
- `EuropeanSwaption` (physically settled): underlying swap, expiry, payer/receiver, long/short.
  Exposure after expiry: if exercised (decided on the path at expiry: underlying value > 0 for the
  holder) the trade becomes the underlying swap, otherwise it is dead. Before expiry: value with the
  G2++ conditional swaption price. For speed it is acceptable to precompute the conditional
  swaption value on a 2-D (x, y) interpolation table per (date, trade); document the interpolation
  error and test it against the direct formula.
- Common interface `Trade` with `trade_id`, `netting_set_id`, `last_date()`, and a pricing call that
  values the trade on date index k for **all paths at once** (vectorised over the date-major arrays),
  writing into an output span.

## 3. Fixings
- A float coupon whose reset time is in the past at simulation date t but whose payment is after t
  needs the rate fixed at its reset time on that path. The **grid builder** (below) puts every reset
  date that falls inside the exposure horizon onto the simulation grid, and the pricer stores
  per-path fixings when it passes a reset date.
- Resets before valuation (seasoned trades) take a fixing from a `FixingHistory` map (trade id,
  reset time → rate); missing fixing → throw.
- Cash flows paid exactly on a simulation date are **excluded** from the value at that date
  (value is ex-coupon); document this convention because Phase 4 depends on it.

## 4. Grid builder — `ccr/sim/grid.hpp`
- Input: exposure dates (e.g. weekly to 3m, monthly to 1y, quarterly after, to the last portfolio
  date) plus extra dates required by trades (resets, swaption expiries) plus extra dates requested
  by later phases (Phase 4 adds date − MPoR). Output: merged sorted unique grid, with a mapping from
  each requested exposure date to its grid index and a flag for which grid points are exposure
  dates. Merge tolerance 1e-10 years.

## 5. Portfolio pricer — `ccr/exposure/mtm_cube.hpp`
- `Portfolio`: trades + netting sets (id, counterparty name). `MtmCube`: netting sets × dates ×
  paths (float64), date-major per netting set; also optional per-trade cube (needed for Phase 3
  allocation; may be large, make it opt-in).
- Pricer loops dates, then trades, vectorised over paths, OpenMP over paths or trades; must be
  deterministic. Precompute `ZcbCoeffs` per (date, cash-flow time).
- Budget: 100 swaps (mixed 2y–30y, quarterly float) × 5,000 paths × ~150 grid dates in < 5 s Release.
- Python binding: build a small portfolio from dicts, run the cube, return summary per netting set
  (mean MtM by date) — not the full cube.

## Acceptance tests
1. Time-0 value of each swap equals its closed-form value off the curve (1e-10 × notional); par swap
   values to 0.
2. **Martingale test**: for a seasoned and a forward-starting swap,
   E[D(0,t) V(t) + Σ_{0 < τ ≤ t} D(0,τ) CF(τ)] = V(0) within 4 s.e., at several t
   (the cash flows paid up to t are discounted along the path).
3. Swaption pre-expiry: E[D(0,t) V_swaption(t)] = Phase 1 closed-form price at 0 within 4 s.e.;
   post-expiry exercised-swap value consistent with the same identity.
4. Fixings: a value just after a reset uses the stored path fixing (check against a hand
   computation on one path); a seasoned trade with a missing fixing throws.
5. Ex-coupon convention: value jumps by exactly the cash flow across a payment date.
6. Schedule edge cases: stub periods, start < 0, maturity on a grid date.
7. Netting: netting-set cube equals the sum of its trades' cubes exactly.
8. Thread-count independence of the cube.
9. Performance test (can be a separate `ccr_bench` executable, not in the unit suite) meets the budget.

## Out of scope
Cross-currency, amortising notionals, Bermudans, OIS/basis.
