# Phase 3: Exposure aggregation (EE, PFE, EPE, EEPE)

Read `docs/PLAN.md` and the Phase 2 code (`MtmCube`, grid) first.

## Goal
Turn an MtM cube (uncollateralised for now; Phase 4 feeds collateralised exposure through the same
code) into the standard exposure profiles and regulatory metrics, with Monte Carlo errors.

## 1. Profiles — `ccr/exposure/profiles.hpp`
Input: per-path exposure values E[k][p] (by default E = max(V, 0)) and the path discount factors.
For each exposure date t_k (only grid points flagged as exposure dates):
- `EE(t)`   = E[max(V,0)]             (undiscounted, used for PFE-style reporting)
- `ENE(t)`  = E[min(V,0)]
- `dEE(t)`  = E[D(0,t) max(V,0)]      (discounted, feeds CVA in Phase 5)
- `dENE(t)` = E[D(0,t) min(V,0)]      (feeds DVA)
- `PFE_q(t)` for a list of quantiles (default 0.95, 0.99) of max(V,0): sample quantile with a
  documented definition (e.g. Hyndman-Fan type 7), and a confidence interval from order statistics.
- Standard errors for EE/ENE/dEE/dENE (batch means when the cube came from RQMC; plain s.e. for
  pseudo-random; the scenario set must carry which one).
- Expected MtM E[V] for diagnostics.

## 2. Regulatory metrics — same header
Basel CCR (IMM) definitions over the first year (or to maturity if shorter):
- Effective EE: EffEE(t_k) = max(EffEE(t_{k−1}), EE(t_k)).
- EPE = time-weighted average of EE over [0, min(1y, M)], EEPE = same for Effective EE, using
  Δt-weights between exposure dates (state the rectangle rule used).
- EAD = α · EEPE with α = 1.4 configurable.
- Peak PFE and its date.

## 3. Allocation — `ccr/exposure/allocation.hpp`
- Euler (marginal) allocation of EE and dEE to trades within a netting set:
  EE_i(t) = E[V_i(t) · 1{V(t) > 0}], which sums exactly to EE(t). Requires the per-trade cube.
- Incremental EE of a new trade (with − without) as a utility.

## 4. Reporting
- `ExposureReport` struct with all profiles per netting set; CSV writer (`results/exposure_<ns>.csv`)
  and Python binding returning dicts.
- Python script `python/plot_exposure.py`: hand-written SVG of EE / PFE95 / PFE99 / ENE vs time per
  netting set (stdlib only).
- `examples/exposure_demo.cpp`: builds the Phase 1 calibrated model on the fixtures, a sample
  portfolio of ~10 swaps and 2 swaptions in 3 netting sets, writes the CSVs.

## Acceptance tests
1. **Analytic EE of a swap**: for a single payer swap, dEE(t) must equal the Phase 1 closed-form
   price at 0 of a European payer swaption expiring at t into the remaining swap (Sorensen-Bollier
   identity) within 4 s.e., at several t. Same for the receiver side vs ENE.
2. Gaussian sanity: build exposure from synthetic V ~ N(μ, s²) samples; EE matches
   μN(μ/s) + sφ(μ/s) and PFE matches μ + s·N⁻¹(q) within MC error.
3. EffEE is non-decreasing; EEPE ≥ EPE; with a constant EE profile EPE = EEPE = that constant.
4. Euler allocation sums to the netting-set EE to 1e-12 relative on every date.
5. Netting benefit: for two offsetting trades in one netting set, EE ≈ 0; split across two netting
   sets, EE = sum of standalone EEs.
6. Quantile definition test on small hand-built samples.
7. Thread-count independence.

## Out of scope
Collateral (Phase 4), credit (Phase 5).
