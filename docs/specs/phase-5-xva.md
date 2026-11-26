# Phase 5: Credit curves and XVA

Read `docs/PLAN.md` and the Phase 1–4 code first.

## Goal
Price CVA, DVA, bilateral CVA and funding adjustments for each netting set from the discounted
exposure profiles, with credit sensitivities and an end-to-end demo.

## 1. Credit curve — `ccr/credit/hazard_curve.hpp`
- Piecewise-constant hazard rates; survival S(t) = exp(−∫λ). Methods: `survival(t)`,
  `default_prob(t1, t2)`, `hazard(t)`.
- **CDS bootstrap** from par spreads at standard tenors (0.5,1,2,3,5,7,10y), recovery R (default 40%),
  quarterly premium, accrual-on-default included (mid-period approximation), discounting off the
  Phase 1 curve. Must reprice every input CDS to zero to 1e-10 (relative to notional); throw a clear
  error if a spread set has no non-negative hazard solution (arbitrage).
- Fixture `market/sample_cds_spreads.csv`: a counterparty (BBB-like, 80–180 bp upward) and own
  (A-like, 50–100 bp).

## 2. XVA — `ccr/xva/xva.hpp`
On the exposure-date grid t_0 < … < t_n (midpoint or end-point rule, state which; default:
exposure at the interval midpoint by averaging the two endpoint dEE values):
- Unilateral **CVA** = (1 − R_c) Σ dEE(t_i*) · [S_c(t_{i−1}) − S_c(t_i)].
- **DVA** = (1 − R_b) Σ (−dENE(t_i*)) · [S_b(t_{i−1}) − S_b(t_i)]  (report as a positive number,
  state the sign convention for P&L).
- **Bilateral (first-to-default) CVA/DVA**: weight each term by the survival of the other party,
  assuming independent default times.
- **FVA**: FCA = Σ s_f(t) dEE Δt·(joint survival), FBA = Σ s_b(t)(−dENE) Δt·(joint survival), with a
  flat or term funding spread; document the symmetric-vs-asymmetric choice and the DVA/FBA overlap.
- Both uncollateralised and collateralised (Phase 4) inputs; output per netting set + totals.
- **CS01** (bump each CDS par spread by 1 bp, re-bootstrap, reprice CVA using the same exposures —
  no re-simulation) and **parallel CS01**. Also a rates delta of CVA by re-running the simulation
  with a +1 bp parallel curve shift and **common random numbers**.
- Independence of exposure and default (no wrong-way risk). Add a short note on WWR in the README
  as a limitation; optional stretch: a simple WWR stress by scaling exposure in default scenarios.

## 3. End-to-end demo
`examples/xva_demo.cpp` + `python/run_xva_report.py`: curve bootstrap → G2++ calibration →
simulation → cube → exposures (no CSA / CSA) → CVA/DVA/FVA table + CS01 per tenor; CSV +
markdown summary in `results/`.

## Acceptance tests
1. CDS bootstrap reprices inputs; flat spread s with recovery R gives λ ≈ s/(1−R) (credit triangle)
   within the accrual approximation; hazard non-negative.
2. **Semi-analytic CVA of a single swap**: CVA from the simulated dEE vs CVA computed with dEE from
   Phase 1 closed-form swaptions (Sorensen-Bollier) on the same grid: agree within 4 s.e.
3. Zero spread → CVA = 0; R = 1 → CVA = 0; CVA linear in (1−R).
4. Bilateral: with own spread → 0, bilateral CVA → unilateral CVA.
5. Perfectly collateralised (Phase 4 test 2 setup) → CVA ≈ 0.
6. CS01 by bump vs a finite-difference with a smaller bump agree; sum of tenor CS01s ≈ parallel CS01
   (within non-linearity, stated tolerance).
7. CRN rates delta is stable: standard error of the delta with CRN much smaller than without (assert
   ratio).

## Out of scope
KVA/MVA, stochastic credit, WWR models beyond the stress.

## Design decisions

- **E1 CDS conventions.** Times in year fractions from 0; premium dates every 0.25y up to the tenor
  (short last period if the tenor is not a multiple). Premium leg: s Σ α_i P(t_i) S(t_i) plus
  accrual on default s Σ (α_i / 2) P(t_i*) [S(t_{i−1}) − S(t_i)], t_i* the period midpoint.
  Protection leg: (1 − R) Σ_j P(u_j*) [S(u_{j−1}) − S(u_j)] on sub-steps u_j of at most 1/52y inside
  each premium period, u_j* the sub-step midpoint. Sequential bootstrap, one constant hazard per
  tenor interval, solved by a bracketed root finder on λ ∈ [0, λ_max]; if PV(λ = 0) already has the
  wrong sign (no λ ≥ 0 reprices the quote) throw std::invalid_argument naming the tenor. Reprice
  tolerance 1e-10 of notional. Hazard is flat after the last tenor.
- **E2 Input format.** CSV `name,tenor_years,par_spread_bp` (the format of the Phase 1b proxy file
  `data/derived/cds_proxy_spreads_*.csv`): loader `credit::load_cds_spreads_csv(path)` →
  map name → sorted (tenor, spread). Committed fixture `market/sample_cds_spreads.csv` (synthetic):
  `counterparty` 80→180 bp and `own` 50→100 bp over 0.5…10y, plus `FUND_B` (BBB-, 120→260) and
  `CORP_C` (BB, 200→380). The demo uses the curve named like the netting set if present, else
  `counterparty`. Recovery 40% for all.
- **E3 Integration rule.** `XvaOptions::rule ∈ {Midpoint (default), RightEndpoint}`; Midpoint uses
  (dEE(t_{i−1}) + dEE(t_i)) / 2 for interval (t_{i−1}, t_i]. Survival of the other party and the
  funding-spread / joint-survival factors are evaluated at the interval midpoint time.
- **E4 Bilateral.** First-to-default with independent default times:
  BCVA = (1 − R_c) Σ dEE* [S_c(t_{i−1}) − S_c(t_i)] S_b(t_i*), BDVA symmetric. Unilateral CVA/DVA
  are reported too. All XVA numbers are reported as positive amounts; the value adjustment is
  −BCVA + BDVA − FCA + FBA, and the reported "total" excludes FBA by default
  (`XvaOptions::include_fba = false`) because with a funding spread close to the own spread FBA
  double counts DVA (document this in xva.hpp).
- **E5 Funding.** Funding spread curve: flat or piecewise-constant on tenors
  (`FundingCurve{tenors, spreads}`); separate borrow (s_f, FCA) and lend (s_b, FBA) curves,
  default symmetric (s_b = s_f). FCA = Σ s_f(t_i*) dEE* Δt_i S_c(t_i*) S_b(t_i*); FBA analogous on
  −dENE.
- **E6 Collateral bracket, extend D12b.** For a step function that holds on [T, T + L) the
  midpoint rule needs T itself as a date. Change `collateral_report_dates` to add
  {T − ε, T, T + L − ε, T + L}; both rules then weight the jump by L. Regenerate
  `results/collateral_*` (EPE moves only by O(ε)); update the test and the header comment.
- **E7 Monte Carlo error.** XVA from a cube is a linear functional of path values, so compute the
  per-path contributions and the s.e. with the Phase 3 sampling rule (antithetic pairs / RQMC
  replicates). CVA, DVA, FCA, FBA all carry an s.e.
- **E8 Sensitivities.** CS01 per tenor: +1 bp on one par spread, re-bootstrap, reprice on the same
  exposures; parallel CS01: all tenors +1 bp. Report for BCVA and unilateral CVA (counterparty
  curve) and for BDVA (own curve). Rates delta: P(T) → P(T) e^{−0.0001 T}, G2++ parameters kept,
  re-simulate with the same seed (CRN) and re-price the cube; s.e. of the delta from per-path
  differences. Without-CRN comparison (different seed) only in the test.
- **E9 Demo.** `examples/xva_demo.cpp` (`ccr_xva_demo`): the Phase 3 sample-fixture model and book
  (BANK_A, FUND_B, CORP_C, no CSA) plus BANK_A's book under the Phase 4 VM_MPOR10 CSA as
  `BANK_A_VM`; 10,000 antithetic paths, Phase 3 seed. Writes `results/xva_summary.csv` (one row per
  set + total: CVA, DVA, BCVA, BDVA, FCA, FBA, each with s.e., total) and `results/xva_cs01.csv`
  (set × tenor). Optional `--cds <csv> --out-dir <dir>` to run on the real proxy curves; licensed
  ICE-derived numbers must never go to `results/` (refuse `--cds` without `--out-dir`, and refuse an
  out-dir inside `results/`). `python/run_xva_report.py` (stdlib only) turns the two CSVs into
  `results/xva_report.md` (tables plus a short method note) for any directory it is given.
- **E10 WWR.** README gets a "Limitations" note on wrong-way risk (independence assumed). No stress.
- **E11 Scope and budgets.** No Python binding changes. New C++ tests add at most 6 s (suite now
  ~19 s, limit 30 s). Phase 3 demo outputs must stay byte-identical; Phase 4 collateral outputs
  change only through E6.
