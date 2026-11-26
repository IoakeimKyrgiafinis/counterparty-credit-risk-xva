# Phase 4: Collateral and margining

Read `docs/PLAN.md` and the Phase 2–3 code first.

## Goal
Model variation margin under a CSA, including the margin period of risk (MPoR), and produce
collateralised exposure that runs through the Phase 3 aggregation unchanged.

## 1. CSA terms — `ccr/collateral/csa.hpp`
`Csa {threshold_cpty, threshold_own, mta, independent_amount (signed: + received), rounding,
mpor_years (default 10 business days = 10/252), margin_frequency_years (default daily → see grid
note), two_way (bool)}`; validation (non-negative thresholds/MTA/rounding, mpor ≥ 0).
Attach a CSA (optional) to each netting set.

## 2. Collateral model — `ccr/collateral/collateral.hpp`
Sign convention: V > 0 means the counterparty owes us; collateral C > 0 means we hold collateral.

- Credit support amount at a margin date m (classic Gregory / Basel formulation):
  - target T(m) = max(V(m) − H_cpty, 0) − max(−V(m) − H_own, 0) (second term only if two-way)
  - a transfer happens only if |T(m) − C_prev| ≥ MTA, rounded to `rounding`; otherwise C stays.
  - C(m) includes the independent amount separately (IA is not subject to the threshold).
- **MPoR**: exposure at exposure date t uses collateral agreed at the last margin date ≤ t − MPoR
  (the "classical" model: no margin flows during the MPoR, trade flows during the MPoR are paid).
  Collateralised exposure: E(t) = max(V(t) − C(t − MPoR), 0); negative side analogous for DVA.
- Margin dates: the simulation cannot run daily for 30 years, so margin dates are the grid points
  t_k − MPoR for each exposure date t_k (added via the Phase 2 grid builder) plus the exposure dates
  themselves. MTA path-dependence is evaluated on that margin-date sequence; document that this is an
  approximation of daily margining and quantify it in a test (below).
- Provide also the "instantaneous" no-MPoR variant (C(t) from V(t)) for comparison.
- Output: collateral balance cube and collateralised exposure cube per netting set, plugged into
  Phase 3 `profiles` (same report structure, flagged collateralised).

## 3. Demo / report
Extend `examples/exposure_demo.cpp` (or add `collateral_demo.cpp`): same portfolio, netting sets
with (a) no CSA, (b) zero-threshold daily VM with 10-day MPoR, (c) threshold 10m + MTA 0.5m;
CSV + SVG comparing EE/PFE profiles.

## Acceptance tests
1. No CSA → collateralised exposure equals uncollateralised exactly.
2. Zero threshold, zero MTA, MPoR = 0 → exposure identically 0 (ex-coupon convention from Phase 2
   matters here: check with a swap that pays a coupon on an exposure date).
3. **MPoR scaling**: zero threshold/MTA, swap portfolio: collateralised EE(t) ≈ E[(V(t) −
   V(t−MPoR))⁺] computed directly from a separate fine simulation, and approximately
   σ_ΔV/√(2π) where σ_ΔV is the s.d. of the MPoR increment; check EE scales like √MPoR for
   MPoR ∈ {5, 10, 20} days within MC error + a stated tolerance.
4. Large threshold (≥ max |V|) → equals uncollateralised.
5. Threshold H with MPoR = 0, MTA = 0: E = min(V⁺, H) path-wise.
6. MTA: collateral changes only when the move ≥ MTA; balance is path-wise consistent; compare MTA
   on the coarse margin grid with a daily-grid run on a short (1y) trade and report the difference.
7. Two-way vs one-way CSA; IA reduces exposure one-for-one when positive.
8. Rounding applied to transfer amounts, not to the balance.

## Out of scope
Initial margin (SIMM / MVA), collateral in a different currency, haircuts (allow a single
`haircut` field = 0 with a TODO if trivial).

## Design decisions

- **D1 Balance and IA.** `C_vm` is the variation-margin balance; IA is a constant added on top
  (C = C_vm + IA, IA signed, not subject to threshold/MTA/rounding). Net value used for exposure:
  X(t) = V(t) − C_vm(m(t)) − IA.
- **D2 Start.** The margin sequence starts at t = 0 with C_prev = 0; the MTA and rounding rules apply
  at t = 0 like at every other margin date.
- **D3 Transfer rule.** At margin date m: Δ = T(m) − C_prev. If Δ ≠ 0 and |Δ| ≥ MTA, Δ is rounded to
  the nearest multiple of `rounding` (ties away from zero; rounding = 0 means none) and, if the
  rounded Δ ≠ 0, C_vm(m) = C_prev + Δ_rounded; otherwise C_vm(m) = C_prev. The balance itself is never
  rounded. One-way CSA (two_way = false): T(m) = max(V(m) − H_cpty, 0) (we never post).
- **D4 Effective lag.** L = mpor_years + max(margin_frequency_years − 1/252, 0) (Basel: MPoR plus the
  remargining period minus one day). Defaults: mpor_years = 10/252, margin_frequency_years = 1/252.
  `CollateralModel { Classical, Instantaneous }`; Instantaneous forces L = 0.
- **D5 Margin dates are per netting set.** For a set with lag L and reporting dates E:
  M_s = E ∪ {max(t − L, 0) : t ∈ E}, sorted, merged at `sim::kTimeTol`. The MTA path recursion runs
  over M_s only, so one set's results never depend on another set's CSA. Collateral used at
  reporting date t is C_vm at the last m ∈ M_s with m ≤ t − L + kTimeTol, and C_vm(0) when t − L < 0.
- **D6 Cube dates.** Margin dates need V stored, so they must be cube dates. Add
  `collateral_cube_dates(pf, reporting_dates)` = reporting dates ∪ every CSA set's margin dates; the
  caller builds the grid with it. `apply_csa` takes the reporting dates and finds each needed date in
  the cube by tolerance (throws std::invalid_argument naming the missing time). `ReportOptions` gains
  `report_dates` (empty = all cube dates, i.e. Phase 3 behaviour unchanged), so uncollateralised
  sets in the same run report on the same dates.
- **D7 Data layout.** `NettingSet` gains `std::optional<collateral::Csa> csa` (csa.hpp is a plain
  header with no exposure dependency). Output per set: `CollateralisedSet {dates (reporting),
  n_paths, collateral (C_vm used at each date, [date][path]), net_values (X, [date][path])}`; a
  `compute_profiles` overload consumes it with the cube's discounts at the reporting dates; the
  report flags `collateralised` and writes the CSA terms as `# csa_*:` header lines.
- **D8 Ex-coupon.** V(t) already excludes flows paid at t (Phase 2); flows in (t − L, t] are paid and
  so are simply absent from V(t). No extra handling.
- **D9 Haircut and margin frequency.** No haircut field (out of scope). margin_frequency_years enters
  only through L (D4).
- **D10 Demo.** New `examples/collateral_demo.cpp` (target `ccr_collateral_demo`); the Phase 3 demo
  and its committed results stay untouched. One trade book (the BANK_A trades of exposure_demo)
  copied into three netting sets: NOCSA, VM_MPOR10 (zero threshold, MTA 0, rounding 0, MPoR 10d),
  THR10M (threshold 10m both ways, MTA 0.5m, rounding 10k, MPoR 10d). Same model and seed as the
  Phase 3 demo, 10,000 antithetic paths. Writes `results/collateral_<ns>.csv` and, through a new
  `--compare` mode of `python/plot_exposure.py`, `results/collateral_compare.svg` (EE and PFE 95% of
  each CSV, all strings XML-escaped).
- **D11 Budgets.** New C++ tests add at most 6 s to the suite (now 19.5 s, limit 30 s). No Python
  binding changes this phase.
- **D12 Spike bracketing (added after the first implementation pass).** Under the classical model
  X(t) jumps or dips by the net cash flow for t in [p, p + L) after each payment p. Because
  `time_weighted_average` uses the right-endpoint rule, a reporting date on p would carry that value
  for the whole preceding gap. `collateral_report_dates(pf, base_dates)` adds {T − ε, T + L − ε, T + L}
  (ε = `kSpikeBracketEps` = 1e-6) for every zcb time T of the trades of each CSA set, kept in
  (0, last base date], so the window gets weight L and a payment on the EPE horizon contributes ε.
