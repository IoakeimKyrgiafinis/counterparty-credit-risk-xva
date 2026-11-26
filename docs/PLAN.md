# Development plan: CCR-XVA Engine

Question the project answers: **how much counterparty exposure does a rates book carry, how much do
collateral and margining take off, what does it cost as CVA/DVA/FVA, and do the exposure forecasts
survive point-in-time (PIT) backtesting on real US Treasury history?**

## Phases

| Phase | Spec | Delivers | Depends on |
|---|---|---|---|
| 1 | [specs/phase-1-g2pp.md](specs/phase-1-g2pp.md) | Discount curve, G2++ model, exact path generator, ZCB/caplet/swaption closed forms, swaption calibration (LM) | scaffold |
| 1b | [specs/phase-1b-market-data.md](specs/phase-1b-market-data.md) | Real data: Eris SOFR curve, DTCC swaption trades → ATM normal vol grid, FRED credit-spread proxies, Treasury history; real-data calibration | 1 |
| 2 | [specs/phase-2-portfolio.md](specs/phase-2-portfolio.md) | IRS + European swaption trades, schedules, fixings, netting sets, simulation grid builder, MtM cube | 1 |
| 3 | [specs/phase-3-exposure.md](specs/phase-3-exposure.md) | EE / ENE / PFE / EPE / EEPE, discounted profiles, MC errors, trade-level EE allocation | 2 |
| 4 | [specs/phase-4-collateral.md](specs/phase-4-collateral.md) | CSA (thresholds, MTA, IA, rounding), VM with margin period of risk, collateralised profiles | 3 |
| 5 | [specs/phase-5-xva.md](specs/phase-5-xva.md) | CDS hazard bootstrap, CVA / DVA / bilateral CVA, FCA/FBA, CS01, end-to-end XVA demo | 4 |
| 6 | [specs/phase-6-backtest.md](specs/phase-6-backtest.md) | Treasury history loader, historical G2++ fit, PIT backtests (risk factor + portfolio), AD/KS/CvM, traffic light, report | 1-5 |

## Development process

Each phase went through the same stages, with one review round only:

1. **Implementation** against the written phase spec: the full phase, with tests, a clean build and a run
   of the whole test suite. Open choices and contradictions with the spec were resolved as design
   decisions and recorded in the spec, not guessed.
2. **Independent review** from a fresh context, working from the spec, the list of changed
   files and a checklist of the riskiest points. The review reads the code, builds, runs the tests, and
   writes its own probes (outside the repo) to check the maths and edge cases. It does **not** edit repo
   files. Findings are graded:
   - **High**: wrong numbers, broken build/tests, crash/UB, a spec acceptance criterion not met, or an
     API that makes a later phase impossible without rework.
   - **Medium**: correct on the tested cases but wrong or fragile on plausible inputs, a missing input
     check the spec asks for, a test gap that would hide a likely bug, or a performance problem that
     breaks a later phase's budget.
   - **Low**: style, naming, comments, minor performance, nice-to-haves.
   Each finding: severity, file:line, what is wrong, concrete repro or failing input, suggested fix.
3. **Triage**: each High and Medium is confirmed (the repro is rerun or the derivation checked) and
   false alarms are dropped, with the reason recorded. This is not a second review.
4. **Fixes**: every confirmed High and Medium is fixed, with a regression test for each where
   testable, then everything is rebuilt and rerun. Lows are listed in the phase log but not fixed.
5. **Final check and commit**: build and tests are checked again, the outcome is recorded in
   `docs/phase-log.md`, and the phase is committed (one commit per phase on `main`, message
   `Phase N: <title>` with a short summary of what was built and fixed). There is no second review
   round.

The review covers the phase's changes since the previous phase commit (`git status` / `git diff HEAD`).

## Data
Unit tests use small committed synthetic fixtures. Demos and studies use real public data (Phase 1b):
Eris SOFR discount factors, DTCC public swaption trades, FRED ICE BofA OAS (licensed, never
committed), US Treasury par yields. Raw downloads live in `data/` (gitignored).

## Conventions (all phases)

- C++20, namespace `ccr::<area>`, headers in `include/ccr/<area>/`, sources in `src/<area>/`,
  tests in `tests/test_<area>_*.cpp`, all registered in `CMakeLists.txt`.
- Time is in **year fractions** (ACT/365F from a valuation date). No holiday calendars; schedules are
  generated in year fractions. Rates continuously compounded unless a spec says otherwise.
- Linear algebra with Eigen; OpenMP over paths. Results must be **bit-identical for any thread count**
  (seed per path block, not per thread).
- Randomness: `std::mt19937_64` + `inv_norm_cdf`, or `SobolSequence` with random digital shift. Every
  MC result reports a standard error (independent batches / shifts for QMC).
- Errors: invalid inputs throw `std::invalid_argument` with a message saying which input.
- Python bindings (`bindings/py_bindings.cpp`) use `pybind11/stl.h` with lists/dicts only: the MSYS2
  Python has **no numpy/scipy/matplotlib**. Python scripts use the standard library only; plots are
  hand-written SVG, so no plotting library is needed.
- Build/test commands (Git Bash):
  ```bash
  export PATH="/c/msys64/ucrt64/bin:$PATH"
  cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=C:/msys64/ucrt64/bin/python.exe
  cmake --build build && ./build/ccr_tests.exe
  ```
  The full test suite must stay under ~30 s in Release.
- Tests compare against closed forms or independent computations, not against numbers the code
  itself produced. Tolerances must be justified by an MC error (e.g. 4 standard errors) or a
  discretisation order, written in a comment next to the tolerance.
