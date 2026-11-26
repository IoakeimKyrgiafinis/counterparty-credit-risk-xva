# Test fixtures

- `eris_sample.csv`: **SYNTHETIC** (not real market data). Imitates the real Eris
  `Eris_<yyyymmdd>_EOD_DiscountFactors_SOFR.csv` layout exactly (same header, `MM/DD/YYYY` dates, first
  row is the valuation date with DF 1, empty ForwardRate/ValueDate/MaturityDate on a non-business day),
  but with 10 sparse rows instead of a daily 50-year grid. DFs are `exp(-0.04 * days / 360)` from the
  valuation date 2027-02-27; the pillars (+1, +2, +89, +181, +365, +368, +731, +1826, +3653 days) span
  the 2028 leap day. The real files have no comment lines and `load_eris_discount_factors` does not
  accept them, so the SYNTHETIC mark lives here and not in the file.

- `treasury_sample.csv`: **SYNTHETIC** (not real market data). Imitates `data/treasury_par.csv` (header
  `date,1M,2M,3M,4M,6M,1Y,2Y,3Y,5Y,7Y,10Y,20Y,30Y`, ISO dates, percent) with 436 weekday rows from
  2018-09-04 to 2020-05-29 generated from a seeded three-factor random walk, rounded to 0.01%. Weekends and 19
  US holidays are absent (e.g. 2019-01-21); 4M is never quoted, 2M is empty before 2018-10-16, 20Y before
  2018-12-01, 30Y on 2019-03-04..15; 2019-06-12 has nothing beyond 7Y (the loader skips it when the longest
  tenor must be 10Y). Used by the Phase 6 backtest tests.
