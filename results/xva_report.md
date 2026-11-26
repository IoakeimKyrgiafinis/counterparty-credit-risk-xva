# XVA report

Run: n_paths = 10000, rng = pseudo, antithetic = 1, seed = 2026, rule = midpoint, recovery = 0.400000, funding_spread_bp = 100.000000, include_fba = 0, cds_file = sample_cds_spreads.csv.

## CVA, DVA and funding adjustments

All numbers are positive amounts (currency units, value +- Monte Carlo standard error). `Total` = -BCVA + BDVA - FCA (FBA excluded), the adjustment to the risk-free value.

| Netting set | Curve | CVA | DVA | BCVA | BDVA | FCA | FBA | Total |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| BANK_A | counterparty | 429,542 +- 4,071 | 631,662 +- 3,158 | 405,366 +- 3,861 | 566,860 +- 2,803 | 225,916 +- 2,192 | 615,810 +- 2,780 | -64,423 +- 3,364 |
| FUND_B | FUND_B | 659,981 +- 1,469 | 81,315 +- 905 | 634,823 +- 1,400 | 72,184 +- 804 | 287,737 +- 553 | 78,631 +- 878 | -850,376 +- 1,485 |
| CORP_C | CORP_C | 1,063,946 +- 8,952 | 254,156 +- 1,579 | 980,853 +- 8,194 | 179,765 +- 1,134 | 249,211 +- 1,969 | 174,312 +- 1,098 | -1,050,299 +- 9,055 |
| BANK_A_VM (CSA) | counterparty | 122,638 +- 123 | 66,616 +- 67 | 116,102 +- 118 | 60,378 +- 63 | 69,400 +- 75 | 68,184 +- 75 | -125,124 +- 133 |
| TOTAL | - | 2,276,107 +- 13,917 | 1,033,749 +- 5,458 | 2,137,143 +- 12,929 | 879,186 +- 4,628 | 832,264 +- 4,532 | 936,938 +- 4,662 | -2,090,222 +- 12,851 |

## CS01

Change of the value per +1 bp on the par CDS spreads (the hazard curve is re-bootstrapped, the exposures are not re-simulated). CVA and BCVA bump the counterparty curve, BDVA bumps the bank's own curve.

### BANK_A (curve: counterparty)

| Tenor (y) | CVA | BCVA | BDVA (own) |
|---:|---:|---:|---:|
| 0.5 | -48.62 | -48.12 | -231.88 |
| 1 | -177.26 | -173.49 | 1.73 |
| 2 | -308.92 | -292.35 | 31.96 |
| 3 | -6.59 | 23.65 | 244.02 |
| 5 | 572.34 | 596.52 | 1,622.27 |
| 7 | 1,060.18 | 1,006.84 | 1,718.58 |
| 10 | 1,016.15 | 894.15 | 2,400.06 |
| parallel | 2,104.98 | 2,005.08 | 5,784.53 |

### FUND_B (curve: FUND_B)

| Tenor (y) | CVA | BCVA | BDVA (own) |
|---:|---:|---:|---:|
| 0.5 | -342.36 | -339.03 | 9.63 |
| 1 | 322.04 | 327.03 | -121.53 |
| 2 | 467.23 | 472.88 | -91.03 |
| 3 | 353.39 | 365.97 | 85.89 |
| 5 | 184.91 | 227.85 | 413.25 |
| 7 | 1,677.20 | 1,532.58 | 451.38 |
| 10 | 0.00 | 0.00 | 0.00 |
| parallel | 2,661.95 | 2,586.82 | 747.01 |

### CORP_C (curve: CORP_C)

| Tenor (y) | CVA | BCVA | BDVA (own) |
|---:|---:|---:|---:|
| 0.5 | -64.93 | -64.32 | -29.88 |
| 1 | -40.94 | -38.45 | -102.07 |
| 2 | -213.41 | -200.84 | -75.49 |
| 3 | -75.43 | -48.05 | -74.84 |
| 5 | -60.51 | 1.05 | 109.55 |
| 7 | -673.03 | -449.04 | 167.30 |
| 10 | 2,910.05 | 2,492.59 | 1,596.98 |
| parallel | 1,786.14 | 1,696.28 | 1,591.62 |

### BANK_A_VM (curve: counterparty)

| Tenor (y) | CVA | BCVA | BDVA (own) |
|---:|---:|---:|---:|
| 0.5 | -0.85 | -0.60 | -3.26 |
| 1 | -22.06 | -21.02 | 3.94 |
| 2 | -16.10 | -12.77 | 18.05 |
| 3 | 46.81 | 52.72 | 47.02 |
| 5 | 124.25 | 130.38 | 183.99 |
| 7 | 180.19 | 179.36 | 177.59 |
| 10 | 340.44 | 297.81 | 217.78 |
| parallel | 652.02 | 625.27 | 644.81 |

## Method

- Exposure: Monte Carlo of a G2++ model on the calibrated curve; discounted exposure profiles dEE = E[D max(X,0)] and dENE = E[D min(X,0)], X the net value (collateralised for CSA sets).
- Credit: piecewise-constant hazard curves bootstrapped from par CDS spreads (quarterly premium, accrual on default, recovery as in the CSV header); default times independent of each other and of the exposure.
- CVA = (1 - R_c) sum dEE [S_c(t_{i-1}) - S_c(t_i)], DVA the same on -dENE with the bank's own curve; BCVA / BDVA weight each term by the survival of the other party (first-to-default).
- FCA / FBA = sum s(t) dEE (or -dENE) dt S_c S_b with a symmetric funding spread. FBA overlaps with DVA (with a funding spread close to the own credit spread both describe the same benefit), so it is reported but excluded from the total.
- Integration: exposure at the interval midpoint (average of the two endpoint values); survival of the other party and the funding terms at the interval midpoint.
- Limitation: no wrong-way risk (exposure and default are independent).
