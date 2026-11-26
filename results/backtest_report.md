# Point-in-time backtest report

Run: data = US Treasury par yields (public domain), 9228 trading days 1990-01-02 .. 2026-11-20; forecast_dates = 442 from 1993-01-04 to 2026-10-26, every 28 days; horizons = 1w,2w,1m,3m,6m,1y; lookback_days = 1096; fit_tenors = 2,3,5,7,10; n_paths = 2000; seed = 20240607.

## Traffic lights (Anderson-Darling p-value)

Each cell: light (G p >= 0.05, A 0.01 <= p < 0.05, R p < 0.01) and the Anderson-Darling p-value of the non-overlapping subsample. `zero_Ny` = N-year zero yield, `payer_Ny` = N-year ATM payer swap MtM.

### risk-neutral drift (RnDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | R 0.003 | R 0.007 | R 0.006 | R 0.003 | A 0.010 | R 0.001 |
| zero_5y | A 0.017 | G 0.084 | A 0.048 | A 0.017 | A 0.040 | A 0.017 |
| zero_10y | A 0.014 | A 0.032 | G 0.113 | A 0.038 | G 0.115 | G 0.085 |
| payer_5y | A 0.026 | G 0.198 | G 0.061 | A 0.014 | A 0.037 | R 0.007 |
| payer_10y | A 0.015 | A 0.047 | G 0.089 | A 0.028 | G 0.089 | A 0.048 |

### no drift (NoDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | A 0.010 | R 0.005 | G 0.112 | G 0.227 | G 0.217 | A 0.047 |
| zero_5y | G 0.116 | G 0.172 | G 0.530 | G 0.782 | G 0.520 | G 0.516 |
| zero_10y | G 0.074 | G 0.125 | G 0.707 | G 0.565 | G 0.847 | G 0.837 |
| payer_5y | G 0.156 | G 0.338 | G 0.542 | G 0.717 | G 0.442 | G 0.368 |
| payer_10y | G 0.081 | G 0.182 | G 0.615 | G 0.548 | G 0.775 | G 0.695 |

## Scores

Score = amber + 2 x red over the (subject, horizon) cells; lower is better.

| Variant | Green | Amber | Red | Score | Score (zero yields) | Score (payers) |
|---|---:|---:|---:|---:|---:|---:|
| rn_drift | 8 | 16 | 6 | 28 | 19 | 9 |
| no_drift | 27 | 2 | 1 | 4 | 4 | 0 |

## Observations per horizon

`n_all` = forecast dates with a horizon date inside the data; `stride` k = ceil(horizon / spacing); `n` = non-overlapping observations used by the tests (index = 0 mod k); expected exceedances = n / 100.

| Horizon | Days | n_all | stride | n | Expected 1% exceedances |
|---|---:|---:|---:|---:|---:|
| 1w | 7 | 442 | 1 | 442 | 4.42 |
| 2w | 14 | 442 | 1 | 442 | 4.42 |
| 1m | 30 | 441 | 2 | 221 | 2.21 |
| 3m | 91 | 439 | 4 | 110 | 1.10 |
| 6m | 182 | 436 | 7 | 63 | 0.63 |
| 1y | 365 | 429 | 14 | 31 | 0.31 |

## Exceedances of the 1% / 99% quantiles

Cell: lower count / upper count, i.e. PITs below 0.01 (realised below the forecast 1% quantile) and above 0.99, in the non-overlapping subsample. `*` marks an exact two-sided binomial p < 0.05 against Binomial(n, 0.01).

### risk-neutral drift (RnDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 14* / 5 | 12* / 9* | 7* / 2 | 7* / 2 | 4* / 1 | 4* / 2* |
| zero_5y | 10* / 7 | 9* / 3 | 7* / 2 | 4* / 0 | 3* / 1 | 1 / 1 |
| zero_10y | 8 / 8 | 6 / 4 | 2 / 0 | 3 / 0 | 2 / 1 | 2* / 1 |
| payer_5y | 12* / 9* | 11* / 4 | 6* / 2 | 4* / 1 | 4* / 1 | 2* / 1 |
| payer_10y | 7 / 8 | 5 / 5 | 3 / 0 | 3 / 0 | 2 / 1 | 2* / 1 |

### no drift (NoDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 14* / 7 | 9* / 9* | 7* / 3 | 5* / 2 | 4* / 3* | 3* / 2* |
| zero_5y | 8 / 7 | 8 / 4 | 4 / 2 | 3 / 1 | 3* / 2 | 1 / 2* |
| zero_10y | 7 / 8 | 5 / 5 | 2 / 1 | 3 / 1 | 2 / 2 | 1 / 1 |
| payer_5y | 12* / 8 | 11* / 5 | 4 / 2 | 4* / 1 | 3* / 2 | 1 / 2* |
| payer_10y | 7 / 9* | 5 / 5 | 2 / 1 | 3 / 0 | 1 / 2 | 1 / 1 |

## Saturated swap PITs

Number of the non-overlapping observations whose realised swap MtM lies outside all Monte Carlo draws (the PIT is then 0.5 / (N + 1) or 1 - 0.5 / (N + 1), N = n_paths, not exactly 0 or 1). Cell: saturated / n. Zero-yield PITs are exact normal cdfs and have no draws.

### risk-neutral drift (RnDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| payer_5y | 3 / 442 | 1 / 442 | 2 / 221 | 2 / 110 | 1 / 63 | 1 / 31 |
| payer_10y | 3 / 442 | 4 / 442 | 0 / 221 | 1 / 110 | 0 / 63 | 0 / 31 |

Total: 18 of 2618 swap observations saturated.

### no drift (NoDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| payer_5y | 3 / 442 | 2 / 442 | 2 / 221 | 1 / 110 | 1 / 63 | 1 / 31 |
| payer_10y | 3 / 442 | 4 / 442 | 0 / 221 | 1 / 110 | 0 / 63 | 0 / 31 |

Total: 18 of 2618 swap observations saturated.

## KS and Cramer-von Mises p-values

Cell: KS p / CvM p (same subsample).

### risk-neutral drift (RnDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 0.003 / 0.007 | 0.015 / 0.011 | 0.001 / 0.007 | 0.022 / 0.010 | 0.099 / 0.047 | 0.016 / 0.012 |
| zero_5y | 0.009 / 0.025 | 0.070 / 0.084 | 0.045 / 0.040 | 0.062 / 0.026 | 0.186 / 0.095 | 0.082 / 0.036 |
| zero_10y | 0.026 / 0.015 | 0.053 / 0.033 | 0.057 / 0.083 | 0.060 / 0.037 | 0.308 / 0.157 | 0.149 / 0.100 |
| payer_5y | 0.020 / 0.036 | 0.181 / 0.172 | 0.017 / 0.048 | 0.042 / 0.021 | 0.242 / 0.101 | 0.033 / 0.024 |
| payer_10y | 0.020 / 0.014 | 0.072 / 0.040 | 0.027 / 0.064 | 0.049 / 0.027 | 0.215 / 0.133 | 0.128 / 0.066 |

### no drift (NoDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 0.039 / 0.021 | 0.001 / 0.014 | 0.195 / 0.143 | 0.486 / 0.449 | 0.762 / 0.798 | 0.370 / 0.541 |
| zero_5y | 0.077 / 0.177 | 0.234 / 0.250 | 0.580 / 0.456 | 0.953 / 0.898 | 0.833 / 0.813 | 0.792 / 0.821 |
| zero_10y | 0.113 / 0.084 | 0.259 / 0.170 | 0.178 / 0.550 | 0.476 / 0.483 | 0.958 / 0.939 | 0.976 / 0.958 |
| payer_5y | 0.179 / 0.219 | 0.447 / 0.427 | 0.318 / 0.463 | 0.900 / 0.841 | 0.879 / 0.718 | 0.611 / 0.834 |
| payer_10y | 0.122 / 0.081 | 0.414 / 0.211 | 0.300 / 0.475 | 0.514 / 0.458 | 0.917 / 0.901 | 0.843 / 0.862 |

## PIT shape

Mean PIT (0.5 if unbiased: below 0.5 means the realised values fell below the forecast median, i.e. the forecast sat too high) and 12 x variance of the PIT (1 if uniform: above 1 means a U shape, a forecast that is too narrow; below 1 a hump, a forecast that is too wide). Non-overlapping subsample. Cell: mean / 12 var.

### risk-neutral drift (RnDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 0.48 / 0.86 | 0.48 / 0.85 | 0.46 / 0.85 | 0.42 / 0.93 | 0.43 / 1.15 | 0.38 / 1.31 |
| zero_5y | 0.47 / 0.91 | 0.48 / 0.92 | 0.46 / 0.93 | 0.43 / 0.98 | 0.43 / 1.04 | 0.39 / 1.09 |
| zero_10y | 0.47 / 0.92 | 0.48 / 0.90 | 0.47 / 0.99 | 0.44 / 1.00 | 0.44 / 1.05 | 0.41 / 0.95 |
| payer_5y | 0.47 / 0.92 | 0.49 / 0.95 | 0.46 / 0.96 | 0.43 / 0.99 | 0.43 / 1.07 | 0.38 / 1.18 |
| payer_10y | 0.47 / 0.92 | 0.48 / 0.91 | 0.46 / 1.00 | 0.44 / 0.99 | 0.44 / 1.04 | 0.40 / 1.00 |

### no drift (NoDrift)

| Subject | 1w | 2w | 1m | 3m | 6m | 1y |
|---|---:|---:|---:|---:|---:|---:|
| zero_2y | 0.50 / 0.86 | 0.52 / 0.84 | 0.51 / 0.87 | 0.50 / 1.00 | 0.51 / 1.10 | 0.48 / 1.19 |
| zero_5y | 0.49 / 0.91 | 0.50 / 0.91 | 0.49 / 0.94 | 0.49 / 1.00 | 0.50 / 1.03 | 0.48 / 1.11 |
| zero_10y | 0.48 / 0.92 | 0.49 / 0.90 | 0.49 / 0.99 | 0.48 / 1.00 | 0.49 / 1.05 | 0.47 / 0.97 |
| payer_5y | 0.49 / 0.92 | 0.50 / 0.94 | 0.49 / 0.96 | 0.48 / 1.01 | 0.50 / 1.03 | 0.48 / 1.15 |
| payer_10y | 0.48 / 0.92 | 0.49 / 0.91 | 0.49 / 0.99 | 0.47 / 1.00 | 0.49 / 1.05 | 0.47 / 1.00 |

## Forecast dates with extreme PITs

Forecast dates with a PIT below 0.01 (L) or above 0.99 (H) in any subject and horizon, all forecast dates (not only the non-overlapping subsample). The number after L / H counts the (subject, horizon) combinations hit on that date. A shock is seen from every forecast date within its horizon, so one event appears on several dates.

### risk-neutral drift (RnDrift)

| Year | Dates | L | H | Forecast dates (MM-DD) |
|---|---:|---:|---:|---|
| 1993 | 4 | 2 | 9 | 02-01 L2, 10-12 H3, 11-08 H5, 12-06 H1 |
| 1994 | 7 | 10 | 29 | 01-03 L2H6, 01-31 H10, 02-28 H3, 03-28 H5, 04-25 H5, 11-07 L1, 12-05 L7 |
| 1995 | 3 | 23 | 0 | 01-03 L11, 01-30 L3, 05-22 L9 |
| 1996 | 1 | 0 | 1 | 02-26 H1 |
| 1997 | 1 | 3 | 0 | 12-29 L3 |
| 1998 | 6 | 8 | 7 | 04-20 L2, 07-13 L3, 08-10 L1, 09-08 L2, 10-05 H6, 11-02 H1 |
| 1999 | 1 | 0 | 4 | 02-22 H4 |
| 2000 | 12 | 26 | 1 | 02-22 L1, 03-20 L1, 04-17 H1, 05-15 L1, 06-12 L1, 07-10 L3, 08-07 L2, 09-05 L2, 10-02 L6, 10-30 L4, 11-27 L4, 12-26 L1 |
| 2001 | 8 | 24 | 0 | 02-20 L1, 04-16 L2, 05-14 L1, 07-09 L1, 08-06 L2, 09-04 L11, 11-26 L4, 12-24 L2 |
| 2002 | 7 | 52 | 0 | 01-22 L1, 02-19 L1, 03-18 L8, 04-15 L6, 05-13 L12, 06-10 L12, 07-08 L12 |
| 2003 | 2 | 5 | 2 | 07-07 H2, 09-02 L5 |
| 2007 | 13 | 76 | 0 | 01-16 L1, 02-12 L3, 03-12 L2, 04-09 L3, 05-07 L1, 06-04 L6, 07-02 L6, 07-30 L6, 08-27 L10, 09-24 L5, 10-22 L11, 11-19 L7, 12-17 L15 |
| 2008 | 10 | 55 | 4 | 01-14 L8, 02-11 H2, 03-10 H1, 06-02 L5H1, 06-30 L5, 07-28 L6, 09-22 L10, 10-20 L6, 11-17 L12, 12-15 L3 |
| 2009 | 2 | 3 | 2 | 02-09 L3, 06-01 H2 |
| 2011 | 1 | 3 | 0 | 07-25 L3 |
| 2014 | 1 | 3 | 0 | 09-15 L3 |
| 2015 | 4 | 4 | 12 | 01-05 L3, 02-02 H10, 04-27 H2, 08-17 L1 |
| 2016 | 4 | 7 | 11 | 01-04 L3, 02-01 L2, 03-28 L2, 11-07 H11 |
| 2018 | 4 | 16 | 0 | 05-21 L5, 10-09 L5, 11-05 L2, 12-03 L4 |
| 2019 | 11 | 76 | 7 | 02-25 L5, 03-25 L5, 04-22 L6, 05-20 L18, 06-17 L3, 07-15 L7, 09-09 L3H4, 10-07 L1H3, 11-04 L6, 12-02 L11, 12-30 L11 |
| 2020 | 2 | 28 | 0 | 01-27 L10, 02-24 L18 |
| 2021 | 11 | 0 | 60 | 03-22 H1, 04-19 H2, 05-17 H2, 06-14 H4, 07-12 H3, 08-09 H3, 09-07 H4, 10-04 H8, 11-01 H10, 11-29 H9, 12-27 H14 |
| 2022 | 9 | 8 | 40 | 01-24 H11, 02-22 L3H10, 03-21 H4, 04-18 H1, 05-16 H2, 06-13 L5, 07-11 H2, 08-08 H5, 09-06 H5 |
| 2023 | 2 | 3 | 3 | 02-21 L3, 05-15 H3 |

### no drift (NoDrift)

| Year | Dates | L | H | Forecast dates (MM-DD) |
|---|---:|---:|---:|---|
| 1993 | 5 | 0 | 31 | 08-16 H1, 09-13 H5, 10-12 H10, 11-08 H10, 12-06 H5 |
| 1994 | 7 | 5 | 51 | 01-03 L1H12, 01-31 H20, 02-28 H8, 03-28 H5, 04-25 H5, 09-12 H1, 12-05 L4 |
| 1995 | 2 | 14 | 0 | 01-03 L6, 05-22 L8 |
| 1996 | 1 | 0 | 1 | 02-26 H1 |
| 1997 | 1 | 3 | 0 | 12-29 L3 |
| 1998 | 5 | 4 | 7 | 04-20 L1, 07-13 L2, 09-08 L1, 10-05 H6, 11-02 H1 |
| 1999 | 1 | 0 | 4 | 02-22 H4 |
| 2000 | 11 | 27 | 2 | 03-20 L1, 04-17 H2, 05-15 L1, 06-12 L1, 07-10 L3, 08-07 L2, 09-05 L2, 10-02 L6, 10-30 L4, 11-27 L6, 12-26 L1 |
| 2001 | 7 | 17 | 0 | 02-20 L1, 04-16 L2, 05-14 L1, 07-09 L1, 08-06 L1, 09-04 L8, 11-26 L3 |
| 2002 | 6 | 16 | 2 | 02-19 H1, 03-18 L2, 05-13 L3, 06-10 L3, 07-08 L8, 09-30 H1 |
| 2003 | 3 | 3 | 4 | 06-09 H1, 07-07 H3, 09-02 L3 |
| 2004 | 1 | 0 | 1 | 03-15 H1 |
| 2007 | 13 | 70 | 0 | 01-16 L1, 02-12 L3, 03-12 L2, 04-09 L3, 05-07 L1, 06-04 L6, 07-02 L6, 07-30 L5, 08-27 L10, 09-24 L4, 10-22 L11, 11-19 L7, 12-17 L11 |
| 2008 | 10 | 38 | 7 | 01-14 L5, 02-11 H2, 03-10 H3, 06-02 H2, 06-30 L5, 07-28 L3, 09-22 L8, 10-20 L3, 11-17 L12, 12-15 L2 |
| 2009 | 2 | 3 | 2 | 02-09 L3, 06-01 H2 |
| 2011 | 1 | 2 | 0 | 07-25 L2 |
| 2014 | 1 | 3 | 0 | 09-15 L3 |
| 2015 | 4 | 3 | 13 | 01-05 L2, 02-02 H10, 04-27 H3, 08-17 L1 |
| 2016 | 3 | 3 | 12 | 01-04 L1, 02-01 L2, 11-07 H12 |
| 2017 | 1 | 0 | 1 | 09-11 H1 |
| 2018 | 3 | 14 | 0 | 05-21 L5, 10-09 L5, 12-03 L4 |
| 2019 | 12 | 77 | 6 | 02-25 L6, 03-25 L5, 04-22 L6, 05-20 L18, 06-17 L3, 07-15 L7, 08-12 L1, 09-09 L3H3, 10-07 L1H3, 11-04 L6, 12-02 L10, 12-30 L11 |
| 2020 | 3 | 26 | 1 | 01-27 L8, 02-24 L18, 12-28 H1 |
| 2021 | 12 | 0 | 72 | 02-22 H1, 03-22 H2, 04-19 H3, 05-17 H3, 06-14 H5, 07-12 H3, 08-09 H4, 09-07 H7, 10-04 H8, 11-01 H11, 11-29 H10, 12-27 H15 |
| 2022 | 9 | 7 | 55 | 01-24 H14, 02-22 L3H13, 03-21 H11, 04-18 H3, 05-16 H3, 06-13 L4, 07-11 H2, 08-08 H5, 09-06 H4 |
| 2023 | 2 | 3 | 1 | 02-21 L3, 05-15 H1 |
| 2026 | 1 | 0 | 1 | 08-31 H1 |

## Fit status

Point-in-time fit of (a, b, sigma, eta, rho) at every forecast date. `converged` = the LM gradient test holds, `stalled` = no further cost reduction although the gradient test fails, `max_iter` = iteration limit; rmse = rms of the covariance residuals on the correlation scale. Edge columns count the fits with rho < -0.99, with sigma or eta >= 0.199 (the box is vol <= 0.2, |rho| <= 0.999), and with a >= 4.95 (the box is a <= 5; a is the faster factor).

| Status | Fits | Median rmse | Max rmse | rho < -0.99 | vol >= 0.199 | a >= 4.95 |
|---|---:|---:|---:|---:|---:|---:|
| max_iter | 171 | 0.0183 | 0.0383 | 171 | 139 | 0 |
| converged | 240 | 0.0223 | 0.0622 | 175 | 13 | 0 |
| stalled | 31 | 0.0219 | 0.0289 | 31 | 25 | 0 |

All fits: rho < -0.99 377, vol >= 0.199 177, a >= 4.95 0 of 442.

Fits that did not converge, by year: 1993: 13, 1994: 13, 1995: 13, 1996: 14, 1997: 3, 1999: 2, 2000: 1, 2001: 13, 2002: 13, 2003: 11, 2004: 1, 2005: 1, 2006: 2, 2007: 7, 2008: 13, 2009: 11, 2010: 3, 2011: 9, 2019: 2, 2020: 2, 2021: 1, 2022: 4, 2023: 13, 2024: 13, 2025: 13, 2026: 11.

Failed fits (date skipped): 0 of 442.

## Method

- Forecast dates every 28 days from the first date in the run line (snapped to the next trading day); horizons 7, 14, 30, 91, 182, 365 days. At each date (a, b, sigma, eta, rho) are fitted to the daily changes of the 2, 3, 5, 7, 10y zero yields of the previous 3 years only (point in time); sigma and eta are real-world (P) vols. The multi-start of the historical fit has eight starts (4 built in, 4 extra: three moderate ones and one in the high-vol basin) so that fits do not end in a worse local minimum (for example on the a = 5 bound).
- Variants: `rn_drift` forecasts with the G2++ zero-coupon formula with phi fitted to the forecast-date curve; `no_drift` keeps the forecast-date curve shape and moves only the Gaussian state (martingale in yields).
- Subjects: 2y, 5y, 10y zero yields (exact bivariate-normal forecast, no Monte Carlo noise) and the MtM of 5y and 10y annual-pay ATM payer swaps struck at par on the forecast-date curve (2,000 simulated states per forecast date, seeded). Receiver PIT = 1 - payer PIT, so receivers are not reported.
- PIT u = forecast cdf at the realised value, uniform if the model is right; for the swaps (Monte Carlo) u = (less + equal / 2 + 1 / 2) / (N + 1), the mid-rank with the realised value counted as one more draw, so it never equals exactly 0 or 1. Overlapping windows are autocorrelated, so every statistic uses the non-overlapping subsample (every k-th forecast date, k = ceil(horizon / 28 days)); the PIT file keeps all dates with an `in_test` flag.
- Statistics (`include/ccr/backtest/stats.hpp`): Kolmogorov-Smirnov with the asymptotic Kolmogorov law and Stephens' finite-n modification; Anderson-Darling p-value from Marsaglia & Marsaglia (2004) `adinf` plus their finite-n correction `errfix`; Cramer-von Mises from Stephens' modified statistic (D'Agostino & Stephens 1986) against the Smirnov / Anderson-Darling series; exceedances of u < 0.01 and u > 0.99 against Binomial(n, 0.01) with an exact two-sided p-value.
- The traffic light uses the Anderson-Darling p-value only; the 60 cells are not independent (the horizons share data and overlap), so a few amber cells are expected even from a correct model.
