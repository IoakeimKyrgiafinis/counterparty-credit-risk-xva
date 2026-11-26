#!/usr/bin/env python3
"""Download Eris Futures USD SOFR end-of-day discount factors and sanity-check them.

Source: https://files.erisfutures.com/ftp/ (a plain HTML directory listing, public, no login).
  Eris_<yyyymmdd>_EOD_DiscountFactors_SOFR.csv   one file per business day, rolling history
  Eris_Latest_EOD_DiscountFactors_SOFR.csv        copy of the most recent EOD file
Files are cached in data/eris/ (gitignored) under the dated name. The "Latest" file carries its
date only inside, so it is saved under the dated name once its valuation date is known.

Real layout (inspected on Eris_20261120_EOD_DiscountFactors_SOFR.csv, 18,362 lines, ~1.2 MB):
  header : Date,DiscountFactor,SpotRate (Actual360 Continuous),ForwardRate,ValueDate,MaturityDate
  rows   : one per CALENDAR day (weekends included) from the valuation date out to ~50 years
  Date           MM/DD/YYYY (zero padded). The first row's Date IS the valuation date (the file
                 date) and has DiscountFactor 1.0 (t = 0).
  DiscountFactor P(0, Date), 17 digits, strictly decreasing.
  SpotRate       continuously compounded, ACT/360 (so P = exp(-spot * days / 360)).
  ForwardRate, ValueDate, MaturityDate: only filled on business days (empty on weekends).
  No comment lines, LF line endings, no quoting.
Parsing is done only by the C++ loader ccr::market::load_eris_discount_factors, reached through
the `_ccr` Python binding (times = ACT/365F years from the valuation date, t = 0 row dropped).

Usage
  python python/eris_curve.py                          latest available business day
  python python/eris_curve.py --date 2026-11-20        one date
  python python/eris_curve.py --start 2026-11-16 --end 2026-11-20    every weekday in the range
                                                       (a missing file, e.g. a holiday, is skipped)
  python python/eris_curve.py --no-sanity              download only
Sanity checks printed per file: DFs strictly decreasing, zero-rate range (continuous, t >= 1m),
and the annual-fixed SOFR par swap rates S(T) = (1 - P(T)) / sum_{i=1..T} P(i) for 1/2/5/10/30y.
"""
from __future__ import annotations

import argparse
import datetime as dt
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccr_download as dl  # noqa: E402

BASE_URL = "https://files.erisfutures.com/ftp/"
LATEST_NAME = "Eris_Latest_EOD_DiscountFactors_SOFR.csv"
ERIS_DIR = dl.DATA_DIR / "eris"
PAR_TENORS = (1, 2, 5, 10, 30)


def dated_name(d: dt.date) -> str:
    return f"Eris_{d:%Y%m%d}_EOD_DiscountFactors_SOFR.csv"


def dated_url(d: dt.date) -> str:
    return BASE_URL + dated_name(d)


def weekdays(start: dt.date, end: dt.date):
    """Mon-Fri dates in [start, end] (holidays are discovered by a 404, not by a calendar)."""
    d = start
    while d <= end:
        if d.weekday() < 5:
            yield d
        d += dt.timedelta(days=1)


def download_date(d: dt.date):
    """Download one dated file into data/eris/. Returns (path, downloaded) or None on 404."""
    try:
        return dl.fetch_to_file(dated_url(d), ERIS_DIR / dated_name(d))
    except dl.NotFound:
        return None


def download_latest():
    """Download the 'Latest' file and store it under its dated name. Returns (path, downloaded)."""
    ccr = dl.import_ccr()
    tmp = ERIS_DIR / LATEST_NAME
    dl.fetch_to_file(BASE_URL + LATEST_NAME, tmp, force=True)
    val_date = dt.date.fromisoformat(ccr.load_eris_discount_factors(str(tmp))["valuation_date"])
    dest = ERIS_DIR / dated_name(val_date)
    if dest.exists():
        tmp.unlink()
        return dest, False
    tmp.replace(dest)
    return dest, True


def par_rate(curve, maturity_years: int) -> float:
    """Annual-fixed par swap rate off the discount curve (t in ACT/365F years)."""
    annuity = sum(curve.df(float(i)) for i in range(1, maturity_years + 1))
    return (1.0 - curve.df(float(maturity_years))) / annuity


def sanity(path) -> dict:
    """Run and print the spec sanity checks for one file; returns the numbers for tests/callers."""
    ccr = dl.import_ccr()
    e = ccr.load_eris_discount_factors(str(path))
    times, dfs, curve = e["times"], e["dfs"], e["curve"]
    decreasing = all(a > b for a, b in zip(dfs, dfs[1:])) and dfs[0] < 1.0
    zeros = [-math.log(p) / t for t, p in zip(times, dfs) if t >= 1.0 / 12.0]
    z_min, z_max = min(zeros), max(zeros)
    plausible = -0.01 < z_min and z_max < 0.15
    horizon = times[-1]
    par = {T: par_rate(curve, T) for T in PAR_TENORS if T <= horizon}
    print(f"{Path(path).name}: valuation date {e['valuation_date']}, {len(dfs)} points, horizon {horizon:.2f}y")
    print(f"  DFs strictly decreasing: {'OK' if decreasing else 'FAIL'}")
    print(f"  zero rates (cont., t>=1m): min {z_min * 100:.3f}%  max {z_max * 100:.3f}%  "
          f"{'OK' if plausible else 'IMPLAUSIBLE'}")
    print("  annual-fixed par swap rates: " + "  ".join(f"{T}y {par[T] * 100:.4f}%" for T in par))
    return {"valuation_date": e["valuation_date"], "decreasing": decreasing, "z_min": z_min, "z_max": z_max,
            "par": par, "plausible": plausible}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--date", type=dt.date.fromisoformat, help="YYYY-MM-DD")
    ap.add_argument("--start", type=dt.date.fromisoformat, help="YYYY-MM-DD (with --end)")
    ap.add_argument("--end", type=dt.date.fromisoformat, help="YYYY-MM-DD (with --start)")
    ap.add_argument("--no-sanity", action="store_true", help="download only")
    args = ap.parse_args(argv)
    if (args.start is None) != (args.end is None):
        ap.error("--start and --end go together")
    if args.date and args.start:
        ap.error("use either --date or --start/--end")

    paths = []
    if args.date or args.start:
        days = [args.date] if args.date else list(weekdays(args.start, args.end))
        for d in days:
            r = download_date(d)
            if r is None:
                print(f"{d}: no Eris file (holiday or not yet published)")
                continue
            print(f"{d}: {'downloaded' if r[1] else 'cached'} {r[0]}")
            paths.append(r[0])
    else:
        path, got = download_latest()
        print(f"latest: {'downloaded' if got else 'cached'} {path}")
        paths.append(path)

    if not paths:
        print("No files available.", file=sys.stderr)
        return 1
    if not args.no_sanity:
        for p in paths:
            sanity(p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
