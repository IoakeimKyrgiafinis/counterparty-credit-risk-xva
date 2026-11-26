#!/usr/bin/env python3
"""Proxy CDS par-spread curves from FRED / ICE BofA option-adjusted spreads (OAS).

Downloads  https://fred.stlouisfed.org/graph/fredgraph.csv?id=<ID>  into data/fred/<ID>.csv
(cached for 12 h, --refresh forces a download). FRED CSV layout: two columns, header
`observation_date,<ID>` (older exports: `DATE,<ID>`), ISO dates ascending, value in PERCENT
(1.16 = 116 bp), missing observations written as "." or an empty cell. Only about the last
three years of history are available for these ICE series.

Series
  rating   AAA BAMLC0A1CAAA, AA BAMLC0A2CAA, A BAMLC0A3CA, BBB BAMLC0A4CBBB, BB BAMLH0A1HYBB
  all IG   BAMLC0A0CM
  maturity buckets (OAS of the ICE US Corporate Index by remaining maturity)
           1-3y BAMLC1A0C13Y, 3-5y BAMLC2A0C35Y, 5-7y BAMLC3A0C57Y, 7-10y BAMLC4A0C710Y,
           10-15y BAMLC7A0C1015Y, 15y+ BAMLC8A0C15PY

Proxy ("rating x tenor", the standard proxy method)
    s_R(T) = OAS_R x OAS_bucket(T) / OAS_allIG
OAS_bucket(T) is linear interpolation of the bucket OAS between the bucket midpoints
{2, 4, 6, 8.5, 12.5, 20} years, flat outside [2, 20]. The date used is the latest date on which
ALL 12 series have a value (override with --date, which then must have all of them).
Output tenors {0.5, 1, 2, 3, 5, 7, 10} years; counterparty = BBB, own = A.
Output: data/derived/cds_proxy_spreads_<date>.csv with header `name,tenor_years,par_spread_bp`
(the Phase 5 CDS fixture format).

CAVEATS. OAS is a BOND spread over the Treasury/swap curve, not a CDS spread: bond-CDS basis,
liquidity and funding effects mean a CDS curve of the same name can differ by tens of bp (the
basis changes sign over the cycle). The proxy also has no name-specific information and the
bucket interpolation is crude at the short end. Use for illustrative XVA numbers only.

LICENCE. ICE data, personal use only: neither the raw nor the derived numbers may be written
anywhere outside the gitignored data/ folder; this script prints no spread values.
"""
from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccr_download as dl  # noqa: E402

FRED_URL = "https://fred.stlouisfed.org/graph/fredgraph.csv?id={id}"
FRED_DIR = dl.DATA_DIR / "fred"
DERIVED_DIR = dl.DATA_DIR / "derived"
CACHE_HOURS = 12.0

RATING_IDS = {"AAA": "BAMLC0A1CAAA", "AA": "BAMLC0A2CAA", "A": "BAMLC0A3CA", "BBB": "BAMLC0A4CBBB", "BB": "BAMLH0A1HYBB"}
ALL_IG_ID = "BAMLC0A0CM"
# (bucket label, series id, midpoint in years), shortest first
BUCKETS = [
    ("1-3y", "BAMLC1A0C13Y", 2.0),
    ("3-5y", "BAMLC2A0C35Y", 4.0),
    ("5-7y", "BAMLC3A0C57Y", 6.0),
    ("7-10y", "BAMLC4A0C710Y", 8.5),
    ("10-15y", "BAMLC7A0C1015Y", 12.5),
    ("15y+", "BAMLC8A0C15PY", 20.0),
]
OUTPUT_TENORS = (0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0)
OUTPUT_NAMES = (("counterparty", "BBB"), ("own", "A"))


def all_series_ids() -> list[str]:
    return list(RATING_IDS.values()) + [ALL_IG_ID] + [b[1] for b in BUCKETS]


# ---- parsing ---------------------------------------------------------------------------------

def parse_fred_csv(text: str) -> dict[str, float]:
    """FRED two-column CSV -> {iso date: value}. Missing ('.' / empty) observations are dropped."""
    rows = list(csv.reader(io.StringIO(text)))
    if not rows:
        raise ValueError("Empty FRED CSV")
    header = [h.strip().lower() for h in rows[0]]
    if len(header) < 2 or header[0] not in ("date", "observation_date"):
        raise ValueError(f"Unexpected FRED CSV header: {rows[0]}")
    out: dict[str, float] = {}
    for n, row in enumerate(rows[1:], start=2):
        if not row or not "".join(row).strip():
            continue
        if len(row) < 2:
            raise ValueError(f"FRED CSV line {n}: expected 2 columns, got {row}")
        d, v = row[0].strip(), row[1].strip()
        if v in (".", ""):
            continue
        try:
            out[d] = float(v)
        except ValueError as e:
            raise ValueError(f"FRED CSV line {n}: not a number: '{v}'") from e
    return out


def common_date(series: dict[str, dict[str, float]], date: str | None = None) -> str:
    """Latest date with a value in every series (or `date` if given and complete)."""
    if date is not None:
        missing = [sid for sid, s in series.items() if date not in s]
        if missing:
            raise ValueError(f"No value on {date} for series: {', '.join(missing)}")
        return date
    common = set.intersection(*(set(s) for s in series.values()))
    if not common:
        raise ValueError("No date on which all series have a value")
    return max(common)


# ---- proxy -----------------------------------------------------------------------------------

def interp_bucket(maturity: float, bucket_oas: list[float], midpoints: list[float]) -> float:
    """Linear interpolation of bucket OAS in maturity between midpoints, flat outside."""
    if maturity <= midpoints[0]:
        return bucket_oas[0]
    if maturity >= midpoints[-1]:
        return bucket_oas[-1]
    for i in range(1, len(midpoints)):
        if maturity <= midpoints[i]:
            w = (maturity - midpoints[i - 1]) / (midpoints[i] - midpoints[i - 1])
            return (1 - w) * bucket_oas[i - 1] + w * bucket_oas[i]
    raise AssertionError("unreachable")


def proxy_spread(oas_rating: float, bucket_oas: list[float], oas_all_ig: float, tenor: float,
                 midpoints: list[float] | None = None) -> float:
    """s_R(T) = OAS_R * OAS_bucket(T) / OAS_allIG, in the units of oas_rating."""
    if oas_all_ig <= 0 or oas_rating <= 0 or any(b <= 0 for b in bucket_oas):
        raise ValueError("OAS values must be positive")
    mids = midpoints if midpoints is not None else [b[2] for b in BUCKETS]
    return oas_rating * interp_bucket(tenor, bucket_oas, mids) / oas_all_ig


def build_rows(series: dict[str, dict[str, float]], date: str) -> list[tuple[str, float, float]]:
    """(name, tenor_years, par_spread_bp) rows for counterparty and own on `date`. OAS is in percent."""
    bucket_oas = [series[b[1]][date] for b in BUCKETS]
    all_ig = series[ALL_IG_ID][date]
    rows = []
    for name, rating in OUTPUT_NAMES:
        oas_r = series[RATING_IDS[rating]][date]
        for T in OUTPUT_TENORS:
            rows.append((name, T, 100.0 * proxy_spread(oas_r, bucket_oas, all_ig, T)))
    return rows


def write_rows(rows, path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["name", "tenor_years", "par_spread_bp"])
        for name, T, bp in rows:
            w.writerow([name, f"{T:g}", f"{bp:.4f}"])


# ---- CLI -------------------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--date", help="YYYY-MM-DD; default: latest date where all series have a value")
    ap.add_argument("--refresh", action="store_true", help="re-download even if cached")
    args = ap.parse_args(argv)

    series: dict[str, dict[str, float]] = {}
    for sid in all_series_ids():
        path, got = dl.fetch_to_file(FRED_URL.format(id=sid), FRED_DIR / f"{sid}.csv",
                                     max_age_hours=CACHE_HOURS, force=args.refresh)
        series[sid] = parse_fred_csv(path.read_text())
        if not series[sid]:
            raise SystemExit(f"{sid}: no data in {path}")
        print(f"{sid}: {'downloaded' if got else 'cached'}, {len(series[sid])} observations")

    date = common_date(series, args.date)
    out = DERIVED_DIR / f"cds_proxy_spreads_{date}.csv"
    write_rows(build_rows(series, date), out)
    print(f"date used: {date} (latest with all {len(series)} series available)")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
