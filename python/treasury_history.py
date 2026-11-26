#!/usr/bin/env python3
"""Download the US Treasury Daily Par Yield Curve history and merge it into one CSV.

Source (public, no login): one CSV per calendar year from home.treasury.gov
  https://home.treasury.gov/resource-center/data-chart-center/interest-rates/daily-treasury-rates.csv/<YYYY>/all
      ?type=daily_treasury_yield_curve&field_tdr_date_value=<YYYY>&page&_format=csv
Per-year files go to data/treasury/treasury_par_<YYYY>.csv. Years already on disk are skipped,
except the current year, which is always refreshed. Default years 1990..current year.

Real layout (inspected on the 1990, 2024 and 2026 files)
  header  Date,"1 Mo","2 Mo","3 Mo","4 Mo","6 Mo","1 Yr","2 Yr","3 Yr","5 Yr","7 Yr","10 Yr","20 Yr","30 Yr"
          Columns vary by year: 1990 has only 3 Mo, 6 Mo, 1 Yr, 2 Yr, 3 Yr, 5 Yr, 7 Yr, 10 Yr, 30 Yr;
          2022+ add "1.5 Month" (not part of the merged output, ignored); 20 Yr is absent 1987-1993.
  Date    MM/DD/YYYY, rows in DESCENDING date order.
  values  par yields in PERCENT (4.40 = 4.40%), two decimals; empty cell = no quote that day.

Merged output data/treasury_par.csv
  columns date,1M,2M,3M,4M,6M,1Y,2Y,3Y,5Y,7Y,10Y,20Y,30Y ; date ISO YYYY-MM-DD ascending;
  values are copied as printed by Treasury (percent); an empty cell is a missing tenor.

Usage
  python python/treasury_history.py                  1990..current year
  python python/treasury_history.py --start-year 2020 --end-year 2024
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import io
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccr_download as dl  # noqa: E402

URL = ("https://home.treasury.gov/resource-center/data-chart-center/interest-rates/"
       "daily-treasury-rates.csv/{year}/all?type=daily_treasury_yield_curve&field_tdr_date_value={year}&page&_format=csv")
TREASURY_DIR = dl.DATA_DIR / "treasury"
MERGED_PATH = dl.DATA_DIR / "treasury_par.csv"
OUT_COLUMNS = ["1M", "2M", "3M", "4M", "6M", "1Y", "2Y", "3Y", "5Y", "7Y", "10Y", "20Y", "30Y"]

_HEADER_RE = re.compile(r"^(\d+)\s*(mo|month|months|yr|year|years)$", re.IGNORECASE)


def normalise_header(name: str) -> str | None:
    """'1 Mo' -> '1M', '10 Yr' -> '10Y'; None for columns outside OUT_COLUMNS (e.g. '1.5 Month')."""
    m = _HEADER_RE.match(name.strip())
    if not m:
        return None
    col = m.group(1) + ("M" if m.group(2).lower().startswith("mo") else "Y")
    return col if col in OUT_COLUMNS else None


def parse_treasury_csv(text: str) -> dict[str, dict[str, str]]:
    """One yearly Treasury CSV -> {iso date: {column: value text}}; missing cells are omitted."""
    rows = list(csv.reader(io.StringIO(text)))
    if not rows or not rows[0] or rows[0][0].strip().lower() != "date":
        raise ValueError(f"Unexpected Treasury CSV header: {rows[0] if rows else '(empty)'}")
    cols = [normalise_header(h) for h in rows[0][1:]]
    out: dict[str, dict[str, str]] = {}
    for n, row in enumerate(rows[1:], start=2):
        if not row or not "".join(row).strip():
            continue
        try:
            iso = dt.datetime.strptime(row[0].strip(), "%m/%d/%Y").date().isoformat()
        except ValueError as e:
            raise ValueError(f"Treasury CSV line {n}: bad date '{row[0]}'") from e
        vals: dict[str, str] = {}
        for col, cell in zip(cols, row[1:]):
            cell = cell.strip()
            if col is None or cell in ("", "N/A", "NA"):
                continue
            try:
                float(cell)
            except ValueError as e:
                raise ValueError(f"Treasury CSV line {n}: column {col}: not a number: '{cell}'") from e
            vals[col] = cell
        out[iso] = vals
    return out


def merge_years(per_year: list[dict[str, dict[str, str]]]) -> list[list[str]]:
    """Merge parsed yearly dicts (later list entries win on a duplicate date) into output rows,
    ISO dates ascending, header excluded."""
    merged: dict[str, dict[str, str]] = {}
    for year in per_year:
        merged.update(year)
    return [[d] + [merged[d].get(c, "") for c in OUT_COLUMNS] for d in sorted(merged)]


def write_merged(rows: list[list[str]], path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["date"] + OUT_COLUMNS)
        w.writerows(rows)


def year_path(year: int) -> Path:
    return TREASURY_DIR / f"treasury_par_{year}.csv"


def main(argv=None) -> int:
    this_year = dt.date.today().year
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--start-year", type=int, default=1990)
    ap.add_argument("--end-year", type=int, default=this_year)
    args = ap.parse_args(argv)
    if args.start_year > args.end_year:
        ap.error("--start-year must not exceed --end-year")

    parsed = []
    for year in range(args.start_year, args.end_year + 1):
        path, got = dl.fetch_to_file(URL.format(year=year), year_path(year), force=(year == this_year))
        parsed.append(parse_treasury_csv(path.read_text(encoding="utf-8-sig")))
        print(f"{year}: {'downloaded' if got else 'cached'}, {len(parsed[-1])} rows")
    rows = merge_years(parsed)
    write_merged(rows, MERGED_PATH)
    print(f"wrote {MERGED_PATH}: {len(rows)} rows, {rows[0][0]} .. {rows[-1][0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
