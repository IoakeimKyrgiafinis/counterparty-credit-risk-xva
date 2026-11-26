"""Markdown XVA report from the CSVs of ccr_xva_demo (standard library only).

    C:/msys64/ucrt64/bin/python.exe python/run_xva_report.py [DIR]

Reads DIR/xva_summary.csv and DIR/xva_cs01.csv (default DIR: results/, next to this script's parent) and writes
DIR/xva_report.md: the CVA / DVA / BCVA / BDVA / FCA / FBA table per netting set and in total (value +- Monte Carlo
standard error), the CS01 ladder per set and a short method note. Works on any directory holding the two files,
for example the output of ``ccr_xva_demo --cds <csv> --out-dir <dir>``.

CSV layout (see examples/xva_demo.cpp): '# key: value' comment lines, a header row, one row per row of data.
xva_summary.csv: netting_set, counterparty_curve, collateralised, then <m>,<m>_se for m in cva, dva, bcva, bdva, fca,
fba, total; the last row is the TOTAL over the netting sets. xva_cs01.csv: netting_set, counterparty_curve,
tenor_years, cva_cs01, bcva_cs01, bdva_cs01; tenor_years is a number or the word ``parallel``.
"""
import csv
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
MEASURES = ("cva", "dva", "bcva", "bdva", "fca", "fba", "total")
LABELS = {"cva": "CVA", "dva": "DVA", "bcva": "BCVA", "bdva": "BDVA", "fca": "FCA", "fba": "FBA", "total": "Total"}


def _read(path):
    """Return (meta, rows): '# key: value' lines as a dict, the remaining CSV as a list of dicts."""
    meta, lines = {}, []
    with open(path, encoding="utf-8", newline="") as f:
        for raw in f:
            line = raw.rstrip("\r\n")
            if line.startswith("#"):
                key, _, value = line[1:].partition(":")
                meta[key.strip()] = value.strip()
            elif line.strip():
                lines.append(line)
    if not lines:
        raise ValueError(f"{path}: no data rows")
    return meta, list(csv.DictReader(lines))


def _need(rows, columns, path):
    for c in columns:
        if c not in rows[0]:
            raise ValueError(f"{path}: missing column '{c}'")


def read_summary(path):
    meta, rows = _read(path)
    need = ["netting_set", "counterparty_curve", "collateralised"]
    for m in MEASURES:
        need += [m, m + "_se"]
    _need(rows, need, path)
    out = []
    for r in rows:
        row = {"netting_set": r["netting_set"], "curve": r["counterparty_curve"], "collateralised": r["collateralised"] == "1"}
        for m in MEASURES:
            row[m] = float(r[m])
            row[m + "_se"] = float(r[m + "_se"])
        out.append(row)
    return meta, out


def read_cs01(path):
    meta, rows = _read(path)
    _need(rows, ["netting_set", "counterparty_curve", "tenor_years", "cva_cs01", "bcva_cs01", "bdva_cs01"], path)
    out = []
    for r in rows:
        tenor = r["tenor_years"]
        out.append({"netting_set": r["netting_set"], "curve": r["counterparty_curve"],
                    "tenor": tenor if tenor == "parallel" else float(tenor),
                    "cva": float(r["cva_cs01"]), "bcva": float(r["bcva_cs01"]), "bdva": float(r["bdva_cs01"])})
    return meta, out


def money(v, se=None):
    """Thousands-separated amount; with se: 'value +- se'. NaN s.e. is shown as 'n/a'."""
    s = f"{v:,.0f}"
    if se is None:
        return s
    return f"{s} +- {se:,.0f}" if not math.isnan(se) else f"{s} +- n/a"


def build_report(summary_meta, summary, cs01):
    """Return the Markdown text."""
    lines = ["# XVA report", ""]
    keys = ("n_paths", "rng", "antithetic", "seed", "rule", "recovery", "funding_spread_bp", "include_fba", "cds_file")
    shown = [f"{k} = {summary_meta[k]}" for k in keys if k in summary_meta]
    if shown:
        lines += ["Run: " + ", ".join(shown) + ".", ""]
    lines += ["## CVA, DVA and funding adjustments", "",
              "All numbers are positive amounts (currency units, value +- Monte Carlo standard error). "
              "`Total` = -BCVA + BDVA - FCA (FBA excluded), the adjustment to the risk-free value.", "",
              "| Netting set | Curve | " + " | ".join(LABELS[m] for m in MEASURES) + " |",
              "|---|---|" + "---:|" * len(MEASURES)]
    for r in summary:
        name = r["netting_set"] + (" (CSA)" if r["collateralised"] else "")
        lines.append(f"| {name} | {r['curve']} | " + " | ".join(money(r[m], r[m + "_se"]) for m in MEASURES) + " |")
    lines.append("")

    lines += ["## CS01", "",
              "Change of the value per +1 bp on the par CDS spreads (the hazard curve is re-bootstrapped, the exposures are "
              "not re-simulated). CVA and BCVA bump the counterparty curve, BDVA bumps the bank's own curve.", ""]
    sets = []
    for r in cs01:
        if r["netting_set"] not in sets:
            sets.append(r["netting_set"])
    for ns in sets:
        rows = [r for r in cs01 if r["netting_set"] == ns]
        lines += [f"### {ns} (curve: {rows[0]['curve']})", "", "| Tenor (y) | CVA | BCVA | BDVA (own) |", "|---:|---:|---:|---:|"]
        for r in rows:
            tenor = "parallel" if r["tenor"] == "parallel" else f"{r['tenor']:g}"
            lines.append(f"| {tenor} | {r['cva']:,.2f} | {r['bcva']:,.2f} | {r['bdva']:,.2f} |")
        lines.append("")

    lines += ["## Method", "",
              "- Exposure: Monte Carlo of a G2++ model on the calibrated curve; discounted exposure profiles "
              "dEE = E[D max(X,0)] and dENE = E[D min(X,0)], X the net value (collateralised for CSA sets).",
              "- Credit: piecewise-constant hazard curves bootstrapped from par CDS spreads (quarterly premium, accrual on "
              "default, recovery as in the CSV header); default times independent of each other and of the exposure.",
              "- CVA = (1 - R_c) sum dEE [S_c(t_{i-1}) - S_c(t_i)], DVA the same on -dENE with the bank's own curve; "
              "BCVA / BDVA weight each term by the survival of the other party (first-to-default).",
              "- FCA / FBA = sum s(t) dEE (or -dENE) dt S_c S_b with a symmetric funding spread. FBA overlaps with DVA "
              "(with a funding spread close to the own credit spread both describe the same benefit), so it is "
              "reported but excluded from the total.",
              "- Integration: exposure at the interval midpoint (average of the two endpoint values); survival of the "
              "other party and the funding terms at the interval midpoint.",
              "- Limitation: no wrong-way risk (exposure and default are independent).", ""]
    return "\n".join(lines)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) > 1:
        print("usage: run_xva_report.py [DIR]", file=sys.stderr)
        return 2
    directory = pathlib.Path(argv[0]) if argv else ROOT / "results"
    try:
        smeta, summary = read_summary(directory / "xva_summary.csv")
        _, cs01 = read_cs01(directory / "xva_cs01.csv")
    except (OSError, ValueError, KeyError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    out = directory / "xva_report.md"
    out.write_text(build_report(smeta, summary, cs01), encoding="utf-8", newline="\n")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
