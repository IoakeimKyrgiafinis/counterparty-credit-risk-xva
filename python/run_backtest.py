"""Phase 6: SVG figures and Markdown report from the CSVs of ccr_backtest_demo (standard library only).

    C:/msys64/ucrt64/bin/python.exe python/run_backtest.py [DIR]

Reads DIR/backtest_pits.csv, DIR/backtest_stats.csv and DIR/backtest_fits.csv (default DIR: results/, next to this
script's parent) and writes into DIR
  * backtest_pit_hist_<variant>.svg: PIT histograms (10 bins) of the non-overlapping subsample, one cell per
    subject (rows) x horizon (columns), with the uniform expectation n/10 and a band of +-2 binomial standard
    deviations (the bars outside the band are orange; the cell frame is coloured by the Anderson-Darling traffic light);
  * backtest_qq_<variant>.svg: the same grid as QQ plots (sorted PITs against uniform quantiles (i - 0.5) / n);
  * backtest_report.md: traffic lights, scores, n per horizon, exceedance counts, PIT shape diagnostics, the forecast
    dates with extreme PITs by year, the fit-status summary and a method note.

CSV layout (see examples/backtest_demo.cpp): '# key: value' comment lines, a header row, one row per row of data.
backtest_pits.csv: variant, subject, horizon_label, horizon_days, forecast_date, horizon_date, horizon_years,
realised, pit, in_test. backtest_stats.csv: variant, subject, horizon_label, horizon_days, n_all, stride, n, ad_stat,
ad_p, ks_stat, ks_p, cvm_stat, cvm_p, lower_count, lower_p, upper_count, upper_p, light (an empty cell is NaN: too few
observations). backtest_fits.csv: date, ok, a, b, sigma, eta, rho, rmse_corr, status.
"""
import csv
import math
import pathlib
import sys
from xml.sax.saxutils import escape

ROOT = pathlib.Path(__file__).resolve().parent.parent
VARIANT_ORDER = ("rn_drift", "no_drift")
VARIANT_TITLE = {"rn_drift": "risk-neutral drift (RnDrift)", "no_drift": "no drift (NoDrift)"}
LIGHT_COLOUR = {"green": "#2e8b57", "amber": "#e0a800", "red": "#c0392b", "not_tested": "#888888"}
LIGHT_LETTER = {"green": "G", "amber": "A", "red": "R", "not_tested": "-"}
BINS = 10
EXTREME_LOW, EXTREME_HIGH = 0.01, 0.99
# Edges of the historical-fit box (ParamBounds defaults): a, b <= 5; sigma, eta <= 0.2; |rho| <= 0.999.
A_MAX, VOL_MAX = 5.0, 0.2
EDGE_RHO, EDGE_VOL, EDGE_A = -0.99, 0.199, 0.99 * A_MAX  # rho below, vol at or above (>= 0.995 x the bound), a at or above


# ---------------------------------------------------------------------------------------------- reading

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


def _num(s):
    return float("nan") if s == "" else float(s)


def read_pits(path):
    meta, rows = _read(path)
    _need(rows, ["variant", "subject", "horizon_label", "horizon_days", "forecast_date", "horizon_date",
                 "horizon_years", "realised", "pit", "in_test"], path)
    out = [{"variant": r["variant"], "subject": r["subject"], "label": r["horizon_label"],
            "days": int(r["horizon_days"]), "date": r["forecast_date"], "pit": float(r["pit"]),
            "realised": float(r["realised"]), "in_test": r["in_test"] == "1"} for r in rows]
    return meta, out


def read_stats(path):
    meta, rows = _read(path)
    need = ["variant", "subject", "horizon_label", "horizon_days", "n_all", "stride", "n", "ad_stat", "ad_p", "ks_stat",
            "ks_p", "cvm_stat", "cvm_p", "lower_count", "lower_p", "upper_count", "upper_p", "light"]
    _need(rows, need, path)
    out = []
    for r in rows:
        out.append({"variant": r["variant"], "subject": r["subject"], "label": r["horizon_label"],
                    "days": int(r["horizon_days"]), "n_all": int(r["n_all"]), "stride": int(r["stride"]),
                    "n": int(r["n"]), "n_sat": int(r["n_saturated"]) if "n_saturated" in r else None, "ad_p": _num(r["ad_p"]), "ks_p": _num(r["ks_p"]), "cvm_p": _num(r["cvm_p"]),
                    "ad": _num(r["ad_stat"]), "ks": _num(r["ks_stat"]), "cvm": _num(r["cvm_stat"]),
                    "lower": int(r["lower_count"]), "lower_p": _num(r["lower_p"]),
                    "upper": int(r["upper_count"]), "upper_p": _num(r["upper_p"]), "light": r["light"]})
    return meta, out


def read_fits(path):
    meta, rows = _read(path)
    _need(rows, ["date", "ok", "a", "b", "sigma", "eta", "rho", "rmse_corr", "status"], path)
    out = []
    for r in rows:
        out.append({"date": r["date"], "ok": r["ok"] == "1", "a": _num(r["a"]), "b": _num(r["b"]),
                    "sigma": _num(r["sigma"]), "eta": _num(r["eta"]), "rho": _num(r["rho"]),
                    "rmse": _num(r["rmse_corr"]), "status": r["status"]})
    return meta, out


# ---------------------------------------------------------------------------------------------- helpers

def _ordered(values):
    seen = []
    for v in values:
        if v not in seen:
            seen.append(v)
    return seen


def variants_of(stats):
    found = _ordered(s["variant"] for s in stats)
    return [v for v in VARIANT_ORDER if v in found] + [v for v in found if v not in VARIANT_ORDER]


def subjects_of(stats):
    return _ordered(s["subject"] for s in stats)


def horizons_of(stats):
    """[(days, label)] ascending."""
    return sorted({(s["days"], s["label"]) for s in stats})


def stat_index(stats):
    return {(s["variant"], s["subject"], s["days"]): s for s in stats}


def group_pits(pits, test_only=True):
    """{(variant, subject, days): [pit, ...]} in file (date) order."""
    g = {}
    for r in pits:
        if test_only and not r["in_test"]:
            continue
        g.setdefault((r["variant"], r["subject"], r["days"]), []).append(r["pit"])
    return g


def histogram(values, bins=BINS):
    h = [0] * bins
    for u in values:
        h[min(int(u * bins), bins - 1)] += 1
    return h


def band(n, bins=BINS):
    """Expected count per bin and +-2 binomial standard deviations."""
    p = 1.0 / bins
    e = n * p
    sd = math.sqrt(n * p * (1.0 - p))
    return e, max(0.0, e - 2.0 * sd), e + 2.0 * sd


def fmt_p(p):
    if math.isnan(p):
        return "n/a"
    return f"{p:.3f}" if p >= 0.001 else "<0.001"


def mean_var(values):
    n = len(values)
    m = sum(values) / n
    v = sum((u - m) ** 2 for u in values) / n
    return m, v


# ---------------------------------------------------------------------------------------------- SVG

CELL_W, CELL_H = 150, 112
PLOT_W, PLOT_H = 124, 66
LEFT, TOP = 92, 56


def _svg_open(width, height, title):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="10">',
            f'<title>{escape(title)}</title>',
            f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
            f'<text x="{LEFT}" y="20" font-size="14" font-weight="bold">{escape(title)}</text>']


def _grid_frame(variant, subjects, horizons, title, subtitle):
    width = LEFT + len(horizons) * CELL_W + 12
    height = TOP + len(subjects) * CELL_H + 8
    out = _svg_open(width, height, title)
    out.append(f'<text x="{LEFT}" y="36" fill="#555555">{escape(subtitle)}</text>')
    for j, (_, label) in enumerate(horizons):
        out.append(f'<text x="{LEFT + j * CELL_W + CELL_W / 2 - 4:.1f}" y="{TOP - 4}" text-anchor="middle" '
                   f'font-weight="bold">{escape(label)}</text>')
    for i, s in enumerate(subjects):
        out.append(f'<text x="{LEFT - 8}" y="{TOP + i * CELL_H + CELL_H / 2:.1f}" text-anchor="end" '
                   f'font-weight="bold">{escape(s)}</text>')
    return out, width, height


def _cell_header(stat, x0, y0):
    """Frame colour and label of one cell from its statistics row."""
    light = stat["light"] if stat else "not_tested"
    colour = LIGHT_COLOUR.get(light, "#888888")
    label = "no data" if not stat else f"n={stat['n']}  AD p={fmt_p(stat['ad_p'])}"
    return [f'<rect x="{x0 + 2}" y="{y0 + 2}" width="{CELL_W - 10}" height="{CELL_H - 8}" fill="none" '
            f'stroke="{colour}" stroke-width="1.5" rx="3"/>',
            f'<text x="{x0 + 8}" y="{y0 + 14}" fill="{colour}">{escape(label)}</text>']


def histogram_svg(variant, pits, stats):
    """PIT histograms, subjects x horizons, from the non-overlapping subsample."""
    grouped = group_pits(pits)
    idx = stat_index(stats)
    subjects = [s for s in subjects_of(stats) if any(k[0] == variant and k[1] == s for k in grouped)] or subjects_of(stats)
    horizons = horizons_of(stats)
    title = f"PIT histograms: {VARIANT_TITLE.get(variant, variant)}"
    out, _, _ = _grid_frame(variant, subjects, horizons, title,
                            "non-overlapping subsample; dashed line = n/10, grey band = +-2 binomial s.d., "
                            "orange bars outside the band; frame colour = Anderson-Darling traffic light")
    for i, subj in enumerate(subjects):
        for j, (days, _) in enumerate(horizons):
            x0, y0 = LEFT + j * CELL_W, TOP + i * CELL_H
            stat = idx.get((variant, subj, days))
            out += _cell_header(stat, x0, y0)
            values = grouped.get((variant, subj, days), [])
            if not values:
                continue
            n = len(values)
            h = histogram(values)
            e, lo, hi = band(n)
            ymax = max(max(h), hi) * 1.08
            px, py = x0 + 12, y0 + 24
            sy = lambda c: py + PLOT_H - PLOT_H * c / ymax
            bw = PLOT_W / BINS
            out.append(f'<rect x="{px}" y="{sy(hi):.2f}" width="{PLOT_W}" height="{sy(lo) - sy(hi):.2f}" fill="#dddddd"/>')
            for k, c in enumerate(h):
                colour = "#e67e22" if (c < lo or c > hi) else "#4a78b5"
                out.append(f'<rect x="{px + k * bw + 0.5:.2f}" y="{sy(c):.2f}" width="{bw - 1:.2f}" '
                           f'height="{PLOT_H * c / ymax:.2f}" fill="{colour}"/>')
            out.append(f'<line x1="{px}" y1="{sy(e):.2f}" x2="{px + PLOT_W}" y2="{sy(e):.2f}" stroke="#333333" '
                       f'stroke-dasharray="3,2"/>')
            out.append(f'<line x1="{px}" y1="{py + PLOT_H}" x2="{px + PLOT_W}" y2="{py + PLOT_H}" stroke="#333333"/>')
            out.append(f'<text x="{px}" y="{py + PLOT_H + 10}" fill="#555555">0</text>')
            out.append(f'<text x="{px + PLOT_W}" y="{py + PLOT_H + 10}" text-anchor="end" fill="#555555">1</text>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


def qq_svg(variant, pits, stats):
    """QQ plots (sorted PITs against uniform quantiles), subjects x horizons, non-overlapping subsample."""
    grouped = group_pits(pits)
    idx = stat_index(stats)
    subjects = [s for s in subjects_of(stats) if any(k[0] == variant and k[1] == s for k in grouped)] or subjects_of(stats)
    horizons = horizons_of(stats)
    title = f"PIT QQ plots: {VARIANT_TITLE.get(variant, variant)}"
    out, _, _ = _grid_frame(variant, subjects, horizons, title,
                            "x = uniform quantile (i - 0.5) / n, y = sorted PIT; diagonal = perfect forecast; "
                            "frame colour = Anderson-Darling traffic light")
    side = PLOT_H
    for i, subj in enumerate(subjects):
        for j, (days, _) in enumerate(horizons):
            x0, y0 = LEFT + j * CELL_W, TOP + i * CELL_H
            stat = idx.get((variant, subj, days))
            out += _cell_header(stat, x0, y0)
            values = sorted(grouped.get((variant, subj, days), []))
            if not values:
                continue
            n = len(values)
            px, py = x0 + 12 + (PLOT_W - side) / 2, y0 + 24
            out.append(f'<rect x="{px:.2f}" y="{py}" width="{side}" height="{side}" fill="#fafafa" stroke="#999999"/>')
            out.append(f'<line x1="{px:.2f}" y1="{py + side}" x2="{px + side:.2f}" y2="{py}" stroke="#999999" '
                       f'stroke-dasharray="3,2"/>')
            pts = " ".join(f"{px + side * (k + 0.5) / n:.2f},{py + side - side * u:.2f}" for k, u in enumerate(values))
            out.append(f'<polyline points="{pts}" fill="none" stroke="#4a78b5" stroke-width="1.2"/>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------------------------- report

def _table(header, rows, align=None):
    align = align or ["l"] + ["r"] * (len(header) - 1)
    sep = ["---:" if a == "r" else "---" for a in align]
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join(sep) + "|"]
    lines += ["| " + " | ".join(r) + " |" for r in rows]
    return lines


def light_cell(stat):
    if stat is None:
        return "-"
    return f"{LIGHT_LETTER.get(stat['light'], '?')} {fmt_p(stat['ad_p'])}"


def score_of(stats, variant, prefix=""):
    s = {"green": 0, "amber": 0, "red": 0, "not_tested": 0}
    for r in stats:
        if r["variant"] == variant and r["subject"].startswith(prefix):
            s[r["light"] if r["light"] in s else "not_tested"] += 1
    s["score"] = s["amber"] + 2 * s["red"]
    return s


def edge_counts(fits):
    """Counts of fits at the edge of the fit box: rho < -0.99, sigma or eta >= 0.199, a >= 4.95, as strings."""
    return [str(sum(1 for f in fits if f["rho"] < EDGE_RHO)),
            str(sum(1 for f in fits if max(f["sigma"], f["eta"]) >= EDGE_VOL)),
            str(sum(1 for f in fits if f["a"] >= EDGE_A))]


def extreme_events(pits):
    """{variant: {year: {date: [low_hits, high_hits]}}} over all PITs (not only the subsample)."""
    out = {}
    for r in pits:
        low, high = r["pit"] < EXTREME_LOW, r["pit"] > EXTREME_HIGH
        if not (low or high):
            continue
        d = out.setdefault(r["variant"], {}).setdefault(r["date"][:4], {}).setdefault(r["date"], [0, 0])
        d[0 if low else 1] += 1
    return out


def build_report(meta, pits, stats, fits):
    """Return the Markdown text."""
    variants = variants_of(stats)
    subjects = subjects_of(stats)
    horizons = horizons_of(stats)
    idx = stat_index(stats)
    lines = ["# Point-in-time backtest report", ""]
    keys = ("data", "forecast_dates", "horizons", "lookback_days", "fit_tenors", "n_paths", "seed")
    shown = [f"{k} = {meta[k]}" for k in keys if k in meta]
    if shown:
        lines += ["Run: " + "; ".join(shown) + ".", ""]

    # 1. traffic lights
    lines += ["## Traffic lights (Anderson-Darling p-value)", "",
              "Each cell: light (G p >= 0.05, A 0.01 <= p < 0.05, R p < 0.01) and the Anderson-Darling p-value of the "
              "non-overlapping subsample. `zero_Ny` = N-year zero yield, `payer_Ny` = N-year ATM payer swap MtM.", ""]
    for v in variants:
        lines += [f"### {VARIANT_TITLE.get(v, v)}", ""]
        rows = [[s] + [light_cell(idx.get((v, s, d))) for d, _ in horizons] for s in subjects]
        lines += _table(["Subject"] + [lab for _, lab in horizons], rows) + [""]

    # 2. scores
    lines += ["## Scores", "",
              "Score = amber + 2 x red over the (subject, horizon) cells; lower is better.", ""]
    rows = []
    for v in variants:
        a, z, p = score_of(stats, v), score_of(stats, v, "zero"), score_of(stats, v, "payer")
        rows.append([v, str(a["green"]), str(a["amber"]), str(a["red"]), str(a["score"]), str(z["score"]), str(p["score"])])
    lines += _table(["Variant", "Green", "Amber", "Red", "Score", "Score (zero yields)", "Score (payers)"], rows) + [""]

    # 3. n per horizon
    lines += ["## Observations per horizon", "",
              "`n_all` = forecast dates with a horizon date inside the data; `stride` k = ceil(horizon / spacing); `n` = "
              "non-overlapping observations used by the tests (index = 0 mod k); expected exceedances = n / 100.", ""]
    first = variants[0] if variants else ""
    rows = []
    for d, lab in horizons:
        st = idx.get((first, subjects[0], d)) if subjects else None
        if st:
            rows.append([lab, str(d), str(st["n_all"]), str(st["stride"]), str(st["n"]), f"{st['n'] / 100:.2f}"])
    lines += _table(["Horizon", "Days", "n_all", "stride", "n", "Expected 1% exceedances"], rows) + [""]

    # 4. exceedances
    lines += ["## Exceedances of the 1% / 99% quantiles", "",
              "Cell: lower count / upper count, i.e. PITs below 0.01 (realised below the forecast 1% quantile) and "
              "above 0.99, in the non-overlapping subsample. `*` marks an exact two-sided binomial p < 0.05 against "
              "Binomial(n, 0.01).", ""]
    for v in variants:
        lines += [f"### {VARIANT_TITLE.get(v, v)}", ""]
        rows = []
        for s in subjects:
            row = [s]
            for d, _ in horizons:
                st = idx.get((v, s, d))
                if st is None:
                    row.append("-")
                else:
                    lo = f"{st['lower']}{'*' if st['lower_p'] < 0.05 else ''}"
                    up = f"{st['upper']}{'*' if st['upper_p'] < 0.05 else ''}"
                    row.append(f"{lo} / {up}")
            rows.append(row)
        lines += _table(["Subject"] + [lab for _, lab in horizons], rows) + [""]

    # 4b. saturated swap PITs
    payer_subjects = [s for s in subjects if s.startswith("payer")]
    if payer_subjects and all(st["n_sat"] is not None for st in stats):
        lines += ["## Saturated swap PITs", "",
                  "Number of the non-overlapping observations whose realised swap MtM lies outside all Monte Carlo draws "
                  "(the PIT is then 0.5 / (N + 1) or 1 - 0.5 / (N + 1), N = n_paths, not exactly 0 or 1). Cell: saturated / n. "
                  "Zero-yield PITs are exact normal cdfs and have no draws.", ""]
        for v in variants:
            rows = []
            total = total_n = 0
            for s in payer_subjects:
                row = [s]
                for d, _ in horizons:
                    st = idx.get((v, s, d))
                    if st is None:
                        row.append("-")
                    else:
                        row.append(f"{st['n_sat']} / {st['n']}")
                        total += st["n_sat"]
                        total_n += st["n"]
                rows.append(row)
            lines += [f"### {VARIANT_TITLE.get(v, v)}", ""] + _table(["Subject"] + [lab for _, lab in horizons], rows)
            lines += ["", f"Total: {total} of {total_n} swap observations saturated.", ""]

    # 5. other tests
    lines += ["## KS and Cramer-von Mises p-values", "",
              "Cell: KS p / CvM p (same subsample).", ""]
    for v in variants:
        lines += [f"### {VARIANT_TITLE.get(v, v)}", ""]
        rows = []
        for s in subjects:
            rows.append([s] + [("-" if idx.get((v, s, d)) is None else
                                f"{fmt_p(idx[(v, s, d)]['ks_p'])} / {fmt_p(idx[(v, s, d)]['cvm_p'])}")
                               for d, _ in horizons])
        lines += _table(["Subject"] + [lab for _, lab in horizons], rows) + [""]

    # 6. shape diagnostics
    grouped = group_pits(pits)
    lines += ["## PIT shape", "",
              "Mean PIT (0.5 if unbiased: below 0.5 means the realised values fell below the forecast median, i.e. "
              "the forecast sat too high) and 12 x variance of the PIT (1 if uniform: above 1 means a U shape, a forecast "
              "that is too narrow; below 1 a hump, a forecast that is too wide). Non-overlapping subsample. "
              "Cell: mean / 12 var.", ""]
    for v in variants:
        lines += [f"### {VARIANT_TITLE.get(v, v)}", ""]
        rows = []
        for s in subjects:
            row = [s]
            for d, _ in horizons:
                vals = grouped.get((v, s, d))
                if vals:
                    m, var = mean_var(vals)
                    row.append(f"{m:.2f} / {12 * var:.2f}")
                else:
                    row.append("-")
            rows.append(row)
        lines += _table(["Subject"] + [lab for _, lab in horizons], rows) + [""]

    # 7. extreme dates
    ev = extreme_events(pits)
    lines += ["## Forecast dates with extreme PITs", "",
              f"Forecast dates with a PIT below {EXTREME_LOW} (L) or above {EXTREME_HIGH} (H) in any subject and horizon, "
              "all forecast dates (not only the non-overlapping subsample). The number after L / H counts the (subject, "
              "horizon) combinations hit on that date. A shock is seen from every forecast date within its horizon, so "
              "one event appears on several dates.", ""]
    for v in variants:
        years = ev.get(v, {})
        lines += [f"### {VARIANT_TITLE.get(v, v)}", ""]
        if not years:
            lines += ["No extreme PITs.", ""]
            continue
        rows = []
        for y in sorted(years):
            dates = years[y]
            lows = sum(d[0] for d in dates.values())
            highs = sum(d[1] for d in dates.values())
            listed = ", ".join(f"{dt[5:]} " + "".join(t for t in (f"L{c[0]}" if c[0] else "", f"H{c[1]}" if c[1] else "") if t)
                               for dt, c in sorted(dates.items()))
            rows.append([y, str(len(dates)), str(lows), str(highs), listed])
        lines += _table(["Year", "Dates", "L", "H", "Forecast dates (MM-DD)"], rows, ["l", "r", "r", "r", "l"]) + [""]

    # 8. fits
    lines += ["## Fit status", "",
              "Point-in-time fit of (a, b, sigma, eta, rho) at every forecast date. `converged` = the LM gradient test holds, "
              "`stalled` = no further cost reduction although the gradient test fails, `max_iter` = iteration limit; "
              "rmse = rms of the covariance residuals on the correlation scale. Edge columns count the fits with rho < -0.99, "
              "with sigma or eta >= 0.199 (the box is vol <= 0.2, |rho| <= 0.999), and with a >= 4.95 (the box is a <= 5; "
              "a is the faster factor).", ""]
    statuses = _ordered(f["status"] for f in fits)
    rows = []
    for st in statuses:
        sel = [f for f in fits if f["status"] == st and f["ok"]]
        if not sel:
            rows.append([st, str(sum(1 for f in fits if f["status"] == st)), "-", "-", "-", "-", "-"])
            continue
        rm = sorted(f["rmse"] for f in sel)
        rows.append([st, str(len(sel)), f"{rm[len(rm) // 2]:.4f}", f"{rm[-1]:.4f}", *edge_counts(sel)])
    lines += _table(["Status", "Fits", "Median rmse", "Max rmse", "rho < -0.99", "vol >= 0.199", "a >= 4.95"], rows) + [""]
    ok_fits = [f for f in fits if f["ok"]]
    if ok_fits:
        lines += ["All fits: " + ", ".join(f"{lab} {n}" for lab, n in zip(
            ("rho < -0.99", "vol >= 0.199", "a >= 4.95"), edge_counts(ok_fits))) + f" of {len(ok_fits)}.", ""]
    nc_years = {}
    for f in fits:
        if f["status"] not in ("converged", "failed"):
            nc_years[f["date"][:4]] = nc_years.get(f["date"][:4], 0) + 1
    if nc_years:
        lines += ["Fits that did not converge, by year: " + ", ".join(f"{y}: {n}" for y, n in sorted(nc_years.items())) + ".", ""]
    failed = sum(1 for f in fits if not f["ok"])
    lines += [f"Failed fits (date skipped): {failed} of {len(fits)}.", ""]

    # 9. method
    lines += ["## Method", "",
              "- Forecast dates every 28 days from the first date in the run line (snapped to the next trading day); horizons "
              "7, 14, 30, 91, 182, 365 days. At each date (a, b, sigma, eta, rho) are fitted to the daily changes of the 2, 3, 5, 7, 10y zero "
              "yields of the previous 3 years only (point in time); sigma and eta are real-world (P) vols. The multi-start of the "
              "historical fit has eight starts (4 built in, 4 extra: three moderate ones and one in the high-vol basin) "
              "so that fits do not end in a worse local minimum (for example on the a = 5 bound).",
              "- Variants: `rn_drift` forecasts with the G2++ zero-coupon formula with phi fitted to the forecast-date curve; "
              "`no_drift` keeps the forecast-date curve shape and moves only the Gaussian state (martingale in yields).",
              "- Subjects: 2y, 5y, 10y zero yields (exact bivariate-normal forecast, no Monte Carlo noise) and the MtM of "
              "5y and 10y annual-pay ATM payer swaps struck at par on the forecast-date curve (2,000 simulated states per "
              "forecast date, seeded). Receiver PIT = 1 - payer PIT, so receivers are not reported.",
              "- PIT u = forecast cdf at the realised value, uniform if the model is right; for the swaps (Monte Carlo) "
              "u = (less + equal / 2 + 1 / 2) / (N + 1), the mid-rank with the realised value counted as one more draw, so "
              "it never equals exactly 0 or 1. Overlapping windows are "
              "autocorrelated, so every statistic uses the non-overlapping subsample (every k-th forecast date, "
              "k = ceil(horizon / 28 days)); the PIT file keeps all dates with an `in_test` flag.",
              "- Statistics (`include/ccr/backtest/stats.hpp`): Kolmogorov-Smirnov with the asymptotic Kolmogorov law and "
              "Stephens' finite-n modification; Anderson-Darling p-value from Marsaglia & Marsaglia (2004) `adinf` plus "
              "their finite-n correction `errfix`; Cramer-von Mises from Stephens' modified statistic (D'Agostino & "
              "Stephens 1986) against the Smirnov / Anderson-Darling series; exceedances of u < 0.01 and u > 0.99 against "
              "Binomial(n, 0.01) with an exact two-sided p-value.",
              "- The traffic light uses the Anderson-Darling p-value only; the 60 cells are not independent (the horizons "
              "share data and overlap), so a few amber cells are expected even from a correct model.",
              ""]
    return "\n".join(lines)


# ---------------------------------------------------------------------------------------------- main

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) > 1:
        print("usage: run_backtest.py [DIR]", file=sys.stderr)
        return 2
    directory = pathlib.Path(argv[0]) if argv else ROOT / "results"
    try:
        meta, pits = read_pits(directory / "backtest_pits.csv")
        _, stats = read_stats(directory / "backtest_stats.csv")
        _, fits = read_fits(directory / "backtest_fits.csv")
    except (OSError, ValueError, KeyError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    written = []
    for v in variants_of(stats):
        for name, fn in (("hist", histogram_svg), ("qq", qq_svg)):
            path = directory / ("backtest_pit_hist_%s.svg" % v if name == "hist" else "backtest_qq_%s.svg" % v)
            path.write_text(fn(v, pits, stats), encoding="utf-8", newline="\n")
            written.append(path)
    report = directory / "backtest_report.md"
    report.write_text(build_report(meta, pits, stats, fits), encoding="utf-8", newline="\n")
    written.append(report)
    for p in written:
        print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
