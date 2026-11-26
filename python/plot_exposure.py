"""SVG exposure charts, one per netting set (standard library only, no matplotlib).

    C:/msys64/ucrt64/bin/python.exe python/plot_exposure.py [exposure_<ns>.csv ...]
    C:/msys64/ucrt64/bin/python.exe python/plot_exposure.py --compare [-o OUT.svg] [collateral_<ns>.csv ...]

Reads the CSVs written by ccr_exposure_demo / ccr::exposure::write_exposure_csv (default: every
results/exposure_*.csv) and writes exposure_<ns>.svg next to each: EE, PFE 95%, PFE 99% and ENE
against time, in millions of currency, with the EPE / EEPE / EAD of the CSV header in the subtitle.
--compare draws EE (solid) and PFE 95% (dashed) of several CSVs (default results/collateral_*.csv, written by
ccr_collateral_demo) in one chart, default output results/collateral_compare.svg.
The CSV layout is documented in include/ccr/exposure/report.hpp.
"""
import csv
import glob
import math
import pathlib
import sys
from xml.sax.saxutils import escape

ROOT = pathlib.Path(__file__).resolve().parent.parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, RED, AQUA = "#2a78d6", "#eb6834", "#c0392b", "#1baf7a"
FONT = "font-family='Inter, Segoe UI, Helvetica, Arial, sans-serif'"


def read_exposure_csv(path):
    """Return (meta, columns): meta from the '# key: value' lines, columns {name: [float]}."""
    meta, data_lines = {}, []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                key, sep, value = line[1:].partition(":")
                if sep:
                    meta[key.strip()] = value.strip()
            elif line:
                data_lines.append(line)
    if len(data_lines) < 2:
        raise ValueError(f"{path}: no data rows")
    reader = csv.reader(data_lines)
    header = next(reader)
    cols = {name: [] for name in header}
    for row in reader:
        if len(row) != len(header):
            raise ValueError(f"{path}: row with {len(row)} fields, header has {len(header)}")
        for name, cell in zip(header, row):
            cols[name].append(float(cell))  # float('nan') parses "nan"
    return meta, cols


def nice_ticks(lo, hi, n=5):
    if hi <= lo:
        hi = lo + 1.0
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = min((s * mag for s in (1, 2, 2.5, 5, 10) if s * mag >= raw), default=10 * mag)
    t = math.floor(lo / step) * step
    ticks = []
    while t <= hi + 1e-9 * step:
        ticks.append(round(t, 10))
        t += step
    return ticks


def render(meta, cols, scale=1e6, unit="mm"):
    """SVG text of one netting-set chart."""
    t = cols["time"]
    series = [  # (label, column, colour, dash)
        ("PFE 99%", "pfe_99", RED, ""),
        ("PFE 95%", "pfe_95", ORANGE, ""),
        ("EE", "ee", BLUE, ""),
        ("ENE", "ene", AQUA, ""),
    ]
    series = [s for s in series if s[1] in cols]
    ys = [v / scale for _, c, _, _ in series for v in cols[c]]
    ylo, yhi = min(0.0, min(ys)), max(ys)
    if yhi <= ylo:
        yhi = ylo + 1.0
    yticks = nice_ticks(ylo, yhi)
    ylo, yhi = min(yticks[0], ylo), max(yticks[-1], yhi)
    xhi = t[-1] if t[-1] > t[0] else t[0] + 1.0
    xticks = nice_ticks(t[0], xhi, 6)
    xticks = [x for x in xticks if t[0] <= x <= xhi + 1e-9]

    W, H, L, R, T, B = 760, 420, 70, 30, 78, 50
    pw, ph = W - L - R, H - T - B
    sx = lambda x: L + (x - t[0]) / (xhi - t[0]) * pw  # noqa: E731
    sy = lambda y: T + ph - (y - ylo) / (yhi - ylo) * ph  # noqa: E731

    # Every CSV-derived string is XML-escaped: a netting-set id such as "A&B <desk>" must not break the SVG.
    ns = escape(str(meta.get("netting_set", "?")))
    sub = "  ".join(f"{k} {float(meta[k]) / scale:,.2f}{escape(unit)}" for k in ("EPE", "EEPE", "EAD") if k in meta)
    note = escape(f"{meta.get('n_paths', '?')} paths, {meta.get('rng', '?')}")
    if meta.get("antithetic") == "1":
        note += ", antithetic"
    parts = [
        f"<text x='{L}' y='24' fill='{INK}' font-size='15' font-weight='600' {FONT}>Exposure profile: {ns}</text>",
        f"<text x='{L}' y='44' fill='{INK2}' font-size='12' {FONT}>{sub}  ({note})</text>",
    ]
    for y in yticks:
        py = sy(y)
        parts.append(f"<line x1='{L}' x2='{L + pw}' y1='{py:.1f}' y2='{py:.1f}' stroke='{GRID}'/>")
        parts.append(f"<text x='{L - 8}' y='{py + 4:.1f}' text-anchor='end' fill='{INK2}' font-size='11' {FONT}>"
                     f"{y:g}</text>")
    for x in xticks:
        parts.append(f"<text x='{sx(x):.1f}' y='{T + ph + 18}' text-anchor='middle' fill='{INK2}' font-size='11' "
                     f"{FONT}>{x:g}</text>")
    parts.append(f"<text x='{L + pw / 2}' y='{H - 8}' text-anchor='middle' fill='{INK2}' font-size='11' {FONT}>"
                 f"time (years)</text>")
    parts.append(f"<text x='14' y='{T + ph / 2}' text-anchor='middle' fill='{INK2}' font-size='11' {FONT} "
                 f"transform='rotate(-90 14 {T + ph / 2})'>exposure ({escape(unit)})</text>")
    parts.append(f"<line x1='{L}' x2='{L + pw}' y1='{sy(0):.1f}' y2='{sy(0):.1f}' stroke='{INK2}' stroke-width='1'/>")
    # 95% CI band of PFE 95 (order-statistic interval), drawn first so the lines sit on top.
    if all(c in cols for c in ("pfe_95_lo", "pfe_95_hi")):
        up = [(sx(x), sy(v / scale)) for x, v in zip(t, cols["pfe_95_hi"])]
        dn = [(sx(x), sy(v / scale)) for x, v in zip(t, cols["pfe_95_lo"])]
        poly = " ".join(f"{a:.1f},{b:.1f}" for a, b in up + dn[::-1])
        parts.append(f"<polygon points='{poly}' fill='{ORANGE}' fill-opacity='0.15' stroke='none'/>")
    lx = L
    for label, col, color, _ in series:
        d = " ".join(f"{'M' if i == 0 else 'L'}{sx(x):.1f},{sy(v / scale):.1f}"
                     for i, (x, v) in enumerate(zip(t, cols[col])))
        parts.append(f"<path d='{d}' fill='none' stroke='{color}' stroke-width='2' stroke-linejoin='round'/>")
        parts.append(f"<line x1='{lx}' x2='{lx + 16}' y1='64' y2='64' stroke='{color}' stroke-width='2'/>")
        parts.append(f"<text x='{lx + 22}' y='68' fill='{INK}' font-size='12' {FONT}>{label}</text>")
        lx += 40 + 7 * len(label)
    body = "".join(parts)
    desc = f"EE, PFE 95%, PFE 99% and ENE against time for netting set {ns}"
    return (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' role='img'>"
            f"<title>Exposure profile {ns}</title><desc>{desc}</desc>"
            f"<rect width='100%' height='100%' fill='{SURFACE}'/>{body}</svg>")


def render_compare(runs, scale=1e6, unit="mm"):
    """SVG text of one chart comparing several netting sets: EE (solid) and PFE 95% (dashed) of each run.

    runs: list of (meta, cols) as returned by read_exposure_csv. Every string taken from the CSVs is XML-escaped.
    """
    if not runs:
        raise ValueError("render_compare: no runs")
    palette = [BLUE, ORANGE, AQUA, RED, INK2]
    for meta, cols in runs:
        for need in ("time", "ee", "pfe_95"):
            if need not in cols:
                raise ValueError(f"render_compare: {meta.get('netting_set', '?')}: column '{need}' missing")
    t_lo = min(c["time"][0] for _, c in runs)
    t_hi = max(c["time"][-1] for _, c in runs)
    if t_hi <= t_lo:
        t_hi = t_lo + 1.0
    ys = [v / scale for _, c in runs for col in ("ee", "pfe_95") for v in c[col]]
    ylo, yhi = min(0.0, min(ys)), max(ys)
    if yhi <= ylo:
        yhi = ylo + 1.0
    yticks = nice_ticks(ylo, yhi)
    ylo, yhi = min(yticks[0], ylo), max(yticks[-1], yhi)
    xticks = [x for x in nice_ticks(t_lo, t_hi, 6) if t_lo <= x <= t_hi + 1e-9]

    W, H, L, R, T, B = 760, 440, 70, 30, 96, 50
    pw, ph = W - L - R, H - T - B
    sx = lambda x: L + (x - t_lo) / (t_hi - t_lo) * pw  # noqa: E731
    sy = lambda y: T + ph - (y - ylo) / (yhi - ylo) * ph  # noqa: E731

    names = [escape(str(m.get("netting_set", "?"))) for m, _ in runs]
    parts = [
        f"<text x='{L}' y='24' fill='{INK}' font-size='15' font-weight='600' {FONT}>Collateralised exposure: "
        f"{', '.join(names)}</text>",
        f"<text x='{L}' y='44' fill='{INK2}' font-size='12' {FONT}>solid: EE, dashed: PFE 95%</text>",
    ]
    for y in yticks:
        py = sy(y)
        parts.append(f"<line x1='{L}' x2='{L + pw}' y1='{py:.1f}' y2='{py:.1f}' stroke='{GRID}'/>")
        parts.append(f"<text x='{L - 8}' y='{py + 4:.1f}' text-anchor='end' fill='{INK2}' font-size='11' {FONT}>"
                     f"{y:g}</text>")
    for x in xticks:
        parts.append(f"<text x='{sx(x):.1f}' y='{T + ph + 18}' text-anchor='middle' fill='{INK2}' font-size='11' "
                     f"{FONT}>{x:g}</text>")
    parts.append(f"<text x='{L + pw / 2}' y='{H - 8}' text-anchor='middle' fill='{INK2}' font-size='11' {FONT}>"
                 f"time (years)</text>")
    parts.append(f"<text x='14' y='{T + ph / 2}' text-anchor='middle' fill='{INK2}' font-size='11' {FONT} "
                 f"transform='rotate(-90 14 {T + ph / 2})'>exposure ({escape(unit)})</text>")
    parts.append(f"<line x1='{L}' x2='{L + pw}' y1='{sy(0):.1f}' y2='{sy(0):.1f}' stroke='{INK2}' stroke-width='1'/>")
    lx, ly = L, 64
    for i, ((meta, cols), name) in enumerate(zip(runs, names)):
        color = palette[i % len(palette)]
        for col, dash in (("ee", ""), ("pfe_95", " stroke-dasharray='6 4'")):
            d = " ".join(f"{'M' if j == 0 else 'L'}{sx(x):.1f},{sy(v / scale):.1f}"
                         for j, (x, v) in enumerate(zip(cols["time"], cols[col])))
            parts.append(f"<path d='{d}' fill='none' stroke='{color}' stroke-width='2' stroke-linejoin='round'{dash}/>")
        label = name
        if meta.get("collateralised") == "1":
            try:
                label += f" (MPoR {float(meta['csa_lag']) * 252:.0f}d)"
            except (KeyError, ValueError):
                pass
        width = 28 + 7 * len(label) + 18
        if lx + width > W - R and lx > L:  # wrap the legend
            lx, ly = L, ly + 18
        parts.append(f"<line x1='{lx}' x2='{lx + 16}' y1='{ly}' y2='{ly}' stroke='{color}' stroke-width='2'/>")
        parts.append(f"<text x='{lx + 22}' y='{ly + 4}' fill='{INK}' font-size='12' {FONT}>{escape(label)}</text>")
        lx += width
    body = "".join(parts)
    desc = escape("EE and PFE 95% against time for netting sets " + ", ".join(
        str(m.get("netting_set", "?")) for m, _ in runs))
    return (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' role='img'>"
            f"<title>Collateralised exposure comparison</title><desc>{desc}</desc>"
            f"<rect width='100%' height='100%' fill='{SURFACE}'/>{body}</svg>")


def main_compare(argv):
    """--compare [-o OUT.svg] [csv ...]: default CSVs results/collateral_*.csv, default OUT results/collateral_compare.svg."""
    out, paths, it = None, [], iter(argv)
    for a in it:
        if a == "-o":
            out = next(it, None)
            if out is None:
                print("-o needs a file name", file=sys.stderr)
                return 2
        else:
            paths.append(a)
    paths = paths or sorted(glob.glob(str(ROOT / "results" / "collateral_*.csv")))
    if not paths:
        print("no collateral_*.csv found (run ccr_collateral_demo first)", file=sys.stderr)
        return 1
    out = pathlib.Path(out) if out else ROOT / "results" / "collateral_compare.svg"
    out.write_text(render_compare([read_exposure_csv(p) for p in paths]), encoding="utf-8")
    print(f"wrote {out}")
    return 0


def main(argv):
    if argv and argv[0] == "--compare":
        return main_compare(argv[1:])
    paths = argv or sorted(glob.glob(str(ROOT / "results" / "exposure_*.csv")))
    if not paths:
        print("no exposure_*.csv found (run ccr_exposure_demo first)", file=sys.stderr)
        return 1
    for p in paths:
        meta, cols = read_exposure_csv(p)
        out = pathlib.Path(p).with_suffix(".svg")
        out.write_text(render(meta, cols), encoding="utf-8")
        print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
