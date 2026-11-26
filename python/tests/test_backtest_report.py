"""Phase 6: python/run_backtest.py turns the three ccr_backtest_demo CSVs into SVGs and a Markdown report (pure stdlib)."""
import contextlib
import io
import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import run_backtest as rb  # noqa: E402

SVG = "{http://www.w3.org/2000/svg}"
ODD = "zero_<2y>&co"  # a subject name that needs XML escaping

PIT_HEADER = "variant,subject,horizon_label,horizon_days,forecast_date,horizon_date,horizon_years,realised,pit,in_test"
STAT_HEADER = ("variant,subject,horizon_label,horizon_days,n_all,stride,n,n_saturated,ad_stat,ad_p,ks_stat,ks_p,cvm_stat,cvm_p,"
               "lower_count,lower_p,upper_count,upper_p,light")
FIT_HEADER = "date,ok,a,b,sigma,eta,rho,rmse_corr,status"

N = 40


def pit_values(variant, subject, days):
    """Deterministic spread of PITs on [0, 1]; a few extreme ones for one combination."""
    vals = [(k + 0.5) / N for k in range(N)]
    if variant == "rn_drift" and subject == ODD and days == 7:
        vals[0], vals[1], vals[-1] = 0.004, 0.005, 0.995
    return vals


def make_pits():
    lines = ["# generator: test", "# n_paths: 10", PIT_HEADER]
    for v in ("rn_drift", "no_drift"):
        for s in (ODD, "payer_5y"):
            for days, label in ((7, "1w"), (30, "1m")):
                for k, u in enumerate(pit_values(v, s, days)):
                    year = 2007 + k // 13
                    date = f"{year}-{1 + k % 12:02d}-{1 + k % 27:02d}"
                    lines.append(f"{v},{s},{label},{days},{date},{date},0.02,0.0{k},{u!r},{1 if k % 2 == 0 else 0}")
    return "\n".join(lines) + "\n"


def make_stats():
    lines = ["# generator: test", STAT_HEADER]
    for v in ("rn_drift", "no_drift"):
        for s in (ODD, "payer_5y"):
            for days, label, light, p in ((7, "1w", "green", "0.5"), (30, "1m", "red", "0.003")):
                sat = 2 if (s == "payer_5y" and days == 7) else 0
                lines.append(f"{v},{s},{label},{days},{N},1,{N},{sat},0.3,{p},0.1,0.4,0.05,0.5,2,0.2,1,0.9,{light}")
    # a row with too few observations: empty cells are NaN
    lines.append(f"no_drift,tiny,1y,365,3,14,3,0,,,,,,,0,,0,,not_tested")
    return "\n".join(lines) + "\n"


def make_fits():
    return "\n".join([
        "# generator: test", FIT_HEADER,
        "2007-01-01,1,0.3,0.1,0.012,0.008,-0.6,0.01,converged",
        "2008-01-01,1,0.27,0.22,0.2,0.196,-0.998,0.02,max_iter",
        "2009-01-01,1,4.99,0.24,0.2,0.195,-0.997,0.025,stalled",
        "2010-01-01,0,,,,,,,failed",
    ]) + "\n"


def write_dir(d):
    d = Path(d)
    (d / "backtest_pits.csv").write_text(make_pits(), encoding="utf-8")
    (d / "backtest_stats.csv").write_text(make_stats(), encoding="utf-8")
    (d / "backtest_fits.csv").write_text(make_fits(), encoding="utf-8")


class HelperTests(unittest.TestCase):
    def test_histogram_counts_and_edge_values(self):
        h = rb.histogram([0.0, 0.05, 0.1, 0.55, 0.999, 1.0])
        self.assertEqual(h, [2, 1, 0, 0, 0, 1, 0, 0, 0, 2])
        self.assertEqual(sum(h), 6)

    def test_band_is_two_binomial_sd(self):
        e, lo, hi = rb.band(100)
        self.assertAlmostEqual(e, 10.0)
        self.assertAlmostEqual(hi - e, 2 * math.sqrt(100 * 0.1 * 0.9))
        self.assertAlmostEqual(e - lo, hi - e)
        self.assertEqual(rb.band(1)[1], 0.0)  # lower edge never negative

    def test_fmt_p(self):
        self.assertEqual(rb.fmt_p(0.12345), "0.123")
        self.assertEqual(rb.fmt_p(1e-5), "<0.001")
        self.assertEqual(rb.fmt_p(float("nan")), "n/a")


class ParseTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_dir(self.tmp.name)
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_readers(self):
        meta, pits = rb.read_pits(self.dir / "backtest_pits.csv")
        self.assertEqual(meta["generator"], "test")
        self.assertEqual(len(pits), 2 * 2 * 2 * N)
        self.assertTrue(pits[0]["in_test"] and not pits[1]["in_test"])
        _, stats = rb.read_stats(self.dir / "backtest_stats.csv")
        sat = [s for s in stats if s["subject"] == "payer_5y" and s["days"] == 7]
        self.assertEqual([s["n_sat"] for s in sat], [2, 2])
        tiny = [s for s in stats if s["subject"] == "tiny"][0]
        self.assertTrue(math.isnan(tiny["ad_p"]))
        self.assertEqual(tiny["light"], "not_tested")
        _, fits = rb.read_fits(self.dir / "backtest_fits.csv")
        self.assertEqual([f["ok"] for f in fits], [True, True, True, False])

    def test_missing_column_is_reported(self):
        bad = self.dir / "bad.csv"
        bad.write_text("variant,subject\nrn_drift,x\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "missing column"):
            rb.read_pits(bad)


class SvgTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_dir(self.tmp.name)
        d = Path(self.tmp.name)
        _, self.pits = rb.read_pits(d / "backtest_pits.csv")
        _, self.stats = rb.read_stats(d / "backtest_stats.csv")

    def tearDown(self):
        self.tmp.cleanup()

    def test_histogram_svg_parses_and_escapes(self):
        root = ET.fromstring(rb.histogram_svg("rn_drift", self.pits, self.stats))
        self.assertEqual(root.tag, SVG + "svg")
        texts = [t.text for t in root.iter(SVG + "text")]
        self.assertIn(ODD, texts)  # the name survives the escape / parse round trip
        self.assertIn("1w", texts)
        self.assertIn("1m", texts)
        # 2 horizons x 2 subjects with data (+ the 'tiny' row has no PITs -> no bars): 10 bars per drawn cell
        bars = [r for r in root.iter(SVG + "rect") if r.get("fill") in ("#4a78b5", "#e67e22")]
        self.assertEqual(len(bars), 4 * rb.BINS)

    def test_histogram_marks_bars_outside_the_band(self):
        # 14 PITs, 12 of them in the first bin: expected 1.4 +- 2 x 1.12, so that bar leaves the band
        values = [0.01] * 12 + [0.55, 0.95]
        pits = [{"variant": "v", "subject": "s", "label": "1w", "days": 7, "date": "2020-01-01", "pit": u,
                 "realised": 0.0, "in_test": True} for u in values]
        stats = [{"variant": "v", "subject": "s", "label": "1w", "days": 7, "n_all": 14, "stride": 1, "n": 14,
                  "ad_p": 0.001, "light": "red"}]
        root = ET.fromstring(rb.histogram_svg("v", pits, stats))
        orange = [r for r in root.iter(SVG + "rect") if r.get("fill") == "#e67e22"]
        self.assertGreaterEqual(len(orange), 1)

    def test_qq_svg_parses(self):
        root = ET.fromstring(rb.qq_svg("no_drift", self.pits, self.stats))
        lines = list(root.iter(SVG + "polyline"))
        self.assertEqual(len(lines), 4)  # one per (subject, horizon) with data
        first = lines[0].get("points").split()
        self.assertEqual(len(first), N // 2)  # only the in_test half enters the QQ plot
        for pt in first:
            x, y = (float(c) for c in pt.split(","))
            self.assertTrue(math.isfinite(x) and math.isfinite(y))

    def test_title_is_escaped(self):
        # a variant name with markup must not break the XML
        pits = [{"variant": "v<1>&", "subject": "s", "label": "1w", "days": 7, "date": "2020-01-01", "pit": 0.5,
                 "realised": 0.0, "in_test": True}] * 3
        stats = [{"variant": "v<1>&", "subject": "s", "label": "1w", "days": 7, "n_all": 3, "stride": 1, "n": 3,
                  "ad_p": float("nan"), "light": "not_tested"}]
        ET.fromstring(rb.histogram_svg("v<1>&", pits, stats))
        ET.fromstring(rb.qq_svg("v<1>&", pits, stats))


class ReportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_dir(self.tmp.name)
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def run_main(self):
        with contextlib.redirect_stdout(io.StringIO()):
            return rb.main([str(self.dir)])

    def test_main_writes_all_outputs(self):
        self.assertEqual(self.run_main(), 0)
        for name in ("backtest_pit_hist_rn_drift.svg", "backtest_pit_hist_no_drift.svg", "backtest_qq_rn_drift.svg",
                     "backtest_qq_no_drift.svg", "backtest_report.md"):
            self.assertTrue((self.dir / name).exists(), name)
        for name in ("backtest_pit_hist_rn_drift.svg", "backtest_qq_no_drift.svg"):
            ET.parse(self.dir / name)
        self.assertNotIn(b"\r", (self.dir / "backtest_report.md").read_bytes())

    def test_report_content(self):
        self.run_main()
        text = (self.dir / "backtest_report.md").read_text(encoding="utf-8")
        for heading in ("## Traffic lights", "## Scores", "## Observations per horizon", "## Exceedances",
                        "## PIT shape", "## Forecast dates with extreme PITs", "## Fit status", "## Method"):
            self.assertIn(heading, text)
        self.assertIn("| G 0.500 | R 0.003 |", text)         # traffic light cells: light letter and AD p
        self.assertIn("receiver PIT = 1 - payer PIT".lower(), text.lower())
        # scores: 2 reds and 2 greens per variant -> score 4 (the not_tested row counts for nothing)
        self.assertIn("| rn_drift | 2 | 0 | 2 | 4 |", text)
        # extreme PITs of the one crafted combination show up under their year and direction
        self.assertIn("### risk-neutral drift (RnDrift)", text)
        self.assertRegex(text, r"\| 200\d \| \d+ \| \d+ \| \d+ \| .*L\d")
        # fit summary
        self.assertIn("| max_iter | 1 |", text)
        self.assertIn("| stalled | 1 |", text)
        self.assertIn("Failed fits (date skipped): 1 of 4.", text)
        # edge counts: rho < -0.99 (2 fits), vol >= 0.199 (2: sigma = 0.2), a >= 4.95 (1: the stalled fit with a = 4.99)
        self.assertIn("| stalled | 1 | 0.0250 | 0.0250 | 1 | 1 | 1 |", text)
        self.assertIn("All fits: rho < -0.99 2, vol >= 0.199 2, a >= 4.95 1 of 3.", text)
        # saturated swap PITs: payer_5y 1w has 2 saturated rows per variant, the other payer cells none
        self.assertIn("## Saturated swap PITs", text)
        self.assertIn("| payer_5y | 2 / 40 | 0 / 40 |", text)
        self.assertIn("Total: 2 of 80 swap observations saturated.", text)

    def test_saturated_section_is_skipped_for_old_stats_files(self):
        stats = self.dir / "backtest_stats.csv"
        text = stats.read_text(encoding="utf-8")
        old = []
        for line in text.splitlines():
            if line.startswith("#"):
                old.append(line)
                continue
            cells = line.split(",")
            del cells[7]  # n_saturated
            old.append(",".join(cells))
        stats.write_text("\n".join(old) + "\n", encoding="utf-8")
        self.assertEqual(self.run_main(), 0)
        report =(self.dir / "backtest_report.md").read_text(encoding="utf-8")
        self.assertNotIn("Saturated swap PITs", report)

    def test_extreme_events_by_year(self):
        _, pits = rb.read_pits(self.dir / "backtest_pits.csv")
        ev = rb.extreme_events(pits)
        # rn_drift, the ODD subject, 1w: pit 0.004 and 0.005 (k = 0, 1) are low and 0.995 (k = N-1) high
        total_low = sum(c[0] for y in ev["rn_drift"].values() for c in y.values())
        total_high = sum(c[1] for y in ev["rn_drift"].values() for c in y.values())
        self.assertEqual(total_low, 2)
        self.assertEqual(total_high, 1)
        self.assertNotIn("no_drift", ev)  # all no_drift PITs lie in [0.0125, 0.9875]

    def test_usage_and_missing_files(self):
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(rb.main(["a", "b"]), 2)
            self.assertEqual(rb.main([str(self.dir / "nope")]), 1)


if __name__ == "__main__":
    unittest.main()
