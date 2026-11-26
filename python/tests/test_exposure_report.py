"""Phase 3: portfolio_exposure_report binding and the plot_exposure.py SVG writer.

The binding tests need the compiled _ccr module (skipped when it is not built); the plot tests are pure stdlib.
"""
import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import ccr_download as dl  # noqa: E402
import plot_exposure as pe  # noqa: E402

try:
    CCR = dl.import_ccr()
    HAVE_BINDING = hasattr(CCR, "portfolio_exposure_report")
except Exception:  # noqa: BLE001  (module not built)
    CCR = None
    HAVE_BINDING = False

N = 1e6
RATE = 0.04


def make_model():
    curve = CCR.DiscountCurve.from_zero_rates([0.5, 1.0, 2.0, 5.0, 10.0, 30.0], [RATE] * 6)
    return curve, CCR.G2pp(curve, CCR.G2ppParams(0.6, 0.04, 0.012, 0.009, -0.75))


def swap(trade_id, ns, rate, payer=True, maturity=5.0, **kw):
    d = {"type": "swap", "trade_id": trade_id, "netting_set": ns, "notional": N, "payer": payer,
         "fixed_rate": rate, "maturity": maturity}
    d.update(kw)
    return d


def swaption(trade_id, ns, strike, payer=True, long=True, expiry=1.0, maturity=5.0, **kw):
    d = {"type": "swaption", "trade_id": trade_id, "netting_set": ns, "notional": N, "payer": payer,
         "long": long, "strike": strike, "expiry": expiry, "maturity": maturity}
    d.update(kw)
    return d


@unittest.skipUnless(HAVE_BINDING, "_ccr.portfolio_exposure_report not available (module not built)")
class PortfolioExposureReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curve, cls.model = make_model()

    def report(self, trades, **kw):
        kw.setdefault("n_paths", 2000)
        kw.setdefault("seed", 7)
        return CCR.portfolio_exposure_report(self.model, trades, **kw)

    def test_shape_and_internal_consistency(self):
        out = self.report([swap("S1", "A", 0.045), swap("S2", "B", 0.03, payer=False, maturity=3.0)],
                          antithetic=True)
        self.assertEqual(list(out), ["A", "B"])
        for ns in out.values():
            n = len(ns["times"])
            for key in ("ee", "ene", "dee", "dene", "mtm", "ee_se", "ene_se", "dee_se", "dene_se", "mtm_se", "eff_ee"):
                self.assertEqual(len(ns[key]), n, key)
            self.assertEqual(ns["quantiles"], [0.95, 0.99])
            for key in ("pfe", "pfe_lo", "pfe_hi"):
                self.assertEqual([len(r) for r in ns[key]], [n, n])
            self.assertTrue(ns["se_available"])
            self.assertTrue(ns["antithetic"])
            self.assertEqual(ns["n_paths"], 2000)
            self.assertTrue(all(e >= 0.0 for e in ns["ee"]))
            self.assertTrue(all(e <= 0.0 for e in ns["ene"]))
            self.assertTrue(all(ns["ee"][k] >= max(ns["mtm"][k], 0.0) - 1e-9 for k in range(n)))
            self.assertTrue(all(a <= b + 1e-12 for a, b in zip(ns["eff_ee"], ns["eff_ee"][1:])))
            self.assertTrue(all(lo <= v <= hi for lo, v, hi in zip(ns["pfe_lo"][0], ns["pfe"][0], ns["pfe_hi"][0])))
            self.assertTrue(all(a <= b for a, b in zip(ns["pfe"][0], ns["pfe"][1])))  # PFE99 >= PFE95
            reg = ns["regulatory"]
            self.assertGreaterEqual(reg["eepe"], reg["epe"])
            self.assertAlmostEqual(reg["ead"], 1.4 * reg["eepe"], delta=1e-9 * max(reg["eepe"], 1.0))
            self.assertEqual(reg["horizon"], min(1.0, reg["maturity"]))
            self.assertEqual(len(reg["peak_pfe"]), 2)
            self.assertIn(reg["peak_pfe_date"][0], ns["times"])
        self.assertEqual(out["A"]["regulatory"]["maturity"], 5.0)
        self.assertEqual(out["B"]["regulatory"]["maturity"], 3.0)
        self.assertEqual(out["B"]["ee"][out["B"]["times"].index(3.0)], 0.0)  # ex-coupon at maturity

    def test_matches_portfolio_exposure_for_a_long_swaption(self):
        # Up to its expiry a long swaption has V >= 0, so E[D max(V,0)] is exactly the mean discounted MtM of
        # portfolio_exposure (same seed, pseudo, no antithetic: the same paths). After the expiry an exercised
        # swaption carries the underlying swap, whose value can turn negative, so only dates <= 1.0 are compared.
        trades = [swaption("W", "A", 0.04, expiry=1.0)]
        rep = self.report(trades)["A"]
        base = CCR.portfolio_exposure(self.model, trades, n_paths=2000, seed=7)["A"]
        self.assertEqual(rep["times"], base["times"])
        n_pre = sum(1 for t in rep["times"] if t <= 1.0)
        self.assertGreater(n_pre, 10)
        for a, b in zip(rep["dee"][:n_pre], base["mean_discounted_mtm"][:n_pre]):
            self.assertAlmostEqual(a, b, delta=1e-9 * N)
        for a, b in zip(rep["mtm"][:n_pre], base["mean_mtm"][:n_pre]):
            self.assertAlmostEqual(a, b, delta=1e-9 * N)
        self.assertTrue(all(e == 0.0 for e in rep["ene"][:n_pre]))
        self.assertTrue(any(e < 0.0 for e in rep["ene"][n_pre:]))  # exercised swap legs can be out of the money

    def test_standard_error_flags(self):
        trades = [swap("S1", "A", 0.045)]
        single = self.report(trades, rng="sobol")["A"]
        self.assertFalse(single["se_available"])
        self.assertTrue(all(math.isnan(v) for v in single["ee_se"]))
        self.assertFalse(any(math.isnan(v) for v in single["ee"]))
        batches = self.report(trades, rng="sobol", replicates=5, n_paths=2000)["A"]
        self.assertTrue(batches["se_available"])
        self.assertEqual(batches["n_replicates"], 5)
        self.assertTrue(all(math.isfinite(v) for v in batches["ee_se"]))
        self.assertGreater(max(batches["ee_se"]), 0.0)
        pseudo = self.report(trades)["A"]
        self.assertTrue(pseudo["se_available"])
        self.assertTrue(all(v >= 0.0 for v in pseudo["dee_se"]))

    def test_options_pass_through(self):
        out = self.report([swap("S1", "A", 0.045)], quantiles=[0.9], alpha=1.0, horizon_cap=0.5)["A"]
        self.assertEqual(out["quantiles"], [0.9])
        self.assertEqual(len(out["pfe"]), 1)
        self.assertEqual(out["regulatory"]["alpha"], 1.0)
        self.assertEqual(out["regulatory"]["horizon"], 0.5)
        self.assertAlmostEqual(out["regulatory"]["ead"], out["regulatory"]["eepe"], delta=1e-12 * N)

    def test_bad_input_raises(self):
        good = [swap("S1", "A", 0.04)]
        for label, kw in {"bad rng": {"rng": "halton"}, "quantile 1": {"quantiles": [1.0]},
                          "no quantiles": {"quantiles": []}, "zero alpha": {"alpha": 0.0},
                          "odd antithetic": {"antithetic": True, "n_paths": 1001},
                          "pseudo with replicates": {"replicates": 4},
                          "sobol indivisible": {"rng": "sobol", "replicates": 7, "n_paths": 2000}}.items():
            with self.subTest(label):
                with self.assertRaises(ValueError):
                    self.report(good, **kw)
        with self.assertRaises(ValueError):
            self.report([])


def synthetic_csv(path):
    lines = [
        "# netting_set: TEST/1", "# n_paths: 100", "# rng: pseudo", "# antithetic: 1",
        "# EPE: 1500000", "# EEPE: 2000000", "# EAD: 2800000",
        "time,ee,ene,dee,dene,mtm,eff_ee,ee_se,ene_se,dee_se,dene_se,mtm_se,pfe_95,pfe_95_lo,pfe_95_hi,pfe_99,pfe_99_lo,pfe_99_hi",
    ]
    for i in range(6):
        t = i * 0.5
        ee = 1e6 * (1 + i)
        lines.append(",".join(str(v) for v in (t, ee, -0.5 * ee, 0.9 * ee, -0.4 * ee, 0.1 * ee, ee, 1e4, 1e4, 1e4, 1e4,
                                               1e4, 2.5 * ee, 2.3 * ee, 2.7 * ee, 3.5 * ee, 3.2 * ee, 3.9 * ee)))
    # A row whose standard errors are unavailable ("nan", as written for a single Sobol sequence).
    lines.append("3.0,6e6,-3e6,5.4e6,-2.4e6,6e5,6e6,nan,nan,nan,nan,nan,1.5e7,1.4e7,1.6e7,2.1e7,2e7,2.2e7")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


class PlotExposure(unittest.TestCase):
    def test_read_and_render_valid_svg(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "exposure_TEST_1.csv"
            synthetic_csv(p)
            meta, cols = pe.read_exposure_csv(p)
            self.assertEqual(meta["netting_set"], "TEST/1")
            self.assertEqual(float(meta["EAD"]), 2.8e6)
            self.assertEqual(len(cols["time"]), 7)
            self.assertAlmostEqual(cols["pfe_99"][4], 3.5 * 5e6, delta=1e-3)
            self.assertTrue(math.isnan(cols["ee_se"][-1]))
            svg = pe.render(meta, cols)
            root = ET.fromstring(svg)  # well-formed XML
            self.assertTrue(root.tag.endswith("svg"))
            text = " ".join(root.itertext())
            for label in ("EE", "ENE", "PFE 95%", "PFE 99%", "TEST/1", "EAD 2.80mm"):
                self.assertIn(label, text)
            self.assertEqual(svg.count("<path"), 4)

    def test_markup_in_metadata_is_escaped(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "exposure_TEST_1.csv"
            synthetic_csv(p)
            meta, cols = pe.read_exposure_csv(p)
            meta["netting_set"] = "A&B <x>"
            meta["rng"] = "sobol<1>&"
            root = ET.fromstring(pe.render(meta, cols, unit="m&m"))  # must stay well-formed
            text = " ".join(root.itertext())
            for raw in ("A&B <x>", "sobol<1>&", "exposure (m&m)"):
                self.assertIn(raw, text)

    def test_main_writes_svg_next_to_csv(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "exposure_TEST_1.csv"
            synthetic_csv(p)
            self.assertEqual(pe.main([str(p)]), 0)
            out = Path(d) / "exposure_TEST_1.svg"
            self.assertTrue(out.exists())
            ET.fromstring(out.read_text(encoding="utf-8"))

    def test_compare_renders_well_formed_svg_with_escaped_ids(self):
        with tempfile.TemporaryDirectory() as d:
            paths = []
            for i, ns in enumerate(("PLAIN", "VM & <desk>", "THR\"10'm")):
                p = Path(d) / f"collateral_{i}.csv"
                synthetic_csv(p)
                text = p.read_text(encoding="utf-8").replace("# netting_set: TEST/1", f"# netting_set: {ns}")
                if i:  # collateralised: the compare legend adds the MPoR from csa_lag
                    text = text.replace("# n_paths: 100", f"# collateralised: 1\n# csa_lag: {10 / 252}\n# n_paths: 100")
                p.write_text(text, encoding="utf-8")
                paths.append(p)
            runs = [pe.read_exposure_csv(p) for p in paths]
            svg = pe.render_compare(runs)
            root = ET.fromstring(svg)  # well-formed although the ids contain & and <
            text = " ".join(root.itertext())
            for raw in ("VM & <desk>", "THR\"10'm", "PLAIN", "MPoR 10d", "solid: EE, dashed: PFE 95%"):
                self.assertIn(raw, text)
            self.assertEqual(svg.count("<path"), 6)  # EE and PFE 95% of each of the three runs
            self.assertEqual(svg.count("stroke-dasharray"), 3)
            # command line: --compare with an explicit output file
            out = Path(d) / "cmp.svg"
            self.assertEqual(pe.main(["--compare", "-o", str(out)] + [str(p) for p in paths]), 0)
            ET.fromstring(out.read_text(encoding="utf-8"))
            # a CSV without the PFE 95% column cannot be compared
            bad = Path(d) / "collateral_bad.csv"
            bad.write_text("# netting_set: X\ntime,ee\n0,1\n1,2\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                pe.render_compare([pe.read_exposure_csv(bad)])
            with self.assertRaises(ValueError):
                pe.render_compare([])

    def test_bad_csv_raises(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "bad.csv"
            p.write_text("# netting_set: X\ntime,ee\n0,1,2\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                pe.read_exposure_csv(p)
            q = Path(d) / "empty.csv"
            q.write_text("# netting_set: X\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                pe.read_exposure_csv(q)


if __name__ == "__main__":
    unittest.main()
