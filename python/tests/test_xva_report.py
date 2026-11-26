"""Phase 5: python/run_xva_report.py turns the two ccr_xva_demo CSVs into a Markdown report (pure stdlib)."""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import run_xva_report as rx  # noqa: E402

HEADER = "netting_set,counterparty_curve,collateralised" + "".join(f",{m},{m}_se" for m in rx.MEASURES)


def summary_row(name, curve, coll, base, se):
    vals = [base * (k + 1) for k in range(len(rx.MEASURES))]
    cells = [name, curve, str(coll)]
    for v in vals:
        cells += [repr(v), repr(se)]
    return ",".join(cells)


SUMMARY = "\n".join([
    "# n_paths: 10000", "# rng: pseudo", "# rule: midpoint", "# funding_spread_bp: 100", "# cds_file: x.csv",
    HEADER,
    summary_row("A", "counterparty", 0, 1000.0, 12.5),
    summary_row("A_VM", "counterparty", 1, 100.0, 1.5),
    summary_row("TOTAL", "-", 0, 1100.0, 13.0),
]) + "\n"

CS01 = "\n".join([
    "# n_paths: 10000",
    "netting_set,counterparty_curve,tenor_years,cva_cs01,bcva_cs01,bdva_cs01",
    "A,counterparty,0.5,1.5,1.25,-0.5",
    "A,counterparty,10,2000.25,1900.5,300",
    "A,counterparty,parallel,2100,2000,310",
    "A_VM,counterparty,parallel,600,590,200",
]) + "\n"


class XvaReport(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)
        (self.dir / "xva_summary.csv").write_text(SUMMARY, encoding="utf-8")
        (self.dir / "xva_cs01.csv").write_text(CS01, encoding="utf-8")

    def tearDown(self):
        self._tmp.cleanup()

    def test_read_summary_parses_meta_and_numbers(self):
        meta, rows = rx.read_summary(self.dir / "xva_summary.csv")
        self.assertEqual(meta["n_paths"], "10000")
        self.assertEqual(meta["rule"], "midpoint")
        self.assertEqual([r["netting_set"] for r in rows], ["A", "A_VM", "TOTAL"])
        self.assertFalse(rows[0]["collateralised"])
        self.assertTrue(rows[1]["collateralised"])
        self.assertEqual(rows[0]["cva"], 1000.0)
        self.assertEqual(rows[0]["total"], 7000.0)
        self.assertEqual(rows[1]["bcva_se"], 1.5)

    def test_read_cs01_keeps_parallel_row(self):
        _, rows = rx.read_cs01(self.dir / "xva_cs01.csv")
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[0]["tenor"], 0.5)
        self.assertEqual(rows[2]["tenor"], "parallel")
        self.assertEqual(rows[0]["bdva"], -0.5)

    def test_report_contains_tables_and_notes(self):
        smeta, summary = rx.read_summary(self.dir / "xva_summary.csv")
        _, cs01 = rx.read_cs01(self.dir / "xva_cs01.csv")
        md = rx.build_report(smeta, summary, cs01)
        self.assertTrue(md.startswith("# XVA report"))
        self.assertIn("n_paths = 10000", md)
        self.assertIn("| Netting set | Curve | CVA | DVA | BCVA | BDVA | FCA | FBA | Total |", md)
        self.assertIn("| A | counterparty | 1,000 +- 12 |", md)  # 12.5 rounds half to even in the f-string
        self.assertIn("| A_VM (CSA) |", md)
        self.assertIn("| TOTAL | - | 1,100 +- 13 |", md)
        self.assertIn("### A (curve: counterparty)", md)
        self.assertIn("| 0.5 | 1.50 | 1.25 | -0.50 |", md)
        self.assertIn("| 10 | 2,000.25 | 1,900.50 | 300.00 |", md)
        self.assertIn("| parallel | 2,100.00 | 2,000.00 | 310.00 |", md)
        self.assertIn("### A_VM", md)
        self.assertIn("wrong-way", md)
        self.assertIn("FBA", md)
        self.assertNotIn("\r", md)

    def test_money_formats_nan_standard_error(self):
        self.assertEqual(rx.money(1234567.4), "1,234,567")
        self.assertEqual(rx.money(5.0, float("nan")), "5 +- n/a")
        self.assertEqual(rx.money(-2500.6, 3.2), "-2,501 +- 3")

    def test_main_writes_report_into_the_given_directory(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(rx.main([str(self.dir)]), 0)
        report = self.dir / "xva_report.md"
        self.assertTrue(report.exists())
        self.assertIn("XVA report", report.read_text(encoding="utf-8"))
        self.assertIn("xva_report.md", out.getvalue())

    def test_main_errors(self):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(rx.main([str(self.dir / "nowhere")]), 1)
            self.assertEqual(rx.main(["a", "b"]), 2)
        (self.dir / "xva_cs01.csv").write_text("netting_set,tenor_years\nA,1\n", encoding="utf-8")
        with contextlib.redirect_stderr(err):
            self.assertEqual(rx.main([str(self.dir)]), 1)
        self.assertIn("missing column", err.getvalue())
        (self.dir / "xva_summary.csv").write_text("# only comments\n", encoding="utf-8")
        with contextlib.redirect_stderr(err):
            self.assertEqual(rx.main([str(self.dir)]), 1)
        self.assertIn("no data rows", err.getvalue())


if __name__ == "__main__":
    unittest.main()
