"""FRED parsing and the rating x tenor proxy on synthetic numbers (no network)."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import fred_credit as fc  # noqa: E402

FIXTURES = Path(__file__).resolve().parent / "fixtures"
MIDS = [2.0, 4.0, 6.0, 8.5, 12.5, 20.0]


class Parsing(unittest.TestCase):
    def test_observation_date_header_with_gaps(self):
        s = fc.parse_fred_csv((FIXTURES / "fred_sample.csv").read_text())
        # "." and empty cells are missing and dropped
        self.assertEqual(s, {"2024-01-02": 1.00, "2024-01-04": 1.10, "2024-01-08": 1.25})

    def test_old_DATE_header(self):
        s = fc.parse_fred_csv("DATE,X\n2020-01-01,.\n2020-01-02,2.5\n")
        self.assertEqual(s, {"2020-01-02": 2.5})

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            fc.parse_fred_csv("")
        with self.assertRaises(ValueError):
            fc.parse_fred_csv("foo,bar\n1,2\n")
        with self.assertRaises(ValueError):
            fc.parse_fred_csv("DATE,X\n2020-01-01,abc\n")

    def test_common_date(self):
        a = {"2024-01-02": 1.0, "2024-01-03": 1.0, "2024-01-04": 1.0}
        b = {"2024-01-02": 1.0, "2024-01-04": 1.0}
        c = {"2024-01-02": 1.0, "2024-01-03": 1.0}
        self.assertEqual(fc.common_date({"a": a, "b": b, "c": c}), "2024-01-02")
        self.assertEqual(fc.common_date({"a": a, "b": b}), "2024-01-04")
        self.assertEqual(fc.common_date({"a": a, "b": b}, "2024-01-02"), "2024-01-02")
        with self.assertRaises(ValueError):
            fc.common_date({"a": a, "b": b}, "2024-01-03")
        with self.assertRaises(ValueError):
            fc.common_date({"a": {"2024-01-01": 1.0}, "b": {"2024-01-02": 1.0}})


class Proxy(unittest.TestCase):
    BUCKETS = [0.8, 1.0, 1.2, 1.4, 1.6, 2.0]  # percent, synthetic

    def test_bucket_interpolation_hand_numbers(self):
        def f(T):
            return fc.interp_bucket(T, self.BUCKETS, MIDS)
        self.assertAlmostEqual(f(0.5), 0.8)    # flat below 2y
        self.assertAlmostEqual(f(2.0), 0.8)
        self.assertAlmostEqual(f(3.0), 0.9)    # halfway 2y..4y
        self.assertAlmostEqual(f(5.0), 1.1)    # halfway 4y..6y
        self.assertAlmostEqual(f(7.0), 1.28)   # 6y..8.5y, w = 1/2.5
        self.assertAlmostEqual(f(10.0), 1.475) # 8.5y..12.5y, w = 1.5/4
        self.assertAlmostEqual(f(20.0), 2.0)
        self.assertAlmostEqual(f(25.0), 2.0)   # flat above 20y

    def test_proxy_formula_hand_numbers(self):
        # s_R(T) = OAS_R * OAS_bucket(T) / OAS_allIG with OAS_R = 1.5, all-IG = 1.25
        def p(T):
            return fc.proxy_spread(1.5, self.BUCKETS, 1.25, T)
        self.assertAlmostEqual(p(1.0), 1.5 * 0.8 / 1.25)     # 0.96
        self.assertAlmostEqual(p(3.0), 1.5 * 0.9 / 1.25)     # 1.08
        self.assertAlmostEqual(p(10.0), 1.5 * 1.475 / 1.25)  # 1.77
        # a flat bucket profile equal to all-IG reproduces the rating OAS at every tenor
        for T in (0.5, 3, 10, 30):
            self.assertAlmostEqual(fc.proxy_spread(1.5, [1.25] * 6, 1.25, T), 1.5)

    def test_non_positive_inputs_rejected(self):
        with self.assertRaises(ValueError):
            fc.proxy_spread(1.5, self.BUCKETS, 0.0, 5.0)
        with self.assertRaises(ValueError):
            fc.proxy_spread(1.5, [0.8, -1, 1, 1, 1, 1], 1.0, 5.0)

    def _series(self):
        s = {}
        vals = {"BBB": 1.5, "A": 0.9, "AAA": 0.4, "AA": 0.6, "BB": 3.0}
        for r, sid in fc.RATING_IDS.items():
            s[sid] = {"2024-01-02": vals[r] * 10, "2024-01-03": vals[r]}  # earlier date must be ignored
        s[fc.ALL_IG_ID] = {"2024-01-02": 9.0, "2024-01-03": 1.25}
        for (_label, sid, _mid), v in zip(fc.BUCKETS, self.BUCKETS):
            s[sid] = {"2024-01-02": 9.0, "2024-01-03": v}
        return s

    def test_build_rows_and_file_format(self):
        series = self._series()
        series[fc.ALL_IG_ID]["2024-01-04"] = 1.0  # newest date incomplete -> latest common date is 01-03
        date = fc.common_date(series)
        self.assertEqual(date, "2024-01-03")
        rows = fc.build_rows(series, date)
        self.assertEqual([r[0] for r in rows], ["counterparty"] * 7 + ["own"] * 7)
        self.assertEqual([r[1] for r in rows[:7]], [0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0])
        bbb = {T: bp for n, T, bp in rows if n == "counterparty"}
        own = {T: bp for n, T, bp in rows if n == "own"}
        # BBB: 1.5% * bucket / 1.25%, in bp (x100); hand numbers
        self.assertAlmostEqual(bbb[1.0], 96.0)
        self.assertAlmostEqual(bbb[3.0], 108.0)
        self.assertAlmostEqual(bbb[5.0], 132.0)
        self.assertAlmostEqual(bbb[7.0], 1.5 * 1.28 / 1.25 * 100)
        self.assertAlmostEqual(bbb[10.0], 177.0)
        for T in bbb:  # A: 0.9% -> ratio 0.9/1.5 of BBB at every tenor
            self.assertAlmostEqual(own[T], bbb[T] * 0.9 / 1.5)
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "out.csv"
            fc.write_rows(rows, p)
            with p.open() as fh:
                lines = list(csv.reader(fh))
        self.assertEqual(lines[0], ["name", "tenor_years", "par_spread_bp"])
        self.assertEqual(lines[1][:2], ["counterparty", "0.5"])
        self.assertEqual(len(lines), 15)
        self.assertEqual(float(lines[2][2]), 96.0)

    def test_series_ids(self):
        ids = fc.all_series_ids()
        self.assertEqual(len(ids), 12)
        self.assertEqual(len(set(ids)), 12)


if __name__ == "__main__":
    unittest.main()
