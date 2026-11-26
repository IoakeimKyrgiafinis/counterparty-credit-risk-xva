"""Treasury header normalisation, parsing and the two-year merge on synthetic fixtures."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import treasury_history as th  # noqa: E402

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class Headers(unittest.TestCase):
    def test_normalise(self):
        self.assertEqual(th.normalise_header("1 Mo"), "1M")
        self.assertEqual(th.normalise_header("10 Yr"), "10Y")
        self.assertEqual(th.normalise_header("30 Yr"), "30Y")
        self.assertEqual(th.normalise_header("6 Month"), "6M")
        self.assertIsNone(th.normalise_header("1.5 Month"))  # not in the merged output
        self.assertIsNone(th.normalise_header("Date"))


class ParseAndMerge(unittest.TestCase):
    def setUp(self):
        self.y1999 = th.parse_treasury_csv((FIXTURES / "treasury_1999_sample.csv").read_text())
        self.y2024 = th.parse_treasury_csv((FIXTURES / "treasury_2024_sample.csv").read_text())

    def test_parse_iso_dates_and_missing_tenors(self):
        self.assertEqual(set(self.y1999), {"1999-12-31", "1999-12-30", "1999-01-04"})
        self.assertEqual(self.y1999["1999-12-31"],
                         {"3M": "5.35", "6M": "5.84", "1Y": "5.98", "10Y": "6.44", "30Y": "6.55"})
        self.assertNotIn("20Y", self.y1999["1999-12-31"])  # tenor absent from the whole file
        d = self.y2024["2024-01-02"]
        self.assertNotIn("4M", d)  # empty cell = missing
        self.assertEqual(d["6M"], "5.30")
        self.assertEqual(len(d), 12)  # 14 columns - the ignored 1.5 Month - the empty 4 Mo
        self.assertEqual(len(self.y2024["2024-12-31"]), 13)

    def test_merge_sorted_ascending_with_empty_cells(self):
        rows = th.merge_years([self.y2024, self.y1999])  # input order must not matter
        self.assertEqual([r[0] for r in rows],
                         ["1999-01-04", "1999-12-30", "1999-12-31", "2024-01-02", "2024-12-31"])
        self.assertTrue(all(len(r) == 14 for r in rows))
        header = ["date"] + th.OUT_COLUMNS
        r = dict(zip(header, rows[2]))
        self.assertEqual((r["3M"], r["10Y"], r["30Y"]), ("5.35", "6.44", "6.55"))
        for c in ("1M", "2M", "4M", "2Y", "3Y", "5Y", "7Y", "20Y"):
            self.assertEqual(r[c], "", c)
        r24 = dict(zip(header, rows[3]))
        self.assertEqual(r24["4M"], "")
        self.assertEqual(r24["20Y"], "4.25")

    def test_duplicate_date_later_year_wins(self):
        a = {"2020-01-02": {"1Y": "1.00"}}
        b = {"2020-01-02": {"1Y": "2.00"}}
        self.assertEqual(th.merge_years([a, b])[0][th.OUT_COLUMNS.index("1Y") + 1], "2.00")

    def test_write_merged_roundtrip(self):
        rows = th.merge_years([self.y1999, self.y2024])
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "m.csv"
            th.write_merged(rows, p)
            with p.open() as fh:
                got = list(csv.reader(fh))
        self.assertEqual(got[0], ["date", "1M", "2M", "3M", "4M", "6M", "1Y", "2Y", "3Y", "5Y", "7Y", "10Y", "20Y", "30Y"])
        self.assertEqual(len(got), 6)
        self.assertEqual(got[1][0], "1999-01-04")

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            th.parse_treasury_csv("")
        with self.assertRaises(ValueError):
            th.parse_treasury_csv('Foo,"1 Yr"\n01/02/2020,1.0\n')
        with self.assertRaises(ValueError):
            th.parse_treasury_csv('Date,"1 Yr"\n2020-01-02,1.0\n')
        with self.assertRaises(ValueError):
            th.parse_treasury_csv('Date,"1 Yr"\n01/02/2020,abc\n')


if __name__ == "__main__":
    unittest.main()
