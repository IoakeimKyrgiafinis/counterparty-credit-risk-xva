"""Pure helpers of eris_curve.py (no network, no _ccr module needed)."""
import datetime as dt
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import eris_curve as ec  # noqa: E402


class FlatCurve:
    def __init__(self, r):
        self.r = r

    def df(self, t):
        return math.exp(-self.r * t)


class Helpers(unittest.TestCase):
    def test_names_and_urls(self):
        d = dt.date(2026, 11, 20)
        self.assertEqual(ec.dated_name(d), "Eris_20261120_EOD_DiscountFactors_SOFR.csv")
        self.assertEqual(ec.dated_url(d), "https://files.erisfutures.com/ftp/Eris_20261120_EOD_DiscountFactors_SOFR.csv")

    def test_weekdays(self):
        got = list(ec.weekdays(dt.date(2026, 11, 19), dt.date(2026, 11, 24)))  # Thu..Tue
        self.assertEqual(got, [dt.date(2026, 11, 19), dt.date(2026, 11, 20), dt.date(2026, 11, 23), dt.date(2026, 11, 24)])

    def test_par_rate_flat_curve(self):
        r = 0.04
        # On a flat continuous curve every annual-fixed par rate equals the annually compounded
        # rate e^r - 1 (geometric series in the annuity).
        for T in (1, 2, 5, 30):
            self.assertAlmostEqual(ec.par_rate(FlatCurve(r), T), math.exp(r) - 1, places=12)


if __name__ == "__main__":
    unittest.main()
