"""DTCC swaption pipeline on the synthetic fixture python/tests/fixtures/dtcc_sample.csv.

The fixture has the real file's 110 column names, synthetic numbers and deliberately bad rows. No
network: the curve is a flat continuously compounded 4% curve defined here. Tests needing the
compiled _ccr module (act365f, Bachelier implied vol) are skipped when it is not built.
"""
import datetime as dt
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import ccr_download as dl  # noqa: E402
import dtcc_swaptions as ds  # noqa: E402

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "dtcc_sample.csv"
TRADE_DATE = dt.date(2026, 3, 2)
RATE = 0.04

try:
    CCR = dl.import_ccr()
except Exception:  # noqa: BLE001  (module not built)
    CCR = None
needs_ccr = unittest.skipIf(CCR is None, "_ccr module not built")


class FlatCurve:
    def df(self, t):
        return math.exp(-RATE * t)


def flat_provider(d):
    return ds.CurveInfo(FlatCurve(), d, 60.0)


def run_fixture(**kw):
    rows = ds.read_rows(FIXTURE)
    return ds.process(CCR, rows, flat_provider, min_exec=dt.date(2026, 2, 27), max_exec=TRADE_DATE,
                      log=lambda *_: None, **kw)


def bachelier_call(F, K, sigma, T, A):
    s = sigma * math.sqrt(T)
    d = (F - K) / s
    Phi = 0.5 * (1.0 + math.erf(d / math.sqrt(2.0)))
    phi = math.exp(-0.5 * d * d) / math.sqrt(2.0 * math.pi)
    return A * ((F - K) * Phi + s * phi)


def bisect_vol(price, F, K, T, A, payer):
    """Independent implied normal vol: bisection on the closed form (put via parity)."""
    def f(sig):
        c = bachelier_call(F, K, sig, T, A)
        return (c if payer else c - A * (F - K)) - price
    lo, hi = 1e-8, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


class Parsing(unittest.TestCase):
    def test_amounts(self):
        self.assertEqual(ds.parse_amount("1,025,000"), (1025000.0, False))
        self.assertEqual(ds.parse_amount("250,000,000+"), (250e6, True))
        with self.assertRaises(ValueError):
            ds.parse_amount("")
        with self.assertRaises(ValueError):
            ds.parse_amount("abc")

    def test_strike_notations(self):
        self.assertAlmostEqual(ds.strike_to_decimal("0.0451", "3"), 0.0451)
        self.assertAlmostEqual(ds.strike_to_decimal("0.0451", ""), 0.0451)
        self.assertAlmostEqual(ds.strike_to_decimal("4.51", "2"), 0.0451)
        self.assertAlmostEqual(ds.strike_to_decimal("451", "4"), 0.0451)
        with self.assertRaises(ds.Drop):
            ds.strike_to_decimal("45", "1")
        with self.assertRaises(ValueError):
            ds.strike_to_decimal("", "3")

    def test_option_type(self):
        base = {ds.C_OPT_TYPE: "", ds.C_FISN: "NA/O Opt Epn OIS USD"}
        self.assertIsNone(ds.option_type_of(base))
        self.assertEqual(ds.option_type_of({**base, ds.C_OPT_TYPE: "CALL"}), "payer")
        self.assertEqual(ds.option_type_of({**base, ds.C_OPT_TYPE: "PUTO"}), "receiver")
        self.assertEqual(ds.option_type_of({**base, ds.C_OPT_TYPE: "PUT"}), "receiver")
        self.assertIsNone(ds.option_type_of({**base, ds.C_OPT_TYPE: "STRADDLE"}))
        self.assertEqual(ds.option_type_of({**base, ds.C_FISN: "NA/O Call Epn OIS USD"}), "payer")
        self.assertEqual(ds.option_type_of({**base, ds.C_FISN: "NA/O P Epn OIS USD"}), "receiver")

    def test_tenor_rounding(self):
        self.assertEqual(ds.tenor_years(9.97), (10.0, 10))
        self.assertEqual(ds.tenor_years(5.04), (5.0, 5))
        self.assertEqual(ds.tenor_years(5.3), (5.3, 5))

    def test_premium_normalisation(self):
        row = {ds.C_PREMIUM: "1,500,000", ds.C_PREMIUM_CCY: "USD", ds.C_PRICE: "", ds.C_PRICE_NOTATION: ""}
        v, fwd, kind = ds.premium_per_notional(row, 100e6, TRADE_DATE, None)
        self.assertEqual((v, fwd, kind), (0.015, False, "cash_amount"))
        for notation, text, kind, expect in (("4", "150", "quote_bp", 0.015), ("2", "1.5", "quote_percent", 0.015),
                                             ("3", "0.015", "quote_decimal", 0.015)):
            r = {**row, ds.C_PREMIUM: "", ds.C_PRICE: text, ds.C_PRICE_NOTATION: notation}
            v, fwd, k = ds.premium_per_notional(r, 100e6, TRADE_DATE, None)
            self.assertAlmostEqual(v, expect)
            self.assertEqual(k, kind)
        with self.assertRaises(ds.Drop):  # not USD
            ds.premium_per_notional({**row, ds.C_PREMIUM_CCY: "EUR"}, 100e6, TRADE_DATE, None)
        with self.assertRaises(ds.Drop):  # 30% of notional
            ds.premium_per_notional({**row, ds.C_PREMIUM: "30,000,000"}, 100e6, TRADE_DATE, None)
        with self.assertRaises(ds.Drop):  # zero
            ds.premium_per_notional({**row, ds.C_PREMIUM: "0"}, 100e6, TRADE_DATE, None)

    def test_forward_premium_is_discounted(self):
        col = ds.PREMIUM_DATE_COLUMNS[0]
        row = {ds.C_PREMIUM: "1,500,000", ds.C_PREMIUM_CCY: "USD", ds.C_PRICE: "", ds.C_PRICE_NOTATION: ""}
        pay = TRADE_DATE + dt.timedelta(days=30)
        v, fwd, _ = ds.premium_per_notional({**row, col: pay.isoformat()}, 100e6, TRADE_DATE, lambda d: 0.99)
        self.assertTrue(fwd)
        self.assertAlmostEqual(v, 0.015 * 0.99)
        near = (TRADE_DATE + dt.timedelta(days=7)).isoformat()  # within the 7-day spot window
        v, fwd, _ = ds.premium_per_notional({**row, col: near}, 100e6, TRADE_DATE, lambda d: 0.99)
        self.assertFalse(fwd)
        self.assertAlmostEqual(v, 0.015)


class Bucketing(unittest.TestCase):
    def test_weighted_median_hand_examples(self):
        # total weight 4, half = 2: cumulative 1, 2 -> the 2nd value (smallest with cum >= 50%)
        self.assertEqual(ds.weighted_median([30, 10, 20, 40], [1, 1, 1, 1]), 20)
        # ties: two trades at 20 carry 2 of 3 -> 20
        self.assertEqual(ds.weighted_median([20, 20, 50], [1, 1, 1]), 20)
        # exactly 50% on the lower value -> the lower value is taken
        self.assertEqual(ds.weighted_median([10, 20], [1, 1]), 10)
        # notional weights: 30 carries 3 of 5
        self.assertEqual(ds.weighted_median([10, 20, 30], [1, 1, 3]), 30)
        # single trade
        self.assertEqual(ds.weighted_median([77.5], [123.0]), 77.5)
        # unsorted input, heavy weight on the lowest value
        self.assertEqual(ds.weighted_median([90, 60, 70], [1, 10, 1]), 60)
        with self.assertRaises(ValueError):
            ds.weighted_median([], [])

    def test_bucket_assignment(self):
        eb = ds.assign_expiry_bucket
        self.assertEqual(eb(1.1), 1)
        self.assertEqual(eb(1.25), 1)       # |0.25| <= max(min(0.25, 1/3), 0.15)
        self.assertIsNone(eb(1.4))          # between 1 and 2 but not within tolerance of either
        self.assertEqual(eb(2.5 - 0.3), 2)  # 0.3 <= 0.3 (0.15 * 2)
        self.assertEqual(eb(10.9), 10)      # 1.5 = 0.15 * 10
        self.assertIsNone(eb(12.0))
        # short expiries: 3m bucket +-1m, 6m bucket +-2m, nothing between 8m and 9m
        self.assertEqual(eb(0.24), 0.25)    # a 3m swaption traded a few days ago
        self.assertEqual(eb(0.17), 0.25)    # |0.08| <= 1/12
        self.assertIsNone(eb(0.15))         # 0.1 > 1/12 (and further from 0.5)
        self.assertEqual(eb(0.36), 0.5)     # inside the 6m window (0.14 <= 1/6), outside 3m (0.11 > 1/12)
        self.assertEqual(eb(0.5), 0.5)
        self.assertEqual(eb(0.66), 0.5)     # 0.16 <= 1/6
        self.assertIsNone(eb(0.70))         # 0.20 > 1/6 from 6m, 0.30 > 0.25 from 1y
        self.assertEqual(eb(0.76), 1)       # 0.24 <= 0.25
        # the tolerance windows of adjacent buckets never overlap
        bs = ds.EXPIRY_BUCKETS
        for lo, hi in zip(bs, bs[1:]):
            self.assertLessEqual(lo + ds.expiry_tolerance(lo), hi - ds.expiry_tolerance(hi) + 1e-12)
        tb = lambda x: ds.assign_bucket(x, ds.TENOR_BUCKETS, 0.5, 0.0)  # noqa: E731
        self.assertEqual(tb(4.6), 5)
        self.assertIsNone(tb(3.5 + 0.2))  # 3.7: 1.3 from 5, 1.7 from 2 -> dropped
        self.assertEqual(tb(10.4), 10)

    def test_grid_and_empty_bucket(self):
        def tr(e, n, vol, notional):
            return {"expiry_bucket": e, "tenor_bucket": n, "normal_vol_bp": vol, "notional": notional}
        trades = [tr(1, 10, 100.0, 1.0), tr(1, 10, 120.0, 1.0), tr(1, 10, 140.0, 3.0), tr(5, 2, 90.0, 5.0),
                  {"expiry_bucket": None, "tenor_bucket": 5, "normal_vol_bp": 1.0, "notional": 1.0}]
        grid = ds.bucket_grid(trades)
        self.assertEqual(len(grid), 32)
        cell = {(e, n): (m, c, nt) for e, n, m, c, nt in grid}
        self.assertEqual(cell[(1, 10)], (140.0, 3, 5.0))
        self.assertEqual(cell[(5, 2)], (90.0, 1, 5.0))
        self.assertEqual(cell[(2, 2)], (None, 0, 0))
        self.assertEqual(sum(1 for m, _, _ in cell.values() if m is not None), 2)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "grid.csv"
            ds.write_grid(p, grid)
            lines = p.read_text().splitlines()
        self.assertEqual(lines[0], "expiry_years,tenor_years,normal_vol_bp,count")
        self.assertEqual(len(lines), 33)  # header + 32 cells
        self.assertIn("1,10,140.0000,3", lines)
        self.assertIn("2,2,,0", lines)

    def test_svg_written(self):
        grid = ds.bucket_grid([{"expiry_bucket": 2, "tenor_bucket": 5, "normal_vol_bp": 100.0, "notional": 1.0}])
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "v.svg"
            ds.write_svg(p, grid, "t")
            text = p.read_text()
        self.assertTrue(text.startswith("<svg") and text.rstrip().endswith("</svg>"))
        self.assertEqual(text.count("<circle"), 1 + 4)  # one data dot + four legend dots


@needs_ccr
class FixturePipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = run_fixture()
        cls.by_id = {t["dissem_id"]: t for t in cls.res["priced"]}

    def test_only_valid_rows_survive(self):
        self.assertEqual(set(self.by_id), {"1001", "1002", "1003", "1004", "3002"})

    def test_step_counts(self):
        steps = {s[0].split()[0]: s for s in self.res["report"].steps}
        self.assertEqual((steps["0"][1], steps["0"][2]), (16, 16))
        self.assertEqual(steps["a"][2], 13)   # EUR, CME Term and Bermudan rows leave
        self.assertEqual(steps["b"][2], 9)    # EROR + its original (2), CORR's original, TERM row leave
        self.assertEqual(steps["c"][2], 8)    # package leg
        self.assertEqual(steps["d"][2], 7)    # missing premium
        self.assertEqual(steps["e"][2], 6)    # premium 30% of notional
        self.assertEqual(steps["f"][2], 5)    # unknown option type
        self.assertEqual(steps["g"][2], 5)
        for s in self.res["report"].steps:
            self.assertGreaterEqual(s[1], s[2])

    def test_eror_and_original_removed_corr_replaces_original(self):
        self.assertNotIn("2001", self.by_id)
        self.assertNotIn("2002", self.by_id)
        self.assertNotIn("3001", self.by_id)
        t = self.by_id["3002"]
        self.assertEqual(t["action"], "CORR")
        self.assertAlmostEqual(t["price"], 0.025)

    def test_termination_row_does_not_drop_original_trade(self):
        self.assertIn("1001", self.by_id)
        self.assertNotIn("4007", self.by_id)

    def test_normalised_fields(self):
        b = self.by_id
        self.assertAlmostEqual(b["1001"]["price"], 0.03)
        self.assertEqual(b["1001"]["option_type"], "payer")
        self.assertEqual(b["1002"]["option_type"], "receiver")
        self.assertAlmostEqual(b["1002"]["strike"], 0.0425)       # percent notation
        self.assertAlmostEqual(b["1003"]["strike"], 0.04)         # bp notation
        self.assertAlmostEqual(b["1003"]["price"], 0.012)         # premium quoted in bp
        self.assertEqual(b["1003"]["premium_kind"], "quote_bp")
        self.assertTrue(b["1004"]["capped"])
        self.assertEqual(b["1004"]["notional"], 250e6)
        self.assertFalse(b["1001"]["capped"])
        self.assertAlmostEqual(b["1001"]["tenor"], 10.0)
        self.assertAlmostEqual(b["1003"]["tenor"], 5.0)
        self.assertEqual(b["1001"]["settlement"], "unknown")  # Delivery Type empty in the fixture

    def test_implied_vol_matches_hand_computation(self):
        t = self.by_id["1001"]
        T = (dt.date(2027, 3, 2) - TRADE_DATE).days / 365.0
        self.assertAlmostEqual(t["T_e"], T, places=14)
        A = sum(math.exp(-RATE * (T + i)) for i in range(1, 11))
        F = (math.exp(-RATE * T) - math.exp(-RATE * (T + 10))) / A
        self.assertAlmostEqual(t["annuity"], A, places=12)
        self.assertAlmostEqual(t["forward"], F, places=14)
        vol = bisect_vol(0.03, F, 0.04, T, A, payer=True)
        self.assertAlmostEqual(t["normal_vol_bp"], vol * 1e4, delta=1e-6)
        self.assertTrue(50.0 < t["normal_vol_bp"] < 200.0)

    def test_receiver_implied_vol_matches_hand_computation(self):
        t = self.by_id["1002"]
        T = (dt.date(2027, 3, 2) - TRADE_DATE).days / 365.0
        A = sum(math.exp(-RATE * (T + i)) for i in range(1, 11))
        F = (math.exp(-RATE * T) - math.exp(-RATE * (T + 10))) / A
        vol = bisect_vol(0.02, F, 0.0425, T, A, payer=False)
        self.assertAlmostEqual(t["normal_vol_bp"], vol * 1e4, delta=1e-6)

    def test_buckets_and_weighted_median(self):
        cells = {(e, n): (m, c) for e, n, m, c, _ in self.res["grid"]}
        # 1001, 1002, 3002 are 1y10y; 1003 is 1y5y; 1004 is 2y5y (all within 25 bp of F = 4.08%)
        self.assertEqual(cells[(1, 10)][1], 3)
        self.assertEqual(cells[(1, 5)][1], 1)
        self.assertEqual(cells[(2, 5)][1], 1)
        vols = sorted(self.by_id[i]["normal_vol_bp"] for i in ("1001", "1002", "3002"))
        # equal 100m notionals: weighted median = 2nd of 3 sorted vols
        self.assertAlmostEqual(cells[(1, 10)][0], vols[1])
        self.assertIsNone(cells[(3, 2)][0])
        self.assertEqual(cells[(3, 2)][1], 0)

    def test_atm_filter(self):
        narrow = run_fixture(atm_bp=1.0)
        self.assertLess(len(narrow["kept"]), len(self.res["kept"]))

    def test_intrinsic_check_reports_both_mappings(self):
        out = self.res["intrinsic"]
        self.assertEqual(set(out), {"CALL=payer (decided)", "CALL=receiver (swapped)"})
        for n_itm, n_below in out.values():
            self.assertLessEqual(n_below, n_itm)


def make_row(ident, *, orig="", action="NEWT", event="TRAD", call=True, premium="3,000,000", strike="0.04",
             notional="100,000,000"):
    """A fixture-style row (copy of fixture row 1001) with the fields the lifecycle / slice / straddle tests vary."""
    r = dict(ds.read_rows(FIXTURE)[0])
    r.update({ds.C_ID: str(ident), ds.C_ORIG: str(orig), ds.C_ACTION: action, ds.C_EVENT: event,
              ds.C_FISN: "NA/O Call Epn OIS USD" if call else "NA/O P Epn OIS USD", ds.C_PREMIUM: premium,
              ds.C_STRIKE: strike, ds.C_NOTIONAL: notional})
    return r


def run_rows(rows, **kw):
    return ds.process(CCR, rows, flat_provider, min_exec=dt.date(2026, 2, 27), max_exec=TRADE_DATE,
                      log=lambda *_: None, **kw)


def step_of(res, key):
    return next(s for s in res["report"].steps if s[0].split()[0] == key)


def flat_curve_FAT(T=1.0, n=10):
    A = sum(math.exp(-RATE * (T + i)) for i in range(1, n + 1))
    F = (math.exp(-RATE * T) - math.exp(-RATE * (T + n))) / A
    return F, A


@needs_ccr
class LifecycleChains(unittest.TestCase):
    def test_corrections_of_a_novation_are_dropped(self):
        # CORR rows have an EMPTY event type: the NOVA sits on the root only
        rows = [make_row(5001, event="NOVA"), make_row(5002, orig=5001, action="CORR", event=""),
                make_row(5003, orig=5001, action="CORR", event=""), make_row(5004)]
        res = run_rows(rows)
        self.assertEqual({t["dissem_id"] for t in res["priced"]}, {"5004"})
        _, before, after, reasons = step_of(res, "b")
        self.assertEqual((before, after), (4, 1))
        lifecycle = {k: v for k, v in reasons.items() if k.startswith("lifecycle chain")}
        self.assertEqual(sum(lifecycle.values()), 3)
        self.assertIn("NOVA", next(iter(lifecycle)))

    def test_ordinary_correction_chain_is_kept(self):
        rows = [make_row(5101), make_row(5102, orig=5101, action="CORR", event="", premium="2,500,000")]
        res = run_rows(rows)
        self.assertEqual({t["dissem_id"] for t in res["priced"]}, {"5102"})


@needs_ccr
class SliceCollapse(unittest.TestCase):
    def test_identical_slices_become_one_trade(self):
        rows = [make_row(6001, notional="50,000,000", premium="1,500,000"),
                make_row(6002, notional="30,000,000", premium="900,000"),
                make_row(6003, notional="20,000,000", premium="600,000"),
                make_row(6004, premium="2,000,000")]   # different premium per notional: stays separate
        res = run_rows(rows)
        self.assertEqual(len(res["priced"]), 2)
        merged = next(t for t in res["priced"] if t["dissem_id"] == "6001")
        self.assertEqual(merged["notional"], 100e6)
        self.assertEqual(merged["n_rows"], 3)
        _, before, after, reasons = step_of(res, "g2")
        self.assertEqual((before, after), (4, 2))
        self.assertEqual(sum(reasons.values()), 2)
        self.assertEqual(res["slices_collapsed"], 2)
        cell = {(e, n): (m, c, nt) for e, n, m, c, nt in res["grid"]}[(1, 10)]
        self.assertEqual(cell[1], 2)          # two trades, not four rows
        self.assertEqual(cell[2], 200e6)      # weighted by the summed notionals

    def test_slices_are_weighted_by_summed_notional(self):
        slices = [make_row(6101 + i, notional="50,000,000", premium="1,500,000") for i in range(3)]
        other = make_row(6110, notional="100,000,000", premium="2,000,000")
        res = run_rows(slices + [other])
        vols = sorted(t["normal_vol_bp"] for t in res["priced"])
        cell = {(e, n): m for e, n, m, c, nt in res["grid"]}[(1, 10)]
        self.assertAlmostEqual(cell, vols[1])  # the 150m slice-trade (3% premium = higher vol) holds 60% of the weight


@needs_ccr
class Straddles(unittest.TestCase):
    K = 0.043
    SIGMA_BP = 90.0

    def leg_premium(self, notional=100e6):
        """Cash premium of ONE leg of a straddle priced at SIGMA_BP (half of payer + receiver)."""
        F, A = flat_curve_FAT()
        call = bachelier_call(F, self.K, self.SIGMA_BP * 1e-4, 1.0, A)
        total = 2.0 * call - A * (F - self.K)
        return f"{0.5 * total * notional:.2f}"

    def test_pair_is_one_straddle_with_recovered_vol(self):
        prem = self.leg_premium()
        rows = [make_row(7001, call=True, premium=prem, strike="0.043"),
                make_row(7002, call=False, premium=prem, strike="0.043")]
        res = run_rows(rows)
        self.assertEqual(len(res["priced"]), 1)
        t = res["priced"][0]
        self.assertEqual(t["option_type"], "STRADDLE")
        self.assertEqual(t["notional"], 100e6)
        self.assertAlmostEqual(t["normal_vol_bp"], self.SIGMA_BP, delta=1e-6)
        self.assertEqual(res["straddle_pairs"], 1)
        _, before, after, reasons = step_of(res, "g3")
        self.assertEqual((before, after), (2, 1))
        cell = {(e, n): (m, c) for e, n, m, c, _ in res["grid"]}[(1, 10)]
        self.assertEqual(cell[1], 1)
        self.assertAlmostEqual(cell[0], self.SIGMA_BP, delta=1e-6)

    def test_pairing_runs_after_slice_collapse(self):
        prem = self.leg_premium(50e6)
        rows = [make_row(7101, call=True, premium=prem, strike="0.043", notional="50,000,000"),
                make_row(7102, call=True, premium=prem, strike="0.043", notional="50,000,000"),
                make_row(7103, call=False, premium=prem, strike="0.043", notional="50,000,000"),
                make_row(7104, call=False, premium=prem, strike="0.043", notional="50,000,000")]
        res = run_rows(rows)
        self.assertEqual(len(res["priced"]), 1)
        t = res["priced"][0]
        self.assertEqual((t["option_type"], t["notional"], t["n_rows"]), ("STRADDLE", 100e6, 4))
        self.assertAlmostEqual(t["normal_vol_bp"], self.SIGMA_BP, delta=1e-6)

    def test_pair_with_itm_leg_below_intrinsic_is_still_paired(self):
        # 100 bp in-the-money for the payer: half the straddle premium is BELOW the payer's intrinsic
        # A (F - K), so a per-leg vol inversion fails. Pairing must happen before that failure drops
        # the leg; otherwise the receiver leg would survive alone priced at half a straddle.
        F, A = flat_curve_FAT()
        K = F - 0.01
        call = bachelier_call(F, K, self.SIGMA_BP * 1e-4, 1.0, A)
        leg = 0.5 * (2.0 * call - A * (F - K))
        self.assertLess(leg, A * (F - K))  # the premise: the ITM leg alone is below intrinsic
        prem = f"{leg * 100e6:.2f}"
        k = f"{K:.8f}"
        rows = [make_row(7401, call=True, premium=prem, strike=k), make_row(7402, call=False, premium=prem, strike=k)]
        res = run_rows(rows)
        self.assertEqual(res["straddle_pairs"], 1)
        self.assertEqual([t["option_type"] for t in res["priced"]], ["STRADDLE"])
        self.assertAlmostEqual(res["priced"][0]["normal_vol_bp"], self.SIGMA_BP, delta=1e-4)  # strike rounded to 1e-8
        # the option-type check counts vanilla trades only, so the straddle leg is no violation
        self.assertEqual(res["intrinsic"]["CALL=payer (decided)"], (0, 0))

    def test_unpaired_vanilla_below_intrinsic_is_dropped_at_g4(self):
        F, A = flat_curve_FAT()
        K = F - 0.01
        prem = f"{0.5 * A * (F - K) * 100e6:.2f}"  # half of intrinsic: no vol exists
        res = run_rows([make_row(7501, call=True, premium=prem, strike=f"{K:.8f}")])
        self.assertEqual(res["priced"], [])
        _, before, after, reasons = step_of(res, "g4")
        self.assertEqual((before, after), (1, 0))
        self.assertEqual(res["intrinsic"]["CALL=payer (decided)"], (1, 1))

    def test_unequal_premium_legs_are_not_paired(self):
        rows = [make_row(7201, call=True, premium="3,000,000", strike="0.043"),
                make_row(7202, call=False, premium="2,000,000", strike="0.043")]
        res = run_rows(rows)
        self.assertEqual(res["straddle_pairs"], 0)
        self.assertEqual(sorted(t["option_type"] for t in res["priced"]), ["payer", "receiver"])

    def test_straddle_vs_vanilla_diagnostic(self):
        prem = self.leg_premium()
        rows = [make_row(7301, call=True, premium=prem, strike="0.043"),
                make_row(7302, call=False, premium=prem, strike="0.043"),
                make_row(7303, call=True, premium="2,000,000", strike="0.043")]
        res = run_rows(rows)
        diag = ds.straddle_vs_vanilla(res["kept"])
        self.assertEqual(len(diag), 1)
        e, n, sv, ns, vv, nv = diag[0]
        self.assertEqual((e, n, ns, nv), (1, 10, 1, 1))
        self.assertAlmostEqual(sv, self.SIGMA_BP, delta=1e-6)


@needs_ccr
class VolBand(unittest.TestCase):
    def test_implausible_premium_is_dropped_only_with_the_band(self):
        F, A = flat_curve_FAT()
        good = [make_row(7600 + i, call=True, strike="0.043",
                         premium=f"{bachelier_call(F, 0.043, v * 1e-4, 1.0, A) * 100e6:.2f}")
                for i, v in enumerate((90.0, 100.0, 110.0))]
        # premium 15x too small for an ATM option: a ~7 bp "vol"
        bad = make_row(7699, call=True, strike="0.043",
                       premium=f"{bachelier_call(F, 0.043, 7e-4, 1.0, A) * 100e6:.2f}")
        off = run_rows(good + [bad])
        self.assertEqual(len(off["kept"]), 4)
        on = run_rows(good + [bad], vol_band=2.0)
        self.assertEqual(sorted(round(t["normal_vol_bp"]) for t in on["kept"]), [90, 100, 110])
        _, before, after, _ = step_of(on, "i2")
        self.assertEqual((before, after), (4, 3))
        cell = {(e, n): (m, c) for e, n, m, c, _ in on["grid"]}[(1, 10)]
        self.assertEqual(cell[1], 3)
        self.assertAlmostEqual(cell[0], 100.0, delta=1e-6)  # equal notionals: plain median
        with self.assertRaises(ValueError):
            run_rows(good, vol_band=0.5)


class MappingGuard(unittest.TestCase):
    def v(self, decided, swapped):
        return ds.mapping_verdict({"CALL=payer (decided)": decided, "CALL=receiver (swapped)": swapped})

    def test_clearly_better_mapping_passes_with_warning_when_noisy(self):
        stop, msg = self.v((312, 90), (446, 216))  # 20-day Nov 2026: 29% vs 48%
        self.assertFalse(stop)
        self.assertTrue(msg.startswith("WARNING"))
        self.assertEqual(self.v((147, 20), (219, 49)), (False, ""))  # 5-day: 14% vs 22%, quiet

    def test_mapping_not_clearly_better_stops(self):
        stop, msg = self.v((100, 40), (100, 50))  # 40% >= 0.75 * 50%
        self.assertTrue(stop)
        self.assertTrue(msg.startswith("STOP"))
        self.assertTrue(self.v((100, 30), (100, 10))[0])  # swapped mapping fits better: stop

    def test_no_itm_trades_is_quiet(self):
        self.assertEqual(self.v((0, 0), (0, 0)), (False, ""))


class MinCount(unittest.TestCase):
    def test_cells_below_min_count_have_no_vol_but_keep_count(self):
        def tr(e, n, vol):
            return {"expiry_bucket": e, "tenor_bucket": n, "normal_vol_bp": vol, "notional": 1.0}
        trades = [tr(1, 10, 100.0), tr(1, 10, 120.0), tr(1, 10, 140.0), tr(5, 2, 90.0)]
        cell = {(e, n): (m, c) for e, n, m, c, _ in ds.bucket_grid(trades, min_count=2)}
        self.assertEqual(cell[(1, 10)], (120.0, 3))
        self.assertEqual(cell[(5, 2)], (None, 1))
        self.assertEqual(cell[(2, 2)], (None, 0))
        default = {(e, n): m for e, n, m, _, _ in ds.bucket_grid(trades)}
        self.assertEqual(default[(5, 2)], 90.0)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "g.csv"
            ds.write_grid(p, ds.bucket_grid(trades, min_count=2))
            self.assertIn("5,2,,1", p.read_text().splitlines())


class Download(unittest.TestCase):
    def test_names_and_weekdays(self):
        self.assertEqual(ds.file_name(dt.date(2026, 11, 20)), "CFTC_CUMULATIVE_RATES_2026_11_20")
        got = list(ds.previous_weekdays(dt.date(2026, 11, 20), 5))
        self.assertEqual(got, [dt.date(2026, 11, 20), dt.date(2026, 11, 19), dt.date(2026, 11, 18),
                               dt.date(2026, 11, 17), dt.date(2026, 11, 16)])
        got = list(ds.previous_weekdays(dt.date(2026, 11, 16), 3))  # Monday: skips the weekend
        self.assertEqual(got, [dt.date(2026, 11, 16), dt.date(2026, 11, 13), dt.date(2026, 11, 12)])

    def test_url_is_allowed(self):
        self.assertTrue(ds.BASE_URL.startswith("https://pddata.dtcc.com/"))
        dl.check_url(ds.BASE_URL + ds.file_name(dt.date(2026, 11, 20)) + ".zip")


if __name__ == "__main__":
    unittest.main()
