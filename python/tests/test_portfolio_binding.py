"""portfolio_exposure binding: dict portfolio -> per netting set mean MtM / mean discounted MtM.

Needs the compiled _ccr module (skipped when it is not built). Pure stdlib otherwise.
"""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import ccr_download as dl  # noqa: E402

try:
    CCR = dl.import_ccr()
    HAVE_BINDING = hasattr(CCR, "portfolio_exposure")
except Exception:  # noqa: BLE001  (module not built)
    CCR = None
    HAVE_BINDING = False

N = 1e6
RATE = 0.04
N_PATHS = 2000
SEED = 7


def make_model():
    curve = CCR.DiscountCurve.from_zero_rates([0.5, 1.0, 2.0, 5.0, 10.0, 30.0], [RATE] * 6)
    return curve, CCR.G2pp(curve, CCR.G2ppParams(0.6, 0.04, 0.012, 0.009, -0.75))


def par_rate(curve, maturity):
    """Annual-fixed par rate of a swap starting at 0 (single curve)."""
    ann = sum(curve.df(float(i)) for i in range(1, int(maturity) + 1))
    return (1.0 - curve.df(maturity)) / ann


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


@unittest.skipUnless(HAVE_BINDING, "_ccr.portfolio_exposure not available (module not built)")
class PortfolioExposure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curve, cls.model = make_model()

    def run_pf(self, trades, **kw):
        kw.setdefault("n_paths", N_PATHS)
        kw.setdefault("seed", SEED)
        return CCR.portfolio_exposure(self.model, trades, **kw)

    def test_output_shape(self):
        out = self.run_pf([swap("S1", "A", 0.04), swap("S2", "B", 0.04, maturity=3.0)])
        self.assertEqual(list(out), ["A", "B"])  # netting sets in order of first appearance
        for ns in out.values():
            self.assertEqual(set(ns), {"times", "mean_mtm", "mean_discounted_mtm"})
            n = len(ns["times"])
            self.assertGreater(n, 10)
            self.assertEqual(len(ns["mean_mtm"]), n)
            self.assertEqual(len(ns["mean_discounted_mtm"]), n)
            self.assertEqual(ns["times"][0], 0.0)
            self.assertEqual(ns["times"], sorted(ns["times"]))
        self.assertEqual(out["A"]["times"][-1], 5.0)
        self.assertEqual(out["B"]["times"][-1], 5.0)  # default dates run to the portfolio's last date
        # the swap is worth nothing at and after its maturity (B matures at 3)
        k3 = out["B"]["times"].index(3.0)
        self.assertEqual(out["B"]["mean_mtm"][k3], 0.0)

    def test_par_swap_is_worth_zero_at_time_zero(self):
        out = self.run_pf([swap("PAR", "A", par_rate(self.curve, 5.0))])
        ns = out["A"]
        self.assertEqual(ns["times"][0], 0.0)
        self.assertLess(abs(ns["mean_discounted_mtm"][0]), 1e-10 * N)
        self.assertLess(abs(ns["mean_mtm"][0]), 1e-10 * N)
        # and the discounted mean value stays near zero at later dates: E[D V] is a martingale-ish
        # quantity (no cash flows removed here, so only a loose sanity bound: a few s.e. of ~2% N / sqrt(n))
        for v in ns["mean_discounted_mtm"][1:5]:
            self.assertLess(abs(v), 0.05 * N)

    def test_swaption_at_time_zero_is_the_closed_form_price(self):
        K = 0.04
        for payer in (True, False):
            for long in (True, False):
                out = self.run_pf([swaption("W", "A", K, payer=payer, long=long)])
                price = self.model.swaption_regular(1.0, 4.0, K, payer, 1, N)
                want = price if long else -price
                self.assertGreater(price, 1e3)
                self.assertAlmostEqual(out["A"]["mean_discounted_mtm"][0], want, delta=1e-8 * N)

    def test_netting_set_means_equal_the_sum_of_single_trade_runs(self):
        # Same grid (every reset is a default exposure date) and same seed -> the same paths, so the
        # means add up (the cube sums trades per path; only rounding differs).
        trades = [swap("S1", "NS", 0.045), swap("S2", "NS", 0.03, payer=False),
                  swaption("W1", "NS", 0.04), swaption("W2", "NS", 0.035, payer=False, long=False)]
        both = self.run_pf(trades)["NS"]
        sums_mtm = [0.0] * len(both["times"])
        sums_disc = [0.0] * len(both["times"])
        for t in trades:
            one = self.run_pf([t])["NS"]
            self.assertEqual(one["times"], both["times"])
            for i in range(len(sums_mtm)):
                sums_mtm[i] += one["mean_mtm"][i]
                sums_disc[i] += one["mean_discounted_mtm"][i]
        for i in range(len(sums_mtm)):
            self.assertAlmostEqual(both["mean_mtm"][i], sums_mtm[i], delta=1e-8 * N, msg=f"mtm date {i}")
            self.assertAlmostEqual(both["mean_discounted_mtm"][i], sums_disc[i], delta=1e-8 * N, msg=f"disc date {i}")
        self.assertGreater(max(abs(v) for v in both["mean_mtm"]), 1e3)  # not trivially zero

    def test_long_plus_short_nets_to_zero(self):
        out = self.run_pf([swaption("L", "A", 0.04), swaption("S", "A", 0.04, long=False)])["A"]
        self.assertTrue(all(v == 0.0 for v in out["mean_mtm"]))
        self.assertTrue(all(v == 0.0 for v in out["mean_discounted_mtm"]))

    def test_seasoned_swap_needs_its_fixing(self):
        seasoned = swap("SEAS", "A", 0.04, start=-0.4, maturity=3.1)  # alive period [-0.15, 0.1]
        with self.assertRaises(ValueError) as cm:
            self.run_pf([seasoned])
        self.assertIn("SEAS", str(cm.exception))
        out = self.run_pf([seasoned], fixings=[{"trade_id": "SEAS", "reset": -0.15, "rate": 0.04}])
        self.assertEqual(out["A"]["times"][0], 0.0)

    def test_same_seed_is_reproducible_and_seed_matters(self):
        trades = [swap("S1", "A", 0.045), swaption("W1", "A", 0.04)]
        a = self.run_pf(trades, seed=3)["A"]["mean_mtm"]
        b = self.run_pf(trades, seed=3)["A"]["mean_mtm"]
        c = self.run_pf(trades, seed=4)["A"]["mean_mtm"]
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)

    def test_bad_input_raises(self):
        good = swap("S1", "A", 0.04)

        def bad(**changes):
            d = dict(good)
            d.update(changes)
            return d

        def without(key):
            return {k: v for k, v in good.items() if k != key}

        cases = {
            "missing fixed_rate": [without("fixed_rate")],
            "missing type": [without("type")],
            "missing netting_set": [without("netting_set")],
            "unknown type": [bad(type="cap")],
            "unknown field": [bad(notionl=1.0)],
            "string notional": [bad(notional="big")],
            "non-integer frequency": [bad(fixed_freq=1.5)],
            "negative notional": [bad(notional=-1.0)],
            "maturity before start": [bad(start=6.0)],
            "not a dict": ["S1"],
            "duplicate trade id": [good, bad(netting_set="B")],
            "empty portfolio": [],
            "swaption without strike": [{k: v for k, v in swaption("W", "A", 0.04).items() if k != "strike"}],
            "swaption negative strike": [swaption("W", "A", -0.01)],
            "swaption expiry zero": [swaption("W", "A", 0.04, expiry=0.0)],
            "swaption maturity before expiry": [swaption("W", "A", 0.04, expiry=2.0, maturity=1.5)],
            "swaption with swap-only field": [swaption("W", "A", 0.04, float_spread=0.001)],
        }
        for label, trades in cases.items():
            with self.subTest(label):
                with self.assertRaises((ValueError, TypeError)):
                    self.run_pf(trades)
        with self.subTest("zero paths"):
            with self.assertRaises(ValueError):
                self.run_pf([good], n_paths=0)
        with self.subTest("bad fixing dict"):
            with self.assertRaises(ValueError):
                self.run_pf([good], fixings=[{"trade_id": "S1", "reset": -0.1}])


if __name__ == "__main__":
    unittest.main()
