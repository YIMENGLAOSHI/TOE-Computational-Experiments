"""E20: the binomial law of random probing, and the two things it says about price and amplitude.

unittest only (CI runs `unittest discover` without pytest).
"""
from __future__ import annotations

import hashlib
import json
import sys
import unittest
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E18.labels import true_cycles  # noqa: E402
from experiments.E19.generators import cyc_nk  # noqa: E402
from experiments.E20.run_e20 import predicted, SEED_CYC  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheLawIsTheLaw(unittest.TestCase):

    def test_formula_matches_the_frozen_table_in_the_prereg(self):
        frozen = {(24, 2, 12): 0.261, (24, 3, 12): 0.534, (24, 4, 12): 0.739, (24, 6, 12): 0.941,
                  (48, 2, 12): 0.061, (48, 3, 12): 0.156, (48, 4, 12): 0.266, (48, 6, 12): 0.486,
                  (48, 4, 2): 0.006, (24, 2, 2): 0.004}
        for (n, k, m), v in frozen.items():
            self.assertAlmostEqual(predicted(m, n, k), v, places=3)

    def test_formula_is_a_probability_and_monotone_in_m(self):
        for n in (24, 48):
            for k in (2, 3, 4, 6):
                vals = [predicted(m, n, k) for m in range(0, n)]
                self.assertTrue(all(0.0 <= v <= 1.0 for v in vals))
                self.assertTrue(all(b >= a for a, b in zip(vals, vals[1:])))
                self.assertAlmostEqual(predicted(n - 1, n, k), 1.0, places=12)

    def test_the_price_says_fifty_six_to_ninety_eight_percent(self):
        """m* as frozen. The prereg table divided by n (56-96%); the share of the N=n-1 nodes
        that can actually be pushed is higher (57-98%), which only strengthens the conclusion."""
        by_n, by_N = {}, {}
        for k in (2, 3, 4, 6):
            m = min(m for m in range(1, 48) if predicted(m, 48, k) >= 0.95)
            by_n[k], by_N[k] = round(m / 48.0, 2), round(m / 47.0, 2)
        self.assertEqual(by_n, {2: 0.96, 3: 0.85, 4: 0.73, 6: 0.56})
        self.assertEqual(by_N, {2: 0.98, 3: 0.87, 4: 0.74, 6: 0.57})

    def test_the_planted_cycle_is_exactly_the_strongly_connected_component(self):
        """The law assumes k cycle nodes. Verified on all 120 graphs, because it is the premise."""
        for idx, n in enumerate((24, 48)):
            for k in (2, 3, 4, 6):
                for i in range(15):
                    net, nn, _meta = cyc_nk(SEED_CYC + 1000 * k + 10 * idx + i, n, k)
                    comps = true_cycles(net[0], nn)
                    self.assertEqual(len(comps), 1, "n=%d k=%d i=%d" % (n, k, i))
                    self.assertEqual(len(comps[0]), k, "n=%d k=%d i=%d" % (n, k, i))


class TheLedgerSaysWhatHappened(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E20_summary.json").read_text("utf-8"))

    def test_prereg_sha_matches_the_frozen_file(self):
        pre = ROOT / "experiments" / "E20" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_state_is_fail_and_the_reason_is_the_missing_gate(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertEqual(self.s["state_at_run"], "PASS", "the runner did report PASS before the clause was applied")
        self.assertEqual(self.s["claims"]["Q5"]["violations"], ["48,6,8"])
        self.assertFalse(self.s["claims"]["Q5"]["pass"])

    def test_the_four_claims_that_did_pass(self):
        c = self.s["claims"]
        self.assertTrue(c["Q1"]["pass"])
        self.assertLessEqual(c["Q1"]["mae"], 0.12)
        self.assertEqual(c["Q1"]["cells_within_tolerance"], 24)
        self.assertTrue(c["Q2"]["pass"])
        self.assertEqual(c["Q3"]["dag_cyclic_hits"], 0)
        self.assertEqual(c["Q3"]["trials"], 120)
        self.assertTrue(c["Q4"]["pass"])

    def test_amplitude_moves_pairs_and_not_the_verdict(self):
        q4 = self.s["claims"]["Q4"]
        self.assertEqual(q4["full_15_low"], 12)
        self.assertEqual(q4["full_15_high"], 14)
        self.assertGreater(q4["mean_pairs_high"], q4["mean_pairs_low"])

    def test_sparse_dag_probing_never_fabricates_a_cycle(self):
        self.assertEqual(self.s["claims"]["Q3"]["dag_cyclic_hits"], 0)


if __name__ == "__main__":
    unittest.main()
