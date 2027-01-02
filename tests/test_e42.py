"""E42: both units of the k=3 share come out right; only 2.1% of closing triples need all three edges.

E41 failed two criteria because of units and range, not physics. Re-frozen in the right units, the
structural enumeration of every pure 3-subset on 24 TWIN graphs (698967 subsets) gives 0.019020 joint
against the measured 0.020573 (off 0.0016, tolerance 0.002), and 0.216657 conditional against
0.020573 / P(pure) = 0.214070 (off 0.0026, tolerance 0.005). Both units of the same structure agree.

W4 puts a number on the triple channel: of 130577 closing triples, 127775 already contain a closing
pair -- 97.85%, so only 2.15% need all three invented edges. That is the explanation of E41's 2.16x
union-bound over-prediction.

W3 fails: the pure-pool ladder is monotone (0.0821 -> 0.0253 -> 0.0099) but the densest band is empty,
because on dense bases the c-set eats all but a couple of non-edges, so all 200 graphs were skipped and
the frozen gap of 0.15 could not even be measured. The identity part held: m_min = 1 never occurs in a
pure pool. Range design error, recorded as FAIL.
"""
from __future__ import annotations

import ast
import hashlib
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E42 import run_e42  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class BothUnitsAgree(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E42_summary.json").read_text("utf-8"))
        self.c = self.s["claims"]

    def test_joint_share_lands_within_two_per_mille(self):
        self.assertTrue(self.c["W1"]["pass"])
        self.assertLessEqual(self.c["W1"]["diff"], self.c["W1"]["tol"])
        self.assertGreater(self.c["W1"]["subsets"], 600000)

    def test_conditional_share_lands_too(self):
        self.assertTrue(self.c["W2"]["pass"])
        self.assertLessEqual(self.c["W2"]["diff"], self.c["W2"]["tol"])
        self.assertAlmostEqual(self.c["W2"]["target_cond"],
                               0.020573 / self.c["W2"]["mean_pure_fraction"], places=5)

    def test_conditional_sits_at_the_joint_over_pure_fraction(self):
        # mean(cond)/mean(joint) is not exactly 1/mean(P) (ratio of means vs mean of ratios), so allow slack
        ratio = self.c["W2"]["mean_share_cond"] / self.c["W1"]["mean_share_joint"]
        self.assertTrue(8.0 < ratio < 14.0)
        self.assertLess(abs(ratio - 1 / self.c["W2"]["mean_pure_fraction"]), 1.5)


class TheTripleChannelIsSmall(unittest.TestCase):

    def setUp(self):
        self.c = json.loads((LED / "E42_summary.json").read_text("utf-8"))["claims"]

    def test_only_two_percent_need_three_edges(self):
        self.assertTrue(self.c["W4"]["pass"])
        self.assertGreaterEqual(self.c["W4"]["share"], 0.90)
        self.assertLess(1 - self.c["W4"]["share"], 0.05)

    def test_counts_are_consistent(self):
        w4 = self.c["W4"]
        self.assertGreater(w4["closing_triples"], 100000)
        self.assertLessEqual(w4["with_closing_pair"], w4["closing_triples"])


class TheLadderFailedOnRange(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E42_summary.json").read_text("utf-8"))

    def test_w3_fails(self):
        self.assertFalse(self.s["claims"]["W3"]["pass"])
        self.assertLess(self.s["claims"]["W3"]["gap_m3"], self.s["claims"]["W3"]["need_gap"])

    def test_the_dense_band_is_empty_not_zero(self):
        bands = self.s["bands"]
        self.assertEqual(bands[-1]["skipped_pure_lt3"], 200)
        self.assertEqual(bands[-1]["sampled"], 0)

    def test_the_identity_held(self):
        self.assertTrue(self.s["claims"]["W3"]["no_m1_in_pure_pool"])
        for b in self.s["bands"]:
            self.assertEqual(b["m_hist"].get("1", 0), 0)

    def test_ladder_is_monotone_over_the_non_empty_bands(self):
        fracs = [b["frac_m3_of_cycles"] for b in self.s["bands"] if b["frac_m3_of_cycles"] is not None]
        self.assertEqual(fracs, sorted(fracs, reverse=True))


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E42" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e42.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())


if __name__ == "__main__":
    unittest.main()
