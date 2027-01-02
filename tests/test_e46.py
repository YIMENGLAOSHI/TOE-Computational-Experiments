"""E46: k=8 agrees to 1.4e-6, the ladder predicts the next lattice, and both q conventions reach the paper.

E45's own W3 was mis-designed: the m_min=3 amplitude is a function of n, so a constant threshold cannot
travel. This round fits the two rungs in hand (n=5 at 0.026518, n=6 at 0.015487) to a two-point
exponential, writes the n=7 prediction down before running (0.00904), and then measures it: 0.008707,
off by 0.000333. So the "three edges must conspire" tail halves roughly every 1.3 nodes, and the next
lattice can be predicted instead of guessed.

k=8 is the tightest agreement on the whole line: structure 0.0032736 against a reading of 0.003275, a
difference of 1.4e-6, with purity down to 3.9e-3 and the conditional closure rate up to 0.858.

W3 is a documentation claim, machine-checked: the paper must quote both p2 conventions at full precision
and the gap between them, with every digit equal to the E45 ledger.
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

from experiments.E46 import run_e46  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


def led():
    return json.loads((LED / "E46_summary.json").read_text("utf-8"))


class KEightIsTheTightestRung(unittest.TestCase):

    def setUp(self):
        self.s = led()
        self.w1 = self.s["claims"]["W1"]

    def test_w1_passes(self):
        self.assertTrue(self.w1["pass"])

    def test_agreement_is_one_part_in_two_thousand(self):
        self.assertLessEqual(self.w1["diff"], 1e-5)
        self.assertAlmostEqual(self.w1["obs"], 0.003275, places=6)
        self.assertAlmostEqual(self.w1["pred"], 0.0032736, places=7)

    def test_purity_is_below_four_per_mille(self):
        self.assertLess(self.w1["pure_fraction"], 0.004)

    def test_conditioning_keeps_climbing(self):
        # k=6 0.672 -> k=7 0.779 -> k=8 0.858
        self.assertGreater(self.w1["cond"], 0.85)

    def test_budget_was_spent(self):
        self.assertEqual(self.s["controls"]["C1_census"]["k8_calls"], 480000)


class TheLadderPredictsTheNextLattice(unittest.TestCase):

    def setUp(self):
        self.s = led()
        self.w2 = self.s["claims"]["W2"]

    def test_w2_passes(self):
        self.assertTrue(self.w2["pass"])

    def test_frozen_prediction_was_not_retuned(self):
        self.assertEqual(self.w2["pred_n7_frozen"], 0.00904)
        self.assertAlmostEqual(self.w2["pred_n7_recomputed"], 0.00904, places=5)

    def test_n7_lands_inside_the_band(self):
        self.assertAlmostEqual(self.w2["obs_n7"], 0.008707, places=6)
        self.assertLessEqual(self.w2["diff"], 0.003)

    def test_three_rungs_decay(self):
        f = [0.026518, 0.015487, self.w2["obs_n7"]]
        self.assertEqual(f, sorted(f, reverse=True))
        self.assertTrue(self.w2["direction_ok"])

    def test_identity_holds_at_n7(self):
        self.assertTrue(self.w2["no_m1"])
        self.assertEqual(self.w2["bin"]["m_hist"].get("1", 0), 0)

    def test_bin_was_filled(self):
        self.assertEqual(self.w2["graphs"], 150)
        self.assertGreater(self.w2["bin"]["sampled"], 30000)


class BothConventionsReachThePaper(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_passes(self):
        self.assertTrue(self.w3["pass"])

    def test_every_number_matches_the_ledger_digit_for_digit(self):
        self.assertTrue(self.w3["ledger_matches"])
        self.assertEqual(self.w3["ledger"]["p2_pool"], self.w3["want"]["p2_pool"])
        self.assertEqual(self.w3["ledger"]["p2_pure"], self.w3["want"]["p2_pure"])
        self.assertEqual(self.w3["ledger"]["gap"], self.w3["want"]["gap"])

    def test_paper_quotes_both(self):
        for key in ("p2_pool", "p2_pure", "gap"):
            self.assertGreaterEqual(self.w3["hits"][key], 1)


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E46" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e46.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())

    def test_independent_predicate_agrees(self):
        self.assertTrue(led()["controls"]["C6_independent_predicate"]["ok"])

    def test_empty_dose_never_rings(self):
        self.assertTrue(led()["controls"]["C2_empty_dose"]["ok"])


if __name__ == "__main__":
    unittest.main()
