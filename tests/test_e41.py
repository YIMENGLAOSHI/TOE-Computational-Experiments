"""E41: the union bound over-predicts k=3 by 2.16x; "sparser needs more invented edges" holds in the mean, not in the fraction.

Four edge-count bands on n=5 (200 acyclic graphs each, 300 sampled non-edge triples each) classify
cycles by the minimal chain count m_min, and the 24 TWIN graphs enumerate every pure 3-subset.

W2 passes: 3 * (mean p2) = 0.044371 against the measured 0.020573, a factor of 2.1568, so the union
bound really does fail by more than a factor of two at k=3. W4 passes: the share of cycles needing all
three invented edges falls monotonically with density (0.0326 -> 0.0018 -> 0.00015 -> 0).

W1 fails on the fraction (0.0326 against a required 0.20) because most sampled triples already contain
a c-set edge, so m_min = 1 dominates. W3 fails because the preregistration compared a conditional
number with the instrument's joint "pure share"; the same-unit diagnostics (0.01902 vs 0.020573 joint,
0.2167 vs 0.2141 conditional) are stored and labelled post-hoc. C1 fails because dense graphs can have
fewer than three non-edges. All of it stays on record.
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

from experiments.E41 import run_e41  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheUnionBoundFails(unittest.TestCase):
    """W2 PASS."""

    def setUp(self):
        self.s = json.loads((LED / "E41_summary.json").read_text("utf-8"))
        self.w2 = self.s["claims"]["W2"]

    def test_factor_exceeds_two(self):
        self.assertTrue(self.w2["pass"])
        self.assertGreaterEqual(self.w2["factor"], self.w2["need_factor"])

    def test_p2_is_in_the_e40_convention(self):
        # joint denominator: E40's p2 was 0.014939, this round's independent recount is 0.01479
        self.assertLess(abs(self.w2["mean_p2_new"] - 0.014939), 0.0005)


class TheUnitMismatchIsOnRecord(unittest.TestCase):
    """W3 FAIL - my preregistration compared a conditional number with a joint measurement."""

    def setUp(self):
        self.s = json.loads((LED / "E41_summary.json").read_text("utf-8"))

    def test_w3_fails_as_frozen(self):
        self.assertFalse(self.s["claims"]["W3"]["pass"])
        self.assertGreater(self.s["claims"]["W3"]["diff"], self.s["claims"]["W3"]["tol"])

    def test_same_unit_diagnostics_agree(self):
        d = self.s["diagnostics"]
        self.assertLess(abs(d["k3_share_joint_mean"] - 0.020573), 0.005)
        self.assertLess(abs(d["k3_conditional_observed_estimate"] - 0.216657), 0.01)

    def test_diagnostics_are_labelled_post_hoc(self):
        self.assertIn("post-hoc", self.s["diagnostics"]["note"])


class TheSparsityLaw(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E41_summary.json").read_text("utf-8"))

    def test_w4_monotone(self):
        self.assertTrue(self.s["claims"]["W4"]["pass"])
        fracs = self.s["claims"]["W4"]["frac_m3"]
        self.assertEqual(fracs, sorted(fracs, reverse=True))

    def test_w1_mean_gap_holds_but_fraction_does_not(self):
        w1 = self.s["claims"]["W1"]
        self.assertFalse(w1["pass"])
        self.assertGreaterEqual(w1["gap_mean"], w1["need_mean"])
        self.assertLess(w1["gap_frac_m3"], w1["need_frac"])

    def test_dense_band_is_all_single_edge_cycles(self):
        hist = self.s["bands"][-1]["m_hist"]
        self.assertEqual(set(hist), {"1"})

    def test_c1_shortfall_is_the_dense_band(self):
        self.assertFalse(self.s["controls"]["C1_census"]["ok"])
        self.assertLess(self.s["bands"][-1]["sampled"], 200 * 300)


class TheHygiene(unittest.TestCase):

    def test_prereg_is_frozen(self):
        b = (ROOT / "experiments" / "E41" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e41.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_two_predicates_agreed_on_every_subset(self):
        s = json.loads((LED / "E41_summary.json").read_text("utf-8"))
        self.assertTrue(s["controls"]["C6_independent_predicate"]["ok"])
        self.assertGreater(s["controls"]["C6_independent_predicate"]["subsets"], 600000)

    def test_gate_stays_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())


if __name__ == "__main__":
    unittest.main()
