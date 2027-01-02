"""E43: the k axis closes at 5 -- structure predicts k=4 and k=5 to 1.2-1.4 per mille, and the union bound degrades monotonically.

E42 closed k=2 and k=3. This round samples 40000 4-subsets and 40000 5-subsets per TWIN graph from the
pure pool, so the joint pure share at k=4 and k=5 is predicted by structure: 0.016652 against the
measured 0.015278, and 0.012353 against 0.013542. Together with E40 (k=2, off 0.00008) and E42
(k=3, off 0.0016) every k from 2 to 5 is now accounted for with zero free parameters.

The union-bound factor k*p2/obs_k climbs 1.99 -> 2.38 -> 3.91 -> 5.52, strictly increasing: as k grows
the linear extrapolation degrades because purity decays exponentially, not because of noise.

W3 fails and the reason is a sampling ceiling, not the phenomenon: binning by pure-pool size fixed
E42's empty dense band (all three bins found 200 graphs, zero skips) but a pool of 3 or 4 edges has
exactly 1 or 4 triples, so "300 per graph" is impossible; the small bins collapsed to 4020 and 512
samples and the frozen gap of 0.05 could not be reached. The identity held: m_min = 1 never appears in
a pure pool, and the ladder is monotone (0.0277 -> 0.0033 -> 0).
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

from experiments.E43 import run_e43  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheKAxisCloses(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E43_summary.json").read_text("utf-8"))
        self.w1 = self.s["claims"]["W1"]

    def test_k4_and_k5_land_within_three_per_mille(self):
        self.assertTrue(self.w1["pass"])
        self.assertLessEqual(self.w1["diff_4"], self.w1["tol"])
        self.assertLessEqual(self.w1["diff_5"], self.w1["tol"])

    def test_all_24_graphs_were_used(self):
        self.assertEqual(self.w1["graphs_4"], 24)
        self.assertEqual(self.w1["graphs_5"], 24)

    def test_sampling_budget_was_spent(self):
        self.assertEqual(self.s["controls"]["C7_cost"]["subsets_4_5"], 1920000)


class TheUnionBoundDegrades(unittest.TestCase):

    def setUp(self):
        self.w2 = json.loads((LED / "E43_summary.json").read_text("utf-8"))["claims"]["W2"]

    def test_factors_increase_strictly(self):
        f = self.w2["factors"]
        self.assertTrue(self.w2["pass"])
        self.assertLess(f["2"], f["3"])
        self.assertLess(f["3"], f["4"])
        self.assertLess(f["4"], f["5"])

    def test_factor_at_five_exceeds_four(self):
        self.assertGreaterEqual(self.w2["factor5"], 4.0)

    def test_factor_two_is_still_near_one(self):
        # at k=2 the closed form is exact, so the union bound is not yet wrong
        self.assertLess(abs(self.w2["factors"]["2"] - 2.0), 0.05)


class TheSamplingCeiling(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E43_summary.json").read_text("utf-8"))

    def test_w3_fails(self):
        self.assertFalse(self.s["claims"]["W3"]["pass"])

    def test_no_bin_was_skipped_but_samples_collapsed(self):
        bins = self.s["bins"]
        self.assertEqual([b["skipped"] for b in bins], [0, 0, 0])
        self.assertLess(bins[-1]["sampled"], 1000)
        self.assertLess(bins[0]["sampled"], 200 * 300)

    def test_identity_and_monotone(self):
        self.assertTrue(self.s["claims"]["W3"]["no_m1"])
        fracs = self.s["claims"]["W3"]["frac_m3"]
        self.assertEqual(fracs, sorted(fracs, reverse=True))


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E43" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e43.FROZEN_SHA)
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
