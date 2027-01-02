"""E45: the q convention is pinned, the instrument agrees with structure at k=6 and k=7, and n=6 flattens the ladder.

E44 failed W2 on a definition, not on the mathematics. This round names both q's and requires the gap
between the two p2's to equal the q gap to within 1e-9. It does, with zero residual: 0.01493908 on the
full pool reproduces E40 to 8e-8, 0.01479045 on the pure pool reads 0.00023 from the measurement.

E44 could only compute k=6, never read it. With 20000 replicates per graph the instrument reads 0.008133
against a structure value of 0.008358 (off 0.00022), and at k=7 reads 0.005262 against 0.005316 (off
0.000054). So the closed account of the pure channel survives two rungs past where it was last checked.

W3 fails on the gap, and the reason is the lattice size rather than the mechanism: at n=6 the m_min=3
share runs 0/0/0/0.0029/0.0155, monotone with m_min=1 still absent, but the spread is 0.0155 against a
frozen 0.02. Bigger n means denser graphs at the same pool size, so more triples already carry a closing
pair and the "three edges must conspire" tail is thinner. The 0.02 was calibrated at n=5.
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

from experiments.E45 import run_e45  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


def led():
    return json.loads((LED / "E45_summary.json").read_text("utf-8"))


class TheQConventionIsPinned(unittest.TestCase):

    def setUp(self):
        self.w1 = led()["claims"]["W1"]

    def test_both_conventions_are_published(self):
        self.assertTrue(self.w1["pass"])
        self.assertAlmostEqual(self.w1["mean_p2_pool"], 0.01493908, places=8)
        self.assertAlmostEqual(self.w1["mean_p2_pure"], 0.01479045, places=8)

    def test_gap_is_exactly_the_q_gap(self):
        self.assertLessEqual(self.w1["identity_residual"], 1e-9)
        self.assertEqual(self.w1["mean_p2_gap"], self.w1["mean_dq_over_pairs"])

    def test_full_pool_reproduces_e40(self):
        self.assertLessEqual(self.w1["diff_vs_e40"], 1e-6)

    def test_both_stay_inside_the_observed_tolerance(self):
        self.assertLessEqual(self.w1["diff_pool_vs_observed"], 0.0009)
        self.assertLessEqual(self.w1["diff_pure_vs_observed"], 0.0009)


class TheInstrumentAgreesAtSixAndSeven(unittest.TestCase):

    def setUp(self):
        self.s = led()
        self.w2 = self.s["claims"]["W2"]

    def test_w2_passes(self):
        self.assertTrue(self.w2["pass"])

    def test_k7_lands_within_a_hundredth_of_a_percent(self):
        self.assertLessEqual(self.w2["7"]["diff"], 0.0001)
        self.assertAlmostEqual(self.w2["7"]["obs"], 0.005262, places=6)
        self.assertAlmostEqual(self.w2["7"]["pred"], 0.005316, places=5)

    def test_k6_reading_matches_the_value_e44_only_computed(self):
        # E44 froze the k=6 structure value at 0.008338; the reading is 0.008133
        self.assertAlmostEqual(self.w2["6"]["obs"], 0.008133, places=6)
        self.assertLessEqual(self.w2["6"]["diff"], 0.0012)

    def test_purity_decays_but_conditioning_rises(self):
        self.assertLess(self.w2["7"]["pure_fraction"], self.w2["6"]["pure_fraction"])
        self.assertGreater(self.w2["7"]["cond"], self.w2["6"]["cond"])

    def test_budget_was_spent(self):
        self.assertEqual(self.s["controls"]["C7_cost"]["decide_calls"], 960000)


class TheLadderFlattensWithLatticeSize(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_fails_on_the_gap(self):
        self.assertFalse(self.w3["pass"])
        self.assertLess(self.w3["gap"], 0.02)

    def test_but_it_is_monotone_and_m_min_one_is_absent(self):
        self.assertTrue(self.w3["monotone_nondecreasing"])
        self.assertTrue(self.w3["no_m1"])
        self.assertEqual(self.w3["frac_m3_small_to_big"], sorted(self.w3["frac_m3_small_to_big"]))

    def test_all_five_bins_filled(self):
        self.assertEqual([b["graphs"] for b in self.w3["bins"]], [150] * 5)

    def test_small_bins_are_exhaustive(self):
        self.assertEqual([b["exhausted_graphs"] for b in self.w3["bins"]], [150, 150, 150, 150, 110])

    def test_n6_is_thinner_than_n5(self):
        # E44 at n=5 reached 0.0265 on the >=8 bin; n=6 reaches 0.0155
        self.assertLess(self.w3["bins"][-1]["frac_m3"], 0.0265)


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E45" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e45.FROZEN_SHA)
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
        s = led()
        self.assertTrue(s["controls"]["C6_independent_predicate"]["ok"])
        self.assertEqual(s["controls"]["C6_independent_predicate"]["mismatches"], 0)

    def test_empty_dose_never_rings(self):
        self.assertTrue(led()["controls"]["C2_empty_dose"]["ok"])


if __name__ == "__main__":
    unittest.main()
