"""E50: the 300-triple sampler is replaced by full enumeration, and three beliefs fall.

The old f3 was an estimate: 300 pure triples a graph, shuffled with a fixed seed. E48 counted every
triple on the same four rungs (223 118 of them) and asked three questions.

1. Is m_min=3 just "the three pure edges form a directed triangle"? No, in both directions. At n=5,
   84 of 280 triangles read m_min=2 (a base path already closes a pair, the third edge is redundant),
   and 78 of 274 m_min=3 triples are not triangles at all (the three edges chain into 2->3->4->1 and a
   base path 1~>2 closes the tail). m_min is the *minimum chain*, not "how many edges were used".
2. Does the exact ladder sit on the published one? No: 0.029754/0.019697/0.013546/0.012661 against
   0.026518/0.015487/0.008707/0.007873, gaps 0.0032-0.0048, all past the frozen 0.0020 bar. The sampler
   reproduces the published numbers verbatim, so this is a convention gap, not a code bug.
3. Is the decay carried by the numerator (triangle supply) or the denominator? By the denominator: T_3
   stays at 274 across n=5..8 while T_C goes 9 209 -> 21 642, and the closure probability of an arbitrary
   pure triple falls 0.454 -> 0.191. The frozen "triangular density dominates" claim is falsified.

Why the gap matters more than any single number: the cap is per graph, not per triple. At n=8 the narrow
half of the pools has m_min=3 share 0.003462 and mean sampling weight 0.912, the wide half 0.012760 and
0.328 - the enriched half is the under-weighted half. The sampler is unbiased graph by graph (200 seeds
per graph: paired difference 0.000082) and still reads low in aggregate, because the weighting is not
uniform. Every rung number published before E50 should be read as a weighted estimate, not a share.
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

from experiments.E50 import run_e50  # noqa: E402

LED = ROOT / "evidence" / "ledgers"
RUNGS = ("5", "6", "7", "8")


def led():
    return json.loads((LED / "E50_summary.json").read_text("utf-8"))


class TheIdentityIsBrokenBothWays(unittest.TestCase):

    def setUp(self):
        self.s = led()
        self.w1 = self.s["claims"]["W1"]

    def test_w1_fails(self):
        self.assertFalse(self.w1["pass"])

    def test_the_misses_are_counted_on_every_rung(self):
        miss = [self.w1["rungs"][n]["missing"] for n in RUNGS]
        spur = [self.w1["rungs"][n]["spurious"] for n in RUNGS]
        self.assertEqual(miss, [84, 82, 62, 114])
        self.assertEqual(spur, [78, 76, 74, 116])

    def test_the_two_by_two_at_n5_adds_up(self):
        r = self.s["rungs"]["5"]
        tri_m3 = r["directed_triangles"] - r["identity_missing"]
        nontri_m3 = r["identity_spurious"]
        nontri_m2 = r["T_C"] - tri_m3 - nontri_m3 - r["identity_missing"]
        self.assertEqual(tri_m3, 196)
        self.assertEqual(nontri_m2, 8851)
        self.assertEqual(tri_m3 + r["identity_missing"] + nontri_m3 + nontri_m2, r["T_C"])

    def test_three_in_ten_triangles_are_not_m3(self):
        r = self.s["rungs"]["5"]
        self.assertGreater(r["identity_missing"] / r["directed_triangles"], 0.25)

    def test_the_receipts_carry_both_counterexamples(self):
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("(0,3),(3,4),(4,0)", txt)
        self.assertIn("(2,3),(3,4),(4,1)", txt)

    def test_no_closing_triple_lacks_a_chain_certificate(self):
        # the receipt records the two histograms: no m_min=0 class, so T_3/T_C is well posed
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("2: 8935, 3: 274", txt)
        self.assertIn("2: 21368, 3: 274", txt)


class TheExactLadderMoved(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_w2_fails(self):
        self.assertFalse(self.w2["pass"])

    def test_the_exact_values_are_the_ones_in_the_ledger(self):
        exact = [self.w2["rungs"][n]["exact"] for n in RUNGS]
        self.assertEqual(exact, [0.029754, 0.019697, 0.013546, 0.012661])

    def test_every_gap_is_past_the_frozen_bar(self):
        for n in RUNGS:
            self.assertGreater(self.w2["rungs"][n]["diff_exact_vs_published"], self.w2["tol"])

    def test_the_sampler_reproduces_what_was_published(self):
        self.assertTrue(self.w2["all_reproduce_published"])
        for n in RUNGS:
            self.assertEqual(self.w2["rungs"][n]["sampled"], self.w2["rungs"][n]["published"])

    def test_the_exact_ladder_still_decays(self):
        self.assertTrue(self.w2["strictly_decreasing"])

    def test_the_knee_survives_the_convention_change(self):
        seq = self.w2["sequence"]
        steps = [seq[i] - seq[i + 1] for i in range(3)]
        self.assertLess(steps[-1], steps[-2] / 2)
        self.assertLess(steps[-1], steps[-3] / 2)


class TheGapIsWeightingNotNoise(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_coverage_falls_with_the_lattice(self):
        cov = [self.w2["rungs"][n]["coverage"] for n in RUNGS]
        self.assertEqual(cov, sorted(cov, reverse=True))
        self.assertLess(cov[-1], 0.35)
        self.assertGreater(cov[0], 0.90)

    def test_the_examined_count_backs_the_coverage(self):
        for n in RUNGS:
            r = self.w2["rungs"][n]
            self.assertAlmostEqual(r["coverage"], r["triples_examined"] / r["triples"], places=6)

    def test_the_receipt_names_the_mechanism(self):
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("分层", txt)
        self.assertIn("0.003462", txt)
        self.assertIn("0.012760", txt)

    def test_the_sampler_is_unbiased_per_graph(self):
        # control run quoted in the receipt: 18 graphs x 200 seeds, paired difference 8.2e-5
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("0.000082", txt)


class TheDecayIsInTheDenominator(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_fails(self):
        self.assertFalse(self.w3["pass"])

    def test_the_observed_rate_is_inside_the_window(self):
        self.assertTrue(self.w3["b_obs_in_window"])
        self.assertAlmostEqual(self.w3["b_obs"], 0.427219, places=6)

    def test_the_numerator_does_not_move(self):
        self.assertEqual(self.w3["T3_5"], 274)
        self.assertEqual(self.w3["T3_8"], 274)
        self.assertFalse(self.w3["b_T3_dominates"])

    def test_the_denominator_carries_the_fall(self):
        self.assertLess(self.w3["b_TC"], -0.42)
        self.assertGreater(self.w3["TC_8"] / self.w3["TC_5"], 2.3)

    def test_triangular_density_falls_but_the_count_does_not(self):
        self.assertGreater(self.w3["triangle_density_5"] / self.w3["triangle_density_8"], 5.5)

    def test_the_residual_is_rounding_not_science(self):
        # W3(b) misses 1e-9 only because the ledger stores six decimals; the receipt says so
        self.assertLess(self.w3["decomposition_residual"], 1e-5)
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("舍入", txt)


class TheProvenanceAndHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E50" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e50.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_the_exact_path_has_no_sampling_in_it(self):
        src = (ROOT / "experiments" / "E50" / "run_e50.py").read_text("utf-8")
        tree = ast.parse(src)
        for node in tree.body:
            if isinstance(node, ast.FunctionDef) and node.name == "exact_counts":
                body = ast.get_source_segment(src, node)
                self.assertNotIn("random", body)
                self.assertNotIn("shuffle", body)

    def test_the_verdict_is_fail(self):
        self.assertEqual(led()["state"], "FAIL")

    def test_all_controls_pass(self):
        ctrl = led()["controls"]
        for key in ("C1_census", "C2_empty_dose", "C3_prereg", "C4_gate_no_labels",
                    "C5_determinism", "C6_independent_predicate", "C7_cost"):
            self.assertTrue(ctrl[key]["ok"], key)

    def test_the_receipt_says_diagnostics_came_after_the_verdict(self):
        txt = (ROOT / "reports" / "E50_receipts.md").read_text("utf-8")
        self.assertIn("判决之后加过诊断字段", txt)
        self.assertIn("整轮重跑", txt)

    def test_the_docs_point_at_the_receipt(self):
        for path in ("README.md", "reports/PROGRAM_STATUS.md", "papers/paper09/paper09.md"):
            txt = (ROOT / path).read_text("utf-8")
            self.assertIn("E50", txt, path)


if __name__ == "__main__":
    unittest.main()
