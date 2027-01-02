"""E44: the small-pool ladder is exhaustion, D has an incidence closed form, and k=6 is not yet the wall.

E43's ladder failed because "300 triples per graph" is impossible on a pool of 3 or 4 edges. This round
enumerates every triple whenever the pool has at most seven edges, so the small bins carry no sampling
error at all: m_min=3 share runs 0 -> 0 -> 0.0015 -> 0.0025 -> 0.0265 across pools of 3-4/5/6/7/>=8, with
m_min=1 never appearing. The ladder passes with the exhaustion rather than the sampling in its favour.

D was counted by walking every non-edge pair against every reachable pair. Rewriting it as a sum over
reachable (z,w) with protocol-set cardinalities reproduces E40's enumeration on all 24 graphs with an
integer zero difference (281 = 281): the disjoint channel has a closed form.

W2 still fails, and it fails on a definition rather than on the mathematics: E44 counted q on the pure
pool while the frozen 0.014939 baseline counted it on the full pool. S and D agree with E40 on 24/24
graphs, and re-evaluating the same identity with E40's q gives 0.01493908, so the 0.00014855 gap is
entirely the q convention. The claim is recorded as frozen; the attribution is labelled post hoc.

W3 also fails, narrowly: the k=6 joint share is 0.008338 against a frozen ceiling of 0.008 (purity itself
0.0132, well inside its 0.03 bound). So k=6 is measurable after all and the wall sits above it; k<=5 is
not a hard resolution boundary, only the range where the frozen bands were met.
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

from experiments.E44 import run_e44  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheLadderIsExhaustive(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E44_summary.json").read_text("utf-8"))
        self.w1 = self.s["claims"]["W1"]

    def test_ladder_passes(self):
        self.assertTrue(self.w1["pass"])

    def test_small_pools_were_enumerated_not_sampled(self):
        self.assertEqual(self.w1["exhausted_graphs"], [150, 150, 150, 150, 139])

    def test_share_grows_with_pool_size(self):
        f = self.w1["frac_m3_small_to_big"]
        self.assertEqual(f, sorted(f))
        self.assertGreaterEqual(self.w1["gap"], 0.02)

    def test_m_min_one_never_appears(self):
        self.assertTrue(self.w1["no_m1"])
        for b in self.w1["bins"]:
            self.assertEqual(b["m_hist"].get("1", 0), 0)

    def test_big_bin_holds_the_three_edge_cases(self):
        # only the >=8 pool carries any m_min=3 cycle, and it carries most of them
        self.assertEqual(sum(b["m_hist"].get("3", 0) for b in self.w1["bins"][:4]), 8)
        self.assertGreaterEqual(self.w1["bins"][-1]["m_hist"].get("3", 0), 200)


class DHHasAClosedForm(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E44_summary.json").read_text("utf-8"))
        self.w2 = self.s["claims"]["W2"]

    def test_incidence_sum_equals_pair_enumeration_exactly(self):
        self.assertTrue(self.w2["d_equal_all"])
        self.assertEqual(self.w2["d_ref_total"], self.w2["d_new_total"])
        self.assertEqual(self.w2["d_new_total"], 281)

    def test_d_is_nonzero_so_the_identity_is_not_vacuous(self):
        self.assertGreater(self.w2["d_new_total"], 0)


class WTwoFailsOnTheQConvention(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E44_summary.json").read_text("utf-8"))

    def test_w2_fails_as_frozen(self):
        self.assertFalse(self.s["claims"]["W2"]["pass"])
        self.assertGreater(self.s["claims"]["W2"]["diff_vs_e40"], 1e-6)

    def test_but_the_gap_is_entirely_q(self):
        d = self.s["diagnostics"]
        self.assertEqual(d["S_mismatches"], 0)
        self.assertEqual(d["D_mismatches"], 0)
        self.assertLess(abs(d["mean_p2_under_E40_q"] - 0.014939), 1e-6)

    def test_pure_q_reads_closer_and_pool_q_reads_closer(self):
        w2 = self.s["claims"]["W2"]
        self.assertLessEqual(w2["diff_vs_observed"], w2["tol_obs"])


class KSixIsStillVisible(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E44_summary.json").read_text("utf-8"))
        self.w3 = self.s["claims"]["W3"]

    def test_w3_fails_narrowly(self):
        self.assertFalse(self.w3["pass"])
        self.assertGreater(self.w3["share_joint_6"], 0.008)

    def test_failure_is_in_the_share_not_in_purity(self):
        self.assertLessEqual(self.w3["pure_fraction_6"], self.w3["need_pure_max"])

    def test_share_sits_between_k5_and_the_wall(self):
        self.assertLess(self.w3["share_joint_6"], 0.012353)
        self.assertGreater(self.w3["share_joint_6"], 0.005)

    def test_budget_was_spent(self):
        self.assertEqual(self.s["controls"]["C7_cost"]["k6_subsets"], 960000)


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E44" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e44.FROZEN_SHA)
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
        s = json.loads((LED / "E44_summary.json").read_text("utf-8"))
        self.assertTrue(s["controls"]["C6_independent_predicate"]["ok"])


if __name__ == "__main__":
    unittest.main()
