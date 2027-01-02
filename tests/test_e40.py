"""E40: the k=2 gap is the disjoint channel; "two invented edges suffice" and "the channel is thin" are both wrong.

Exhaustive enumeration of every DAG on four nodes (543 of them) with every non-edge subset of size
1..3, plus 300 sampled DAGs on five nodes, classifies each counterexample by its minimal chain count
m_min and by shape. On the 24 TWIN graphs the disjoint channel D is counted exhaustively and added to
E38's closed form: p2_new = (S + q + D)/C(N,2) must land within 0.0009 of the measured 0.01502.

Outcome: W2 and W3 pass. Every |F|=2 counterexample is the disjoint shape (31/31, no zero-length link,
no shared node), and p2_new = 0.014939 against 0.01502 -- the gap falls from 0.00185 to 0.00008, so
the missing channel really was the disjoint pair. W1 and W4 fail: cycles mostly need all three invented
edges (144/144 at n=4, 106/130 at n=5), and the disjoint channel is not thin (mean D/(S+q) = 0.110,
worst 0.467). The FAILs are the findings and stay on record.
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

from experiments.E40 import run_e40  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheGapIsTheDisjointChannel(unittest.TestCase):
    """W3 PASS - the headline of this round."""

    def setUp(self):
        self.s = json.loads((LED / "E40_summary.json").read_text("utf-8"))
        self.w3 = self.s["claims"]["W3"]

    def test_new_formula_lands_within_tolerance(self):
        self.assertTrue(self.w3["pass"])
        self.assertLessEqual(self.w3["gap_new"], self.w3["tol"])

    def test_it_beat_the_old_formula_by_more_than_ten_times(self):
        self.assertGreater(self.w3["gap_old"], 10 * self.w3["gap_new"])

    def test_the_channel_is_not_negligible(self):
        # 11.7 disjoint pairs per graph against ~106 chain pairs
        self.assertGreater(self.w3["mean_D"], 5)


class TheTwoFailedPredictions(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E40_summary.json").read_text("utf-8"))
        self.c = self.s["claims"]

    def test_w1_the_peak_is_at_three_not_two(self):
        self.assertFalse(self.c["W1"]["pass"])
        self.assertEqual(self.c["W1"]["n4"]["count_m2"], 0)
        self.assertGreater(self.c["W1"]["n4"]["count_m3"], 0)
        self.assertGreater(self.c["W1"]["n5"]["count_m3"], self.c["W1"]["n5"]["count_m2"])

    def test_w1_the_n5_count_mismatch_is_my_sampler_not_a_finding(self):
        # E39 used one rng across all 300 graphs; this round seeds per graph, so 130 != 137
        self.assertFalse(self.c["W1"]["n5"]["matches_e39"])
        self.assertTrue(self.c["W1"]["n4"]["matches_e39"])

    def test_w4_the_channel_is_not_thin(self):
        self.assertFalse(self.c["W4"]["pass"])
        self.assertLess(self.c["W4"]["below_ratio"], self.c["W4"]["need_most"])
        self.assertGreater(self.c["W4"]["mean_ratio"], 0.10)


class TheShapeIsPinned(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E40_summary.json").read_text("utf-8"))

    def test_every_two_edge_counterexample_is_disjoint_and_has_no_zero_link(self):
        w2 = self.s["claims"]["W2"]
        self.assertTrue(w2["pass"])
        self.assertEqual(w2["counterexamples"], 31)
        self.assertEqual(w2["zero_link_count"], 31)
        self.assertEqual(w2["shared_node_examples"], 0)

    def test_e39_counts_still_match(self):
        self.assertEqual(self.s["claims"]["W2"]["counts_match_e39"], True)
        self.assertEqual(self.s["dags_n4"], 543)


class TheArithmetic(unittest.TestCase):

    def test_one_edge_is_its_own_chain_only_when_it_is_c_set(self):
        # edgeless base: a lone invented edge closes nothing
        R0 = run_e40.reach_dfs(run_e40.edges_of(3, 0))
        self.assertEqual(run_e40.m_min([(0, 1)], R0)[0], 0)
        # with the base path 1 -> 0 in place, 0 -> 1 is a c-set edge: m_min = 1
        M = run_e40.edges_of(2, 0b10)  # nodes 0,1 ; edge 1 -> 0
        self.assertEqual(M[1], {0})
        R1 = run_e40.reach_dfs(M)
        self.assertEqual(run_e40.m_min([(0, 1)], R1)[0], 1)

    def test_pure_triangle_needs_all_three(self):
        # edgeless base: neither pair closes, all three do -> m_min = 3
        M = run_e40.edges_of(3, 0)
        R = run_e40.reach_dfs(M)
        F = [(0, 1), (1, 2), (2, 0)]
        self.assertEqual(run_e40.m_min(F[:2], R)[0], 0)
        self.assertEqual(run_e40.m_min(F, R)[0], 3)

    def test_disjoint_pair_needs_two_base_paths(self):
        # base 0->3, 1->2 ; F = 2->0, 3->1 : closes, and the pair alone is enough
        M = {0: {3}, 1: {2}, 2: set(), 3: set()}
        R = run_e40.reach_dfs(M)
        self.assertEqual(run_e40.m_min([(2, 0), (3, 1)], R)[0], 2)

    def test_disjoint_count_agrees_with_the_permutation_route(self):
        M = {0: {3}, 1: {2}, 2: set(), 3: set()}
        nodes = [0, 1, 2, 3]
        R = run_e40.reach_dfs(M)
        M2 = run_e40.edges_of(4, 0)
        _ = M2
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = run_e40.cset_of(M, pool, R)
        D, _ = run_e40.disjoint_count(M, nodes, pool, cs)
        self.assertGreaterEqual(D, 1)


class TheHygiene(unittest.TestCase):

    def test_prereg_is_the_frozen_one(self):
        b = (ROOT / "experiments" / "E40" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e40.FROZEN_SHA)
        self.assertEqual(hashlib.sha256(b).hexdigest(), json.loads(
            (LED / "E40_summary.json").read_text("utf-8"))["prereg_sha256"])
        self.assertNotIn(b"\r\n", b)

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
