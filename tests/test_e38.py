"""E38: the base the instrument calls acyclic is not a DAG (it carries n-1 self-loops), and the
"pure noise cycle" is not a loop of invented edges - it is two invented edges sharing a node,
closed by one base path (or, in the zero-length case, a reverse pair). Both are pinned here.

The count S of such chain pairs is exact and cheap, so "pure noise" stops being a residual:
P_chain(k=2) = (S + q)/C(N,2). At k>=3 the pure share peaks and falls, because drawing k edges that
all avoid the c-set costs C(N-c,k)/C(N,k) with c/N ~ 0.57.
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

from experiments.E38 import run_e38  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheCensus(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E38_summary.json").read_text("utf-8"))
        self.cells = {c["k"]: c for c in self.s["cells"]}

    def test_state_and_claims_are_recorded(self):
        self.assertIn(self.s["state"], ("PASS", "FAIL"))
        for name in ("W1", "W2", "W3", "W4", "W5"):
            self.assertIn("pass", self.s["claims"][name])

    def test_every_base_carries_n_minus_one_self_loops(self):
        # 24 bases, n = 14 or 16: the census is exact, not statistical
        for g in self.s["graphs"]:
            self.assertEqual(g["self_loops"], g["n"] - 1, g["tag"])
        self.assertEqual(self.s["claims"]["W1"]["self_loop_counts"], [[14, 13], [16, 15]])

    def test_every_base_is_acyclic_once_self_loops_are_stripped(self):
        # decide() strips self-loops in _adjacency, so the two statements must agree
        for g in self.s["graphs"]:
            self.assertTrue(g["acyclic_after_strip"], g["tag"])
            self.assertFalse(g["decide_on_base"], g["tag"])

    def test_the_self_loop_census_is_not_in_the_verdict(self):
        # if self-loops reached the gate, the empty dose would already read as a ring
        self.assertEqual(self.s["controls"]["C2_empty_dose"]["residual_false_alarms"], 0)


class TheChainChannel(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E38_summary.json").read_text("utf-8"))
        self.cells = {c["k"]: c for c in self.s["cells"]}

    def test_model_has_no_free_parameters(self):
        self.assertEqual(self.s["model"]["free_parameters"], 0)
        self.assertIn("(S + q) / C(N,2)", self.s["model"]["prediction_k2"])

    def test_k1_carries_no_pure_channel(self):
        self.assertEqual(self.cells[1]["pure_total"], 0)

    def test_chain_count_beats_the_reverse_pair_formula(self):
        # E36's gap formula alone is ~4x short at k=2; the chain count lands inside 0.004
        w2, w5 = self.s["claims"]["W2"], self.s["claims"]["W5"]
        self.assertLessEqual(w2["diff"], 0.004)
        self.assertGreaterEqual(w5["ratio"], 2.0)
        self.assertLess(abs(w2["obs"] - w2["pred_chain"]), abs(w2["obs"] - w5["pred_q_only"]))

    def test_pure_share_peaks_at_k3(self):
        pure = {k: self.cells[k]["pure_share"] for k in (2, 3, 4, 5)}
        self.assertGreater(pure[3], pure[2])
        self.assertGreater(pure[3], pure[4])
        self.assertGreater(pure[3], pure[5])

    def test_per_graph_ordering_is_not_a_pooling_artefact(self):
        self.assertGreaterEqual(self.s["claims"]["W4"]["rho"], 0.5)

    def test_share_ladder_still_monotone(self):
        shares = [self.cells[k]["share"] for k in sorted(self.cells)]
        self.assertEqual(shares, sorted(shares))
        self.assertTrue(all(a < b for a, b in zip(shares, shares[1:])))

    def test_prediction_is_below_the_pure_cost_bound(self):
        # the chain prediction must itself respect "all k edges avoid the c-set"
        mean_cap = sum((1.0 - g["p"]) ** 2 for g in self.s["graphs"]) / len(self.s["graphs"])
        self.assertLessEqual(self.s["claims"]["W2"]["pred_chain"], mean_cap + 1e-9)


class TheCountIsExact(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E38_summary.json").read_text("utf-8"))

    def test_both_implementations_agree_on_S(self):
        self.assertTrue(self.s["controls"]["C6_independent_recount"]["ok"])
        self.assertEqual(self.s["controls"]["C6_independent_recount"]["bad"], [])

    def test_no_counted_pair_is_acyclic_and_no_uncounted_pair_is_cyclic(self):
        # pair-by-pair, through an independent Kahn sort instead of decide()
        for pc in self.s["controls"]["C6_independent_recount"]["paircheck"]:
            self.assertGreater(pc["counted"], 0, pc["tag"])
            self.assertEqual(pc["uncounted_but_cyclic"], 0, pc["tag"])

    def test_determinism(self):
        self.assertTrue(self.s["controls"]["C5_determinism"]["ok"])

    def test_prereg_is_still_the_frozen_one(self):
        b = (ROOT / "experiments" / "E38" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), self.s["prereg_sha256"])
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e38.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)


class TheArithmetic(unittest.TestCase):

    def test_chain_count_on_an_empty_dag(self):
        # no base edges: no reachability, so the only chain pairs are the reverse pairs (q)
        M = {i: set() for i in range(4)}
        st = run_e38.closure_stats(M)
        self.assertEqual(st["N"], 12)
        self.assertEqual(st["c"], 0)
        self.assertEqual(st["q"], 6)
        nodes = [0, 1, 2, 3]
        self.assertEqual(run_e38.chain_pairs(M, st["R"], st["cset"], nodes), 0)

    def test_chain_count_on_a_three_chain(self):
        # 0->1->2 plus 3 isolated: 2->0 and 3->2 share node 2 and 0 => 2 closes the loop
        M = {0: {1}, 1: {2}, 2: set(), 3: set()}
        st = run_e38.closure_stats(M)
        nodes = [0, 1, 2, 3]
        S = run_e38.chain_pairs(M, st["R"], st["cset"], nodes)
        slow = run_e38.chain_pairs_independent(M, st["cset"], nodes)
        self.assertEqual(S, slow)

    def test_kahn_ignores_self_loops_like_the_gate(self):
        M = {0: {0}, 1: set()}
        self.assertTrue(run_e38.acyclic(M))
        M2 = {0: {1}, 1: {0}}
        self.assertFalse(run_e38.acyclic(M2))

    def test_spearman_endpoints(self):
        self.assertAlmostEqual(run_e38.spearman([1, 2, 3], [1, 2, 3]), 1.0, places=12)
        self.assertAlmostEqual(run_e38.spearman([1, 2, 3], [3, 2, 1]), -1.0, places=12)


class TheGateStaysBlind(unittest.TestCase):

    def test_decide_does_not_mention_labels_or_constructions(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, ast.Name):
                names.add(node.id)
            elif isinstance(node, ast.Attribute):
                names.add(node.attr)
            elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                names.add(node.name)
            elif isinstance(node, ast.arg):
                names.add(node.arg)
        banned = {n for n in names
                  if any(t in n.lower() for t in ("ring", "truth", "label", "twin", "planted"))}
        self.assertEqual(banned, set())

    def test_runner_does_not_read_the_construction_metadata(self):
        src = (ROOT / "experiments" / "E38" / "run_e38.py").read_text("utf-8")
        self.assertNotIn('meta["ring"]', src)
        self.assertNotIn("with_ring", src)


if __name__ == "__main__":
    unittest.main()
