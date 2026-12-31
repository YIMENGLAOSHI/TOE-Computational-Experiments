"""E18's gate and E18's label: structure by AST, behaviour by hand, ledgers by reading.

Written as unittest because CI runs `unittest discover` without pytest installed
(`tests/test_tests_are_unittest_runnable.py` enforces that).
"""
from __future__ import annotations

import ast
import inspect
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E18 import causal, labels  # noqa: E402
from experiments.E18.run_e18 import SEEDS  # noqa: E402
from experiments.E16.run_e16 import dag_graph, loop_graph, cycle_nodes  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class GateMayNotSeeTopology(unittest.TestCase):

    def test_causal_gate_never_touches_topology(self):
        """PREREG 4.4: the gate reads the measured influence matrix and nothing else."""
        src = inspect.getsource(causal)
        tree = ast.parse(src)
        banned = {"par", "edges", "added", "cycle_nodes", "acyclic", "truth", "label", "is_cycle"}
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        self.assertFalse(names & banned)

    def test_gate_signature_takes_only_the_matrix(self):
        params = list(inspect.signature(causal.causal_gate).parameters)
        self.assertEqual(params[:2], ["M", "n"])


class GateBehaviour(unittest.TestCase):

    def test_acyclic_relation_has_no_cycle(self):
        self.assertFalse(causal.causal_gate({0: {1, 2}, 1: {2}})["has_cycle"])

    def test_two_cycle_is_found_and_witnessed(self):
        g = causal.causal_gate({0: {1}, 1: {0}})
        self.assertTrue(g["has_cycle"])
        self.assertEqual(g["mutual_pairs"], [(0, 1)])
        self.assertEqual(g["witness_cycle"], [0, 1, 0])

    def test_longer_cycle_is_found(self):
        self.assertTrue(causal.causal_gate({0: {1}, 1: {2}, 2: {0}})["has_cycle"])

    def test_self_loops_are_ignored(self):
        self.assertFalse(causal.causal_gate({0: {0, 1}, 1: {2}})["has_cycle"])

    def test_moved_respects_theta_and_the_relative_denominator(self):
        base = {0: 0.5, 1: 2.0}
        self.assertEqual(causal.moved(base, {0: 0.5 + 4.9e-10, 1: 2.0}), set())
        self.assertEqual(causal.moved(base, {0: 0.5 + 5e-9, 1: 2.0}), {0})
        # 1e-9 absolute on 2.0 is 5e-10 relative: below theta, so not a mover
        self.assertEqual(causal.moved(base, {0: 0.5, 1: 2.0 + 1e-9}), set())


class LabelsAreCorrectWhereE16sAreNot(unittest.TestCase):

    def test_true_cycles_on_a_hand_built_ring(self):
        par = {1: [(0, 1.0)], 2: [(1, 1.0)], 3: [(2, 1.0)], 1 if False else 4: []}
        self.assertEqual(labels.true_cycles(par, 5), [])
        par2 = dict(par)
        par2[1] = [(0, 1.0), (3, 1.0)]
        self.assertEqual(labels.true_cycles(par2, 5), [[1, 2, 3]])

    def test_e16_cycle_nodes_is_over_inclusive_and_that_is_the_known_defect(self):
        """The defect is pinned, not fixed: E16/E16b/E17 ledgers stay as they were measured."""
        net, n, added = loop_graph(SEEDS["LOOP1"] + 9, 1)   # a back edge that closes nothing
        par = net[0]
        self.assertEqual(labels.true_cycles(par, n), [], "seed drifted; pick another acyclic one")
        self.assertTrue(cycle_nodes(par, added, n),
                        "E16's helper reports ancestors, so it 'finds' nodes on a graph with no cycle")

    def test_a_back_edge_that_closes_returns_a_real_component(self):
        net, n, added = loop_graph(SEEDS["LOOP1"], 1)
        comps = labels.true_cycles(net[0], n)
        self.assertTrue(comps)
        a, b = added[0][0], added[0][1]
        self.assertTrue(any(a in c and b in c for c in comps))


class LedgersStayHonest(unittest.TestCase):

    def test_e18_prereg_sha_matches_the_frozen_file(self):
        import hashlib
        pre = ROOT / "experiments" / "E18" / "PREREGISTRATION.md"
        summ = json.loads((LED / "E18_summary.json").read_text("utf-8"))
        self.assertEqual(summ["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_e18_says_fail_and_keeps_its_two_sharp_numbers(self):
        summ = json.loads((LED / "E18_summary.json").read_text("utf-8"))
        self.assertEqual(summ["state"], "FAIL")
        # the false-positive side is the clean one, and it must not be quietly turned into a pass
        self.assertEqual(summ["claims"]["H2"]["dag_cyclic_rate"], 0.0)
        self.assertLess(summ["claims"]["H3"]["loop1_cyclic_rate"], 0.75)

    def test_e18_gate_agrees_with_the_correct_label_on_every_graph(self):
        """The re-score in reports/E18_receipts.md 3, recomputed here from the ledger."""
        raw = json.loads((LED / "E18_raw.json").read_text("utf-8"))
        truth = {}
        for i in range(40):
            net, n = dag_graph(SEEDS["DAG"] + i)
            truth["DAG-%02d" % i] = labels.has_cycle(net[0], n)
        for fam, nb in (("LOOP1", 1), ("LOOP2", 2)):
            for i in range(12):
                net, n, _ = loop_graph(SEEDS[fam] + i, nb)
                truth["%s-%02d" % (fam, i)] = labels.has_cycle(net[0], n)
        wrong = [r["tag"] for r in raw["records"]
                 if r["gate"]["has_cycle"] != truth[r["tag"]]]
        self.assertEqual(wrong, [])
        self.assertEqual(sum(1 for v in truth.values() if v), 15)

    def test_e18b_says_fail_and_the_ladder_is_flat(self):
        summ = json.loads((LED / "E18b_summary.json").read_text("utf-8"))
        self.assertEqual(summ["state"], "FAIL")
        rates = [v["loop1_cyclic"] for v in summ["ladder"].values()]
        self.assertEqual(len(set(rates)), 1, "the amplitude ladder was not flat: re-read the receipt")
        self.assertEqual(summ["controls"]["anchor_reproduces_e18"]["ok"], True)


if __name__ == "__main__":
    unittest.main()
