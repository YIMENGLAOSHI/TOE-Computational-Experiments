"""E17 gate - structure and behaviour tests. No integration, no ledger, no truth labels.

unittest, not pytest: CI runs `unittest discover` without pytest installed, and a
function-style pytest module contributes zero tests there (a gate that never runs).
"""
from __future__ import annotations

import ast
import inspect
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E17 import gate  # noqa: E402


class GateMayNotSeeTopology(unittest.TestCase):

    def test_gate_module_never_touches_topology(self):
        """PREREG 4.5 / 5: the gate may only see (node, b, reading).

        Structural test on the source: no edge table, no cycle set, no label names appear
        anywhere in the module. If someone later feeds topology in, this test fails before
        any number is reported.
        """
        src = inspect.getsource(gate)
        tree = ast.parse(src)
        banned = {"par", "edges", "added", "cycle_nodes", "acyclic", "truth", "label", "is_cycle"}
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        self.assertFalse(names & banned)


class GateBehaviour(unittest.TestCase):

    def test_owned_collapse_is_not_a_cycle(self):
        """A slow ancestor: three nodes collapse onto b_0 while their own b differ by > 20%.

        entries = 0.05 (the ancestor), 0.30, 0.32, 0.34 (the descendants, all reading 0.0501).
        The collapse is real, the b spread is 580%, and the value is owned by node 0 -> no cycle.
        """
        entries = [(0, 0.0500, 0.0500), (1, 0.30, 0.0501), (2, 0.32, 0.0502), (3, 0.34, 0.0503)]
        g = gate.gate_from_readings(entries)
        self.assertEqual(g["n_collapsed"], 1)
        self.assertGreater(g["clusters"][0]["b_spread"], 0.20)
        self.assertLessEqual(g["clusters"][0]["rho"], gate.BMATCH)
        self.assertFalse(g["fired"])

    def test_unowned_collapse_is_a_cycle(self):
        """A loop: three nodes read 0.20 while their own b are 0.31, 0.37, 0.44 - nobody owns 0.20."""
        entries = [(1, 0.31, 0.2000), (2, 0.37, 0.2005), (3, 0.44, 0.1995)]
        g = gate.gate_from_readings(entries)
        self.assertTrue(g["fired"])
        self.assertGreater(g["worst"]["rho"], gate.BMATCH)

    def test_single_node_or_pair_is_not_a_cluster(self):
        """Two nodes are not a cluster; the signature needs >= 3, same as E16."""
        entries = [(1, 0.31, 0.2000), (2, 0.44, 0.2005)]
        self.assertFalse(gate.gate_from_readings(entries)["fired"])

    def test_cluster_median_is_robust_to_one_outlier(self):
        """The representative value is the median, not the minimum: one stray reading must not steer rho."""
        entries = [(1, 0.30, 0.2000), (2, 0.36, 0.2002), (3, 0.42, 0.2010), (4, 0.10, 0.2049)]
        c = gate.collapse_clusters(entries)[0]
        self.assertEqual(c["n"], 4)
        self.assertLess(abs(c["median_read"] - 0.2006), 5e-3)


if __name__ == "__main__":
    unittest.main()
