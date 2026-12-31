"""E24: two candidate mechanisms, four cells, and both of my predictions failed.

What the cells say: holes only where the cycle nodes carry an extra out-edge (2/8 graphs), never without
it (0/24 segments); and the "ceiling" knob had no travel, so its claim was never tested.
unittest only (CI runs `unittest discover` without pytest).
"""
from __future__ import annotations

import ast
import hashlib
import inspect
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E22 import decide as dec  # noqa: E402
from experiments.E24 import generators, run_e24  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheKnobsAreWhatTheyClaim(unittest.TestCase):

    def test_fanout_adds_exactly_one_leaf_per_cycle_node(self):
        (net, n), meta = generators.case("(1,1.0)-0")
        self.assertEqual(n, 31)
        self.assertEqual(len(meta["leaves"]), 15)
        for v, leaf in meta["leaves"].items():
            self.assertEqual([u for u, _ in net[0][leaf]], [v])
            self.assertEqual([u for u, _ in net[0][leaf]][0], v)

    def test_no_fanout_means_sixteen_nodes(self):
        (net, n), meta = generators.case("(0,1.0)-0")
        self.assertEqual(n, 16)
        self.assertEqual(meta["leaves"], {})

    def test_lambda_scaling_moves_every_rate(self):
        (_n1, m1), (_n2, m2) = generators.case("(0,1.0)-0"), generators.case("(0,0.5)-0")
        self.assertEqual(m1["lam_scale"], 1.0)
        self.assertEqual(m2["lam_scale"], 0.5)
        # same seed, only lam_scale differs -> every rate is exactly halved
        net1 = generators.segments_chain(94000, fanout=0, lam_scale=1.0)[0]
        net2 = generators.segments_chain(94000, fanout=0, lam_scale=0.5)[0]
        self.assertEqual(net1[1], net2[1])          # same weights
        for v in net1[2]:
            self.assertAlmostEqual(net2[2][v], 0.5 * net1[2][v], places=12)

    def test_leaves_are_dead_ends_and_source_is_pure(self):
        (net, n), meta = generators.case("(1,1.0)-0")
        par = net[0]
        self.assertEqual(par[0], [])
        leaf_set = set(meta["leaves"].values())
        for v, leaf in meta["leaves"].items():
            self.assertEqual([u for u, _ in par[leaf]], [v])   # its one incoming edge is its cycle node
            # a leaf has no out-edges: no other node lists it as a predecessor
            for other in par:
                self.assertNotIn(leaf, [u for u, _ in par[other]],
                                 "leaf %d has an out-edge into %d" % (leaf, other))
        self.assertTrue(leaf_set.isdisjoint(set(range(1, 16))))


class TheFrozenVerdictIsFailAndBothPredictionsDied(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E24_summary.json").read_text("utf-8"))

    def test_state_fail_and_the_two_failures_are_x2_x3(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["X2"]["pass"])
        self.assertFalse(self.s["claims"]["X3"]["pass"])
        for k in ("X1", "X4", "X5"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_holes_only_in_the_fanout_cells(self):
        cs = self.s["cells_summary"]
        self.assertEqual(cs["(0,1.0)"]["holes"], 0)
        self.assertEqual(cs["(0,0.5)"]["holes"], 0)
        self.assertEqual(cs["(1,1.0)"]["holes"], 1)
        self.assertEqual(cs["(1,0.5)"]["holes"], 1)
        self.assertEqual(cs["(0,1.0)"]["complete_segments"], 12)
        self.assertEqual(cs["(0,0.5)"]["complete_segments"], 12)

    def test_the_ceiling_knob_had_no_travel(self):
        cs = self.s["cells_summary"]
        self.assertLess(cs["(0,0.5)"]["x_star_max_mean"] - cs["(0,1.0)"]["x_star_max_mean"], 0.01)

    def test_hole_keeps_the_block_size_and_loses_pairs(self):
        recs = json.loads((LED / "E24_raw.json").read_text("utf-8"))["records"]
        holed = [r for r in recs if r["holes"]]
        self.assertEqual(len(holed), 2)
        for r in holed:
            bad = [s for s in r["per_segment"] if not s["complete"]]
            self.assertEqual(len(bad), 1)
            self.assertEqual(bad[0]["largest"], bad[0]["k"])       # size read out correctly
            self.assertLess(bad[0]["pairs"], bad[0]["pairs_full"])  # pairs incomplete

    def test_prereg_sha_and_controls(self):
        pre = ROOT / "experiments" / "E24" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class TheGateStaysLabelBlind(unittest.TestCase):

    def test_decide_is_untouched_by_this_round(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("fanout", "lam_scale", "leaves", "segments"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
