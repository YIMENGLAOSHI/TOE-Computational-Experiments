"""E32: a direction flip - one is enough, and one invented edge is nearly as bad.

Pins the FAIL and the contrast it rests on: a single flipped edge closes a cycle on 64.8% of the
acyclic twins, and a single invented edge on 56.9% - my prereg said flips would be far more poisonous
and that an invented edge would stay under 30%.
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
from experiments.E32 import run_e32  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFlippedReading(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E32_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_which_claims_fell(self):
        self.assertEqual(self.s["state"], "FAIL")
        for held in ("W3", "W4", "W5"):
            self.assertTrue(self.s["claims"][held]["pass"], held)
        for fell in ("W1", "W2"):
            self.assertFalse(self.s["claims"][fell]["pass"], fell)

    def test_one_flip_is_almost_always_enough(self):
        w1 = self.s["claims"]["W1"]
        self.assertEqual((w1["cycles"], w1["trials"]), (622, 960))
        self.assertAlmostEqual(w1["share"], 0.6479, places=4)

    def test_one_invented_edge_is_nearly_as_bad_which_is_the_surprise(self):
        w2 = self.s["claims"]["W2"]
        self.assertEqual((w2["cycles"], w2["trials"]), (546, 960))
        self.assertAlmostEqual(w2["share"], 0.5687, places=4)
        gap = self.s["claims"]["W1"]["share"] - w2["share"]
        self.assertLess(gap, 0.10, "the flip-vs-invented-edge gap is small, not large")

    def test_the_rate_curve(self):
        fa = {c["f"]: c["share"] for c in self.s["curves"]["false_alarm"]}
        self.assertEqual(fa[0.0], 0.0)
        self.assertAlmostEqual(fa[0.005], 0.2313, places=4)
        self.assertAlmostEqual(fa[0.01], 0.3177, places=4)
        self.assertAlmostEqual(fa[0.05], 0.9292, places=4)
        curve = [fa[f] for f in (0.0, 0.005, 0.01, 0.02, 0.05)]
        self.assertEqual(curve, sorted(curve))

    def test_existence_does_not_fall_on_the_ring_families(self):
        curve = self.s["curves"]["detect"]
        self.assertTrue(all(c["detected"] == c["graphs"] for c in curve))

    def test_single_flip_on_a_ring_family_always_leaves_a_cycle(self):
        flips = [p for p in self.s["probes"] if p["kind"] == "flip" and p["fam"] in ("A", "B")]
        self.assertEqual(sum(p["cycles"] for p in flips), sum(p["trials"] for p in flips))

    def test_upstream_pin_and_controls(self):
        c2 = self.s["controls"]["C2_upstream_pin"]
        self.assertTrue(c2["ok"])
        self.assertEqual(c2["famA_segments_right"], 12)
        for c in ("C1_coverage", "C2_upstream_pin", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_prereg_hash(self):
        pre = ROOT / "experiments" / "E32" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_flip_rate_is_the_identity_at_zero(self):
        M = {0: {1}, 1: {2}, 2: set()}
        self.assertEqual(run_e32.flip_rate(M, 0.0, seed=3, nodes=sorted(M)), M)

    def test_mutators_never_leave_a_self_loop(self):
        M = {0: {1}, 1: {0, 2}, 2: set()}
        nodes = sorted(M)
        for f in (0.5, 1.0):
            for seed in range(5):
                out = run_e32.flip_rate(M, f, seed=seed, nodes=nodes)
                for u, vs in out.items():
                    self.assertNotIn(u, vs)
        for mut, edge in ((run_e32.flip_one, (0, 1)), (run_e32.add_one, (2, 1))):
            out = mut(M, edge)
            for u, vs in out.items():
                self.assertNotIn(u, vs, mut.__name__)

    def test_decide_still_takes_no_labels(self):
        src = inspect.getsource(dec)
        tree = ast.parse(src)
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        banned = ("ring", "cycle_nodes", "truth", "labels", "expect", "generator")
        self.assertEqual([b for b in banned if b in names], [])


if __name__ == "__main__":
    unittest.main()
