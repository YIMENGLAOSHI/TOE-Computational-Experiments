"""E31: correlated (per-row) noise - the same reading, the opposite failure mode.

Pins the two curves the FAIL rests on: lost rows never manufacture a cycle (0 false alarms in 4824
replicas, detection flat at 36/36 even at q = 0.20), while swapped rows do, but far more slowly than
E30's independent noise (6.0% at q = 1% against 57.0% at p = 1%).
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
from experiments.E31 import run_e31  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheCorrelatedReading(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E31_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_which_claims_fell(self):
        self.assertEqual(self.s["state"], "FAIL")
        for held in ("W1", "W2", "W5"):
            self.assertTrue(self.s["claims"][held]["pass"], held)
        for fell in ("W3", "W4"):
            self.assertFalse(self.s["claims"][fell]["pass"], fell)

    def test_lost_rows_cannot_manufacture_a_cycle(self):
        fa = {c["q"]: c["false_alarms"] for c in self.s["curves"]["drop_false_alarm"]}
        self.assertEqual(sum(fa.values()), 0)
        self.assertEqual(self.s["claims"]["W1"]["false_alarms"], 0)

    def test_lost_rows_do_not_even_cost_existence(self):
        curve = self.s["curves"]["drop_detect"]
        self.assertTrue(all(c["detected"] == c["graphs"] for c in curve))
        self.assertTrue(self.s["claims"]["W2"]["pass"])

    def test_swapped_rows_fire_but_slower_than_independent_noise(self):
        fa = {c["q"]: c["share"] for c in self.s["curves"]["swap_false_alarm"]}
        self.assertAlmostEqual(fa[0.01], 0.0604, places=4)
        self.assertAlmostEqual(fa[0.02], 0.125, places=4)
        self.assertAlmostEqual(fa[0.2], 0.625, places=4)
        # E30's independent flip at p = 1% was 57.0%: an order of magnitude apart
        e30 = json.loads((LED / "E30_summary.json").read_text("utf-8"))
        indep = {c["p"]: c["false_alarm_share"] for c in e30["specificity_curve"]}
        self.assertGreater(indep[0.01], 5 * fa[0.01])

    def test_length_equality_dies_immediately_under_dropped_rows(self):
        w3 = self.s["claims"]["W3"]
        self.assertEqual(w3["right"], 0)
        self.assertEqual(w3["of"], 12)
        self.assertFalse(w3["pass"])

    def test_upstream_pin_holds_for_both_arms(self):
        c2 = self.s["controls"]["C2_upstream_pin"]
        self.assertTrue(c2["ok"])
        for arm in ("drop", "swap"):
            self.assertEqual(c2["per_arm"][arm]["famA_detected"], 12, arm)
            self.assertEqual(c2["per_arm"][arm]["famB_is_k"], 4, arm)

    def test_instrument_and_prereg(self):
        self.assertEqual(self.s["instrument"]["eps"], 0.05)
        self.assertEqual(self.s["instrument"]["theta"], 1e-9)
        pre = ROOT / "experiments" / "E31" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_controls(self):
        for c in ("C1_coverage", "C2_upstream_pin", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_models_never_leave_a_self_loop(self):
        M = {0: {1}, 1: {0, 2}, 2: set()}
        nodes = sorted(M)
        for q in (0.5, 1.0):
            for seed in range(5):
                for f in (run_e31.drop_rows, run_e31.swap_rows):
                    out = f(M, q, seed=seed, nodes=nodes)
                    for u, vs in out.items():
                        self.assertNotIn(u, vs, "self-loop from %s" % f.__name__)

    def test_q_zero_is_the_identity_for_both_arms(self):
        M = {0: {1}, 1: set()}
        nodes = sorted(M)
        self.assertEqual(run_e31.drop_rows(M, 0.0, seed=1, nodes=nodes), M)
        self.assertEqual(run_e31.swap_rows(M, 0.0, seed=1, nodes=nodes), M)

    def test_decide_still_takes_no_labels(self):
        src = inspect.getsource(dec)
        tree = ast.parse(src)
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        banned = ("ring", "cycle_nodes", "truth", "labels", "expect", "generator")
        self.assertEqual([b for b in banned if b in names], [])


if __name__ == "__main__":
    unittest.main()
