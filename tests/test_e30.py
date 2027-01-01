"""E30: a noisy reading of M does not make the criterion blind - it makes it say "cycle" always.

Pins the FAIL and the two curves it rests on: sensitivity flat at 100%, specificity collapsing
(0 -> 57% -> 100% false alarms on the acyclic twins as p goes 0 -> 1% -> 20%).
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
from experiments.E30 import run_e30  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheNoisyReading(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E30_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_which_claims_fell(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertTrue(self.s["claims"]["W1"]["pass"])
        self.assertTrue(self.s["claims"]["W4"]["pass"])
        for fell in ("W2", "W3", "W5"):
            self.assertFalse(self.s["claims"][fell]["pass"], fell)

    def test_specificity_collapses(self):
        curve = {c["p"]: c["false_alarm_share"] for c in self.s["specificity_curve"]}
        self.assertEqual(curve[0.0], 0.0)
        self.assertAlmostEqual(curve[0.01], 0.5698, places=4)
        self.assertAlmostEqual(curve[0.02], 0.7812, places=4)
        self.assertEqual(curve[0.2], 1.0)

    def test_sensitivity_never_falls_which_is_the_bad_news(self):
        curve = self.s["claims"]["W4"]["curve"]
        self.assertTrue(all(c["detected"] == c["graphs"] for c in curve))
        # a criterion that answers "cycle" at every noise level carries no information
        self.assertEqual(self.s["claims"]["W5"]["detected"], self.s["claims"]["W5"]["n"])

    def test_length_equality_dies_at_one_percent(self):
        fam_a = self.s["claims"]["W3"]["famA_per_level"]
        self.assertEqual(fam_a["0.01"]["right"], 0)
        self.assertEqual(fam_a["0.02"]["right"], 0)
        # the untidy family looks stable only because its blocks were already too big to move
        self.assertEqual(self.s["claims"]["W3"]["famB_per_level"]["0.01"]["same"], 24)

    def test_upstream_pin_is_a_real_pin(self):
        c2 = self.s["controls"]["C2_upstream_pin"]
        self.assertTrue(c2["ok"])
        self.assertEqual(c2["famA_detected"], 12)
        self.assertEqual(c2["famB_is_k"], 4)

    def test_instrument_and_prereg(self):
        self.assertEqual(self.s["instrument"]["eps"], 0.05)
        self.assertEqual(self.s["instrument"]["theta"], 1e-9)
        pre = ROOT / "experiments" / "E30" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_controls(self):
        for c in ("C1_coverage", "C2_upstream_pin", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_noise_model_never_touches_the_diagonal(self):
        M = {0: {1}, 1: {0, 2}, 2: set()}
        for p in (0.5, 1.0):
            for seed in range(5):
                out = run_e30.corrupt(M, p, seed=seed, nodes=sorted(M))
                for u, vs in out.items():
                    self.assertNotIn(u, vs, "self-loop from the noise model")

    def test_p_zero_is_the_identity(self):
        M = {0: {1}, 1: set()}
        self.assertEqual(run_e30.corrupt(M, 0.0, seed=1, nodes=sorted(M)), M)

    def test_decide_still_takes_no_labels(self):
        src = inspect.getsource(dec)
        tree = ast.parse(src)
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        banned = ("ring", "cycle_nodes", "truth", "labels", "expect", "generator")
        self.assertEqual([b for b in banned if b in names], [])


if __name__ == "__main__":
    unittest.main()
