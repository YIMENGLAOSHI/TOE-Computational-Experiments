"""E33: the false-alarm rate decomposed - exactly k invented edges, and a drop rate d set separately.

Pins the ladder (0 / 56.6 / 81.6 / 92.1 % for k = 0..3, which is the independent-union law 1-(1-0.566)^k
to within a point), the negative result that dropping true edges barely matters (3.1 pp at d = 5%,
against my bet of >= 10 pp), and the post-hoc resolution of the E30 coincidence.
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
from experiments.E33 import run_e33  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheDoseTable(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E33_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_which_claims_fell(self):
        self.assertEqual(self.s["state"], "FAIL")
        for held in ("W1", "W3", "W4"):
            self.assertTrue(self.s["claims"][held]["pass"], held)
        for fell in ("W2", "W5"):
            self.assertFalse(self.s["claims"][fell]["pass"], fell)

    def test_the_ladder_follows_the_union_law(self):
        shares = self.s["claims"]["W1"]["shares"]
        self.assertEqual(shares[0], 0.0)
        self.assertAlmostEqual(shares[1], 0.5656, places=4)
        self.assertAlmostEqual(shares[2], 0.8156, places=4)
        self.assertAlmostEqual(shares[3], 0.9208, places=4)
        one = shares[1]
        for k in (2, 3):
            self.assertAlmostEqual(shares[k], 1 - (1 - one) ** k, places=2)

    def test_missing_edges_barely_matter(self):
        w2 = self.s["claims"]["W2"]
        self.assertAlmostEqual(w2["share_d0"], 0.5656, places=4)
        self.assertAlmostEqual(w2["share_d05"], 0.5344, places=4)
        self.assertLess(w2["drop_pp"], 10.0)

    def test_the_monotonicity_claim_fails_on_noise_not_on_a_real_turn(self):
        v = self.s["claims"]["W5"]["violations"]
        self.assertTrue(v)
        self.assertTrue(all(x["dir"] == "d" for x in v), "only the drop direction wiggles")
        self.assertLessEqual(max(abs(x["to"] - x["from"]) for x in v), 0.025)

    def test_instrument_agrees_with_e32(self):
        w3 = self.s["claims"]["W3"]
        self.assertLess(w3["gap"], 0.01)
        self.assertTrue(w3["pass"])

    def test_the_e30_point_sits_on_the_one_edge_slice(self):
        w4 = self.s["claims"]["W4"]
        self.assertAlmostEqual(w4["e30_p1"], 0.5698, places=4)
        self.assertLess(w4["gap_k1"], 0.01)
        self.assertGreater(w4["gap_k2"], 0.20)

    def test_empty_dose_is_clean(self):
        c2 = self.s["controls"]["C2_empty_dose"]
        self.assertTrue(c2["ok"])
        self.assertEqual(c2["k0d0_false_alarms"], 0)

    def test_controls_and_prereg(self):
        for c in ("C1_coverage", "C2_empty_dose", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)
        pre = ROOT / "experiments" / "E33" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_dose_adds_exactly_k_and_never_a_self_loop(self):
        M = {0: {1}, 1: {2}, 2: set(), 3: set()}
        nodes = sorted(M)
        for k in (0, 1, 2, 3):
            out = run_e33.dose(M, k, 0.0, seed=5, nodes=nodes)
            added = sum(len(out[u] - M[u]) for u in M)
            self.assertEqual(added, k, k)
            for u, vs in out.items():
                self.assertNotIn(u, vs)

    def test_decide_still_takes_no_labels(self):
        src = inspect.getsource(dec)
        tree = ast.parse(src)
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        banned = ("ring", "cycle_nodes", "truth", "labels", "expect", "generator")
        self.assertEqual([b for b in banned if b in names], [])


if __name__ == "__main__":
    unittest.main()
