"""E35: the false-alarm rate computed before the run, and inverted back into a count of fake edges.

Pins the closed form (0 free parameters: c/N from the base reading's reachability), the ladder it
predicts for k = 1,2,3, whether "without replacement" beats E33's union approximation, the inversion
quality, and the per-graph rank correlation. The gate that decides a verdict (`decide`) must not see
any label or construction flag - pinned by AST.
"""
from __future__ import annotations

import ast
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E35 import run_e35  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheClosedForm(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E35_summary.json").read_text("utf-8"))

    def test_state_and_which_claims_fell(self):
        self.assertIn(self.s["state"], ("PASS", "FAIL"))
        for name in ("W1", "W2", "W3", "W4", "W5"):
            self.assertIn("pass", self.s["claims"][name])

    def test_model_has_no_free_parameters(self):
        self.assertEqual(self.s["model"]["free_parameters"], 0)
        self.assertEqual(self.s["model"]["c_on"], "measured noiseless base M")

    def test_the_ladder_is_strictly_increasing(self):
        ladder = self.s["claims"]["W2"]["ladder"]
        preds = [x["pred"] for x in ladder]
        self.assertEqual(preds, sorted(preds))
        self.assertTrue(all(a < b for a, b in zip(preds, preds[1:])))

    def test_exact_model_reproduces_the_share_it_predicts(self):
        # the closed form is what is under test: whatever the verdict, it must not be far off
        for cell in self.s["cells"]:
            gap = abs(cell["share"] - cell["pred_exact"])
            self.assertLessEqual(gap, 0.10, (cell["k"], gap))

    def test_without_replacement_never_loses_to_the_union_bound(self):
        # sampling k edges from a finite pool is more concentrated than k independent draws, so the
        # exact form sits at or above the union approximation. (That is why "exact is better" was a
        # reasonable guess to make - and why W3 failing on 0.24 pp is about the missing term, not the
        # direction of this inequality.)
        for cell in self.s["cells"]:
            self.assertGreaterEqual(cell["pred_exact"], cell["pred_union"] - 1e-12)

    def test_inversion_thresholds_are_the_frozen_ones(self):
        w4 = self.s["claims"]["W4"]
        self.assertEqual(w4["threshold_mean"], 0.35)
        self.assertEqual(w4["threshold_max"], 0.90)
        if w4["cells_used"]:
            self.assertIsNotNone(w4["mean_err"])

    def test_rank_correlation_is_computed_on_all_graphs(self):
        self.assertEqual(self.s["claims"]["W5"]["n"], self.s["controls"]["C6_ledger_selfconsistent"]["checked"])

    def test_empty_dose_is_clean(self):
        self.assertTrue(self.s["controls"]["C2_empty_dose"]["ok"])
        self.assertEqual(self.s["controls"]["C2_empty_dose"]["residual_false_alarms"], 0)

    def test_prereg_is_still_the_frozen_one(self):
        import hashlib
        b = (ROOT / "experiments" / "E35" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), self.s["prereg_sha256"])
        self.assertNotIn(b"\r\n", b)


class TheArithmetic(unittest.TestCase):

    def test_exact_formula_vs_enumeration(self):
        # a tiny case small enough to enumerate: N = 10 non-edges, c = 4 closing ones, k = 2
        N, c, k = 10, 4, 2
        tot = math.comb(N, k)
        good = math.comb(N - c, k)
        self.assertAlmostEqual(run_e35.pred_exact(N, c, k), 1 - good / tot, places=12)
        self.assertGreaterEqual(run_e35.pred_exact(N, c, k), run_e35.pred_union(N, c, k) - 1e-12)

    def test_inversion_round_trips_on_the_union_form(self):
        # the inversion inverts 1-(1-p)^k, which is the union form; round-trip it there
        N, c, k = 200, 50, 3
        r = run_e35.pred_union(N, c, k)
        self.assertAlmostEqual(run_e35.invert(r, c / N), k, places=6)

    def test_exact_form_sits_above_the_union_form(self):
        N, c, k = 200, 50, 3
        self.assertGreater(run_e35.pred_exact(N, c, k), run_e35.pred_union(N, c, k))

    def test_clip_rule_is_the_frozen_one(self):
        r, clipped = run_e35.share_clip(40, 40)
        self.assertTrue(clipped)
        self.assertAlmostEqual(r, 1 - 0.5 / 40, places=12)
        r2, clipped2 = run_e35.share_clip(0, 40)
        self.assertTrue(clipped2)
        self.assertAlmostEqual(r2, 0.5 / 40, places=12)


class TheGateStaysBlind(unittest.TestCase):

    def test_decide_does_not_mention_labels_or_constructions(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        tree = ast.parse(src)
        names = set()
        for node in ast.walk(tree):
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
        src = (ROOT / "experiments" / "E35" / "run_e35.py").read_text("utf-8")
        self.assertNotIn('meta["ring"]', src)
        self.assertNotIn("with_ring", src)


if __name__ == "__main__":
    unittest.main()
