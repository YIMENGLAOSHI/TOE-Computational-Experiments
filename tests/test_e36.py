"""E36: the closed form's missing channel (fake edges closing cycles by themselves) and the
resolution formula for the inversion.

Pins the antiparallel-pair prediction, the gain it buys at k = 4, the frozen saturation threshold
that failed at k = 5, and the inversion standard deviation measured over ten batches of 300 replicas
against the closed-form sigma. The gate that decides a verdict must not see any label - pinned by AST.
"""
from __future__ import annotations

import ast
import hashlib
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E36 import run_e36  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheMissingChannel(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E36_summary.json").read_text("utf-8"))
        self.cells = {c["k"]: c for c in self.s["cells"]}

    def test_state_and_claim_keys(self):
        self.assertIn(self.s["state"], ("PASS", "FAIL"))
        for name in ("W1", "W2", "W3", "W4", "W5"):
            self.assertIn("pass", self.s["claims"][name])

    def test_model_still_has_no_free_parameters(self):
        self.assertEqual(self.s["model"]["free_parameters"], 0)
        self.assertEqual(self.s["model"]["c_on"], "measured noiseless base M")
        self.assertIn("q * C(N-2,k-2)/C(N,k)", self.s["model"]["missing_channel"])

    def test_k1_carries_no_pure_channel(self):
        # a single invented edge can only close a cycle through the c-set, so "pure" must be empty
        self.assertEqual(self.cells[1]["pure_noise_cycles"], 0)

    def test_ladder_is_monotone_in_observation(self):
        shares = [self.cells[k]["share"] for k in sorted(self.cells)]
        self.assertEqual(shares, sorted(shares))
        self.assertTrue(all(a < b for a, b in zip(shares, shares[1:])))

    def test_gap_prediction_grows_with_k(self):
        gaps = [self.cells[k]["gap_pred"] for k in sorted(self.cells)]
        self.assertEqual(gaps, sorted(gaps))

    def test_pure_channel_is_capped_by_drawing_no_c_edge(self):
        # the frozen definition of "pure" requires none of the k drawn edges to lie in the c-set,
        # so its share cannot exceed (1 - c/N)^k per graph; checked pooled against the mean cap
        for k, cell in self.cells.items():
            cap = sum((1.0 - g["p"]) ** k for g in self.s["graphs"]) / len(self.s["graphs"])
            self.assertLessEqual(cell["pure_share"], cap + 0.01, (k, cap, cell["pure_share"]))

    def test_w2_gain_is_the_frozen_one(self):
        w2 = self.s["claims"]["W2"]
        self.assertEqual(w2["k"], 4)
        self.assertEqual(w2["threshold_gain"], 0.010)
        self.assertAlmostEqual(w2["gain"], w2["err_plain"] - w2["err_corrected"], places=6)

    def test_w3_threshold_and_verdict_are_recorded(self):
        w3 = self.s["claims"]["W3"]
        self.assertEqual(w3["threshold"], 0.995)
        self.assertEqual([x["k"] for x in w3["cells"]], [5, 6])
        self.assertEqual(w3["pass"], all(x["share"] >= 0.995 for x in w3["cells"]))

    def test_resolution_batches_and_thresholds(self):
        w4 = self.s["claims"]["W4"]
        self.assertEqual(w4["batches"], 30)
        self.assertEqual(w4["threshold_mean"], 0.40)
        self.assertEqual(w4["threshold_max"], 0.80)
        for cell in w4["cells"]:
            self.assertEqual(len([x for x in cell["khats"] if x is not None]), 10)
            self.assertAlmostEqual(cell["sd_measured"] / cell["sd_formula"], cell["ratio"], places=2)

    def test_prereg_is_still_the_frozen_one(self):
        b = (ROOT / "experiments" / "E36" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), self.s["prereg_sha256"])
        self.assertNotIn(b"\r\n", b)


class TheArithmetic(unittest.TestCase):

    def test_gap_formula_matches_enumeration(self):
        # N = 6 non-edges, one antiparallel pair {1,2}, k = 2: only {1->2, 2->1} closes it
        N, q, k = 6, 1, 2
        self.assertAlmostEqual(run_e36.gap_pred(N, q, k), 1 / math.comb(N, 2), places=12)

    def test_gap_formula_is_capped(self):
        self.assertEqual(run_e36.gap_pred(10, 5, 10), 1.0)
        self.assertEqual(run_e36.gap_pred(10, 5, 1), 0.0)

    def test_sigma_formula_round_trips_the_sensitivity(self):
        # sigma = sqrt(r(1-r)/n) / ((1-r)|ln(1-p)|) is the delta method on k_hat = ln(1-r)/ln(1-p)
        p, r, n = 0.567, 0.9, 300.0
        want = 1.0 / ((1 - r) * abs(math.log(1 - p))) * math.sqrt(r * (1 - r) / n)
        self.assertAlmostEqual(run_e36.sigma_pred(r, p, n), want, places=12)
        # quadrupling the replicas halves the sigma
        self.assertAlmostEqual(run_e36.sigma_pred(r, p, 4 * n), want / 2, places=12)

    def test_clip_rule_is_the_frozen_one(self):
        r, clipped = run_e36.share_clip(300, 300)
        self.assertTrue(clipped)
        self.assertAlmostEqual(r, 1 - 0.5 / 300, places=12)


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
        src = (ROOT / "experiments" / "E36" / "run_e36.py").read_text("utf-8")
        self.assertNotIn('meta["ring"]', src)
        self.assertNotIn("with_ring", src)


if __name__ == "__main__":
    unittest.main()
