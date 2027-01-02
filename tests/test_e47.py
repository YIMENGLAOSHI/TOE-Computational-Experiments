"""E47: the n=8 prediction misses, k=9 still lands, and the (1-pi)^3 mechanism is falsified.

E46 predicted the n=7 rung from a two-point exponential and hit it. This round predicted n=8 the same way,
wrote 0.0050 down before running, and measured 0.007873 - a miss of 0.00287 against a frozen bar of 0.0025.
So the ladder is fittable, not predictable: the exponential thins the tail at the turn.

The k axis did not break: k=9 reads 0.001933 against a structure value of 0.00196671, off by 3.4e-5, with
purity down to 2.2e-3 and the conditional closure rate up to 0.913.

The mechanism guess - that f3 is the chance that three pure edges each find no closing partner, i.e.
(1-pi)^3 - is falsified twice over: it overestimates by 20-104x on all four lattices, and the implied
decay rate b_pi is negative, so it cannot produce a decaying ladder at all.

The provenance tests matter as much as the numbers here: commit 5425440 landed with eight tracked files
truncated to 0 bytes (this test file and the runner among them) and CI stayed green. The last class below
pins that the ledger says so, and that the empty-file gate which would have caught it exists and runs.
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

from experiments.E47 import run_e47  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


def led():
    return json.loads((LED / "E47_summary.json").read_text("utf-8"))


class TheN8PredictionMisses(unittest.TestCase):

    def setUp(self):
        self.s = led()
        self.w1 = self.s["claims"]["W1"]

    def test_w1_fails(self):
        self.assertFalse(self.w1["pass"])

    def test_the_frozen_prediction_is_still_the_frozen_one(self):
        self.assertEqual(self.w1["pred_n8_frozen"], 0.0050)

    def test_the_miss_is_bigger_than_the_bar(self):
        self.assertAlmostEqual(self.w1["obs_n8"], 0.007873, places=6)
        self.assertAlmostEqual(self.w1["diff"], 0.002873, places=6)
        self.assertGreater(self.w1["diff"], self.w1["tol"])

    def test_direction_and_identity_still_hold(self):
        self.assertTrue(self.w1["direction_ok"])
        self.assertTrue(self.w1["no_m1"])
        self.assertLess(self.w1["obs_n8"], 0.008707)

    def test_the_bin_was_filled(self):
        self.assertEqual(self.w1["graphs"], 150)
        self.assertGreater(self.w1["bin"]["sampled"], 30000)

    def test_the_last_step_is_the_small_one(self):
        # 0.015487 -> 0.008707 -> 0.007873 : the exponential expected it to keep falling as fast
        steps = [0.026518 - 0.015487, 0.015487 - 0.008707, 0.008707 - self.w1["obs_n8"]]
        self.assertLess(steps[-1], steps[-2] / 2)


class K9StillLands(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_w2_passes(self):
        self.assertTrue(self.w2["pass"])

    def test_agreement_is_a_few_parts_in_a_hundred_thousand(self):
        self.assertLessEqual(self.w2["diff"], 1e-4)
        self.assertAlmostEqual(self.w2["obs"], 0.001933, places=6)

    def test_purity_and_conditioning_moved_opposite(self):
        self.assertLess(self.w2["pure_fraction"], 0.0025)
        self.assertGreater(self.w2["cond"], 0.90)

    def test_five_hundred_thousand_replicates_each(self):
        self.assertEqual(led()["controls"]["C1_census"]["k9_calls"], 1200000)


class ThePiMechanismIsFalsified(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_fails(self):
        self.assertFalse(self.w3["pass"])

    def test_the_model_overestimates_by_orders_of_magnitude(self):
        for r in self.w3["rungs"].values():
            self.assertGreater(r["abs_diff"], 0.4)
            self.assertGreater(r["f3_model"] / r["frac_m3"], 20)

    def test_the_implied_decay_rate_is_negative(self):
        self.assertLess(self.w3["b_pi"], 0)
        self.assertFalse(self.w3["b_pi_in_window"])

    def test_pi_falls_with_the_lattice(self):
        pi = [self.w3["rungs"][n]["pi"] for n in ("5", "6", "7", "8")]
        self.assertEqual(pi, sorted(pi, reverse=True))

    def test_every_pure_pair_was_enumerated(self):
        pairs = [self.w3["rungs"][n]["pure_pairs"] for n in ("5", "6", "7", "8")]
        self.assertEqual(pairs, [6919, 9777, 12220, 19920])

    def test_the_published_rungs_reproduce(self):
        self.assertTrue(self.w3["reproduce_ok"])
        for n, pub in (("5", 0.026518), ("6", 0.015487), ("7", 0.008707)):
            self.assertEqual(self.w3["rungs"][n]["frac_m3"], pub)


class TheProvenanceIsWrittenDown(unittest.TestCase):

    def test_the_deviations_are_in_the_ledger(self):
        devs = led()["deviations"]
        self.assertEqual(len(devs), 1)
        self.assertEqual(devs[0]["first_pass"], 453004)
        self.assertEqual(devs[0]["corrected_to"], 453000)
        self.assertEqual(devs[0]["corrected_f3"], 0.015487)

    def test_the_provenance_note_says_what_happened(self):
        note = led()["provenance_note"]
        self.assertIn("5425440", note)
        self.assertIn("empty", note)

    def test_the_receipts_say_it_too(self):
        txt = (ROOT / "reports" / "E47_receipts.md").read_text("utf-8")
        self.assertIn("5425440", txt)
        self.assertIn("0 字节", txt)
        self.assertIn("check_no_empty_files.py", txt)

    def test_the_empty_file_gate_is_wired_into_ci(self):
        yml = (ROOT / ".github" / "workflows" / "ci.yml").read_text("utf-8")
        self.assertIn("ci/check_no_empty_files.py", yml)


class TheHygiene(unittest.TestCase):

    def test_prereg_frozen(self):
        b = (ROOT / "experiments" / "E47" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e47.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())

    def test_independent_predicate_agrees(self):
        self.assertTrue(led()["controls"]["C6_independent_predicate"]["ok"])

    def test_empty_dose_never_rings(self):
        self.assertTrue(led()["controls"]["C2_empty_dose"]["ok"])

    def test_the_verdict_is_fail(self):
        self.assertEqual(led()["state"], "FAIL")


if __name__ == "__main__":
    unittest.main()
