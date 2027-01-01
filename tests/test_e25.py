"""E25: the operating point swept over four steps - 96/96 segments still read out, no dose-response.

Z1 fails because there is nothing to drop (all four cells have zero missing pairs), Z4 fails once the
Spearman ranks ties properly. What survives is a much stronger robustness statement about the readout.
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
from experiments.E25 import run_e25  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheRankStatisticHandlesTies(unittest.TestCase):

    def test_all_tied_gives_zero(self):
        self.assertEqual(run_e25.spear([1, 2, 3, 4], [0, 0, 0, 0]), 0.0)

    def test_antitone_and_monotone(self):
        self.assertAlmostEqual(run_e25.spear([1, 2, 3, 4], [4, 3, 2, 1]), -1.0, places=9)
        self.assertAlmostEqual(run_e25.spear([1, 2, 3, 4], [1, 2, 3, 4]), 1.0, places=9)

    def test_partial_ties_use_average_ranks(self):
        # ranks of [1,1,3] are 0.5,0.5,2 -> vs [1,2,3] this is a positive but non-perfect association
        v = run_e25.spear([1, 1, 3], [1, 2, 3])
        self.assertGreater(v, 0.5)
        self.assertLess(v, 1.0)


class TheFrozenVerdictIsFail(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E25_summary.json").read_text("utf-8"))

    def test_state_fail_and_z1_z4_are_the_reasons(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["Z1"]["pass"])
        self.assertFalse(self.s["claims"]["Z4"]["pass"])
        for k in ("Z2", "Z3", "Z5", "Z6"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_no_strict_drop_anywhere(self):
        z1 = self.s["claims"]["Z1"]
        self.assertEqual(set(z1["sums_by_lambda"].values()), {0})
        self.assertTrue(z1["monotone_nonincreasing"])
        self.assertFalse(z1["strict_drop_somewhere"])

    def test_spearman_is_exactly_zero_not_negative(self):
        self.assertEqual(self.s["claims"]["Z4"]["spearman_missing_vs_xstar"], 0.0)

    def test_the_knob_did_move(self):
        z6 = self.s["claims"]["Z6"]
        self.assertGreaterEqual(z6["drop_1_to_3"], 0.03)
        self.assertEqual(z6["x_star_max_mean_by_lambda"]["1.0"], 0.9853)

    def test_prereg_sha_and_controls(self):
        pre = ROOT / "experiments" / "E25" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class TheReadoutHeldOverTheWholeSweep(unittest.TestCase):

    def test_96_of_96_segments_complete_and_no_missing_pairs(self):
        recs = json.loads((LED / "E25_raw.json").read_text("utf-8"))["records"]
        segs = [s for r in recs for s in r["per_segment"]]
        self.assertEqual(len(recs), 32)
        self.assertEqual(len(segs), 96)
        self.assertEqual(sum(1 for s in segs if s["complete"]), 96)
        self.assertEqual(sum(r["missing_pairs"] for r in recs), 0)

    def test_every_segment_size_equals_its_length(self):
        recs = json.loads((LED / "E25_raw.json").read_text("utf-8"))["records"]
        for r in recs:
            for s in r["per_segment"]:
                self.assertEqual(s["largest"], s["k"], r["tag"])

    def test_the_operating_point_actually_covered_a_wide_range(self):
        recs = json.loads((LED / "E25_raw.json").read_text("utf-8"))["records"]
        xs = [r["x_star_max"] for r in recs]
        self.assertLess(min(xs), 0.65)
        self.assertGreater(max(xs), 0.99)

    def test_the_hole_rate_across_all_rounds_is_a_rare_tail(self):
        e24 = json.loads((LED / "E24_raw.json").read_text("utf-8"))["records"]
        e24b = json.loads((LED / "E24b_raw.json").read_text("utf-8"))["records"]
        e25 = json.loads((LED / "E25_raw.json").read_text("utf-8"))["records"]
        fan1 = [r for r in e24 if r["fanout"] == 1] + e24b + e25
        self.assertEqual(len(fan1), 44)
        self.assertEqual(sum(1 for r in fan1 if r["holes"]), 2)
        fan0 = [r for r in e24 if r["fanout"] == 0]
        self.assertEqual(len(fan0), 8)
        self.assertEqual(sum(1 for r in fan0 if r["holes"]), 0)


class TheGateStaysLabelBlind(unittest.TestCase):

    def test_decide_untouched(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("lambda_s", "lam", "fanout", "segments"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
