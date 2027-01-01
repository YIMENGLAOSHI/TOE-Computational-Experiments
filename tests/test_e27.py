"""E27: the price of the readout, frozen as a claim.

Q4 (existence at m=3, threshold 10/12) FAILED at 7/12 - the round stays FAIL. Tests pin what actually
happened, including that failure, and pin the controls that were fixed mid-round.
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

LED = ROOT / "evidence" / "ledgers"


class TheFrozenVerdictIsFail(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E27_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_Q4_is_the_reason(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["Q4"]["pass"])
        self.assertEqual(self.s["claims"]["Q4"]["detected_at_m3"], 7)
        for k in ("Q1", "Q2", "Q3", "Q5", "Q6"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_prereg_sha(self):
        pre = ROOT / "experiments" / "E27" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_all_controls_ok(self):
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class ThePriceIsWhatItMeasured(unittest.TestCase):

    def setUp(self):
        self.recs = json.loads((LED / "E27_raw.json").read_text("utf-8"))["records"]
        self.seg = [r for r in self.recs if r["kind"] == "SEG"]
        self.cha = [r for r in self.recs if r["kind"] == "CHAIN"]

    def test_full_budget_blocks_are_the_segment_lengths(self):
        for r in self.seg:
            self.assertEqual(sorted(r["budgets"]["mfull"]["block_sizes"]),
                             sorted(r["lengths"]), r["tag"])

    def test_half_budget_reads_small_everywhere(self):
        for r in self.seg:
            half = r["budgets"]["mhalf"]["block_sizes"]
            self.assertLess(max(half), max(r["lengths"]), r["tag"])

    def test_pairs_grow_with_budget(self):
        for r in self.recs:
            seq = [r["budgets"][k]["pairs"] for k in ("m2", "m3", "mhalf", "mfull")]
            self.assertEqual(seq, sorted(seq), r["tag"])

    def test_partial_blocks_never_leave_the_full_blocks(self):
        for r in self.recs:
            full = [set(b["nodes"]) for b in r["budgets"]["mfull"]["blocks"]]
            for bk in ("m2", "m3", "mhalf"):
                for b in r["budgets"][bk]["blocks"]:
                    self.assertTrue(any(set(b["nodes"]) <= f for f in full), (r["tag"], bk))

    def test_twins_never_report_a_cycle(self):
        for r in self.cha:
            for bk in ("m2", "m3", "mhalf", "mfull"):
                self.assertFalse(r["budgets"][bk]["has_cycle"], (r["tag"], bk))

    def test_gate_stays_label_blind(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("budget", "lengths", "segment", "kind"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
