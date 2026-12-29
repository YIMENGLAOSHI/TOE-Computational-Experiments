"""E10b's guards: a refuted hypothesis must stay refuted, and stay readable as what it refutes.

The protocol tested one mechanism - "E03f's rung-to-rung wander is the same arrivals rounded onto a
1/m grid" - and refuted it. The failure mode these tests guard against is the opposite of E10a's:
here the danger is not that a zero gets over-read, but that a FAIL gets quietly softened into
"免费解释" later, or that someone trims the rung set until the model works.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E10b"))

import run_e10b as E10B                                      # noqa: E402


class TestE10bLedger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = ROOT / "evidence" / "ledgers" / "E10b_summary.json"
        cls.have = p.exists()
        cls.d = json.loads(p.read_text("utf-8")) if cls.have else {}

    def test_rung_set_is_exactly_e03f_s(self):
        if not self.have:
            self.skipTest("E10b ledger not present")
        self.assertEqual(self.d["gate"]["rungs"], list(E10B.RUNGS))
        self.assertTrue(self.d["gate"]["rung_set_matches_e03f"])

    def test_both_rounding_rules_fail_together(self):
        """A one-rule failure could be a rounding choice; a two-rule failure is the mechanism."""
        if not self.have:
            self.skipTest("E10b ledger not present")
        self.assertEqual(self.d["states"], {"floor": "FAIL", "round": "FAIL"})
        for rule in ("floor", "round"):
            for k in ("S1", "S2", "S3"):
                self.assertFalse(self.d["claims"][rule][k]["pass"],
                                 f"{rule}/{k} unexpectedly passed: {self.d['claims'][rule][k]}")

    def test_verdict_and_counterexample_are_registered(self):
        if not self.have:
            self.skipTest("E10b ledger not present")
        self.assertEqual(self.d["judgement"]["state"], "FAIL")
        self.assertEqual(self.d["judgement"]["classification"], "rejected")
        # frozen mapping: with all three claims failing, S1 is adjudicated first, and S1 alone is a
        # tolerance failure -> tool_wrong. The substantive refutation lives in S2/S3, and the doc
        # says so, so the label is not allowed to drift into definition_wrong here.
        self.assertEqual(self.d["judgement"]["failure_type"], "tool_wrong")
        self.assertFalse(self.d["claims"]["floor"]["S2"]["pass"])
        self.assertFalse(self.d["claims"]["floor"]["S3"]["pass"])
        neg = (ROOT / "evidence" / "ledgers" / "negative_results.jsonl").read_text("utf-8")
        self.assertIn("E10b-rung-dwell", neg)

    def test_prereg_records_the_vocabulary_mapping(self):
        """The prereg names the failure vocabulary it maps into, so the label is not a post-hoc pick."""
        if not self.have:
            self.skipTest("E10b ledger not present")
        pre = (ROOT / "experiments" / "E10b" / "PREREGISTRATION.md").read_text("utf-8")
        self.assertIn("tool_wrong", pre)
        self.assertIn("definition_wrong", pre)

    def test_deviations_are_larger_than_one_lattice_step_at_the_worst_rung(self):
        if not self.have:
            self.skipTest("E10b ledger not present")
        dev = self.d["claims"]["floor"]["S2"]["per_rung"]
        worst = max(dev, key=lambda m: dev[m])
        self.assertEqual(worst, "64", f"worst rung moved: {dev}")
        self.assertGreater(dev[worst], self.d["lattice_gap_used"])


class TestE10bRecompute(unittest.TestCase):
    def test_probe_reproduces_itself(self):
        summary = E10B.run()
        self.assertNotIn("quarantined", summary)
        self.assertEqual(summary["judgement"]["state"], "FAIL")

    def test_controls_fire(self):
        summary = E10B.run()
        self.assertTrue(all(c["ok"] for c in summary["controls"]), summary["controls"])


if __name__ == "__main__":
    unittest.main()
