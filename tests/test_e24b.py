"""E24b: with the operating point really pulled down, not one pair goes missing - PASS, thin margin.

unittest only (CI runs `unittest discover` without pytest).
"""
from __future__ import annotations

import hashlib
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

LED = ROOT / "evidence" / "ledgers"


class TheFrozenVerdictIsPass(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E24b_summary.json").read_text("utf-8"))

    def test_state_pass_and_all_claims(self):
        self.assertEqual(self.s["state"], "PASS")
        for k in ("Y1", "Y2", "Y3", "Y4"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_zero_missing_pairs_over_twelve_segments(self):
        y2 = self.s["claims"]["Y2"]
        self.assertEqual(y2["missing_pairs"], 0)
        self.assertEqual(y2["segments"], 12)

    def test_the_drop_is_real_but_thin(self):
        y4 = self.s["claims"]["Y4"]
        self.assertGreaterEqual(y4["drop"], 0.02)
        self.assertLess(y4["drop"], 0.05)      # recorded as "thin" in the receipts, pinned here

    def test_prereg_sha_and_controls(self):
        pre = ROOT / "experiments" / "E24b" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C5_determinism",
                  "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_e24_numbers_are_read_not_rewritten(self):
        e24 = json.loads((LED / "E24_summary.json").read_text("utf-8"))
        self.assertEqual(e24["cells_summary"]["(1,1.0)"]["x_star_max_mean"],
                         self.s["claims"]["Y4"]["reference_(1,1.0)"])
        self.assertEqual(e24["cells_summary"]["(1,1.0)"]["holes"], 1)


if __name__ == "__main__":
    unittest.main()
