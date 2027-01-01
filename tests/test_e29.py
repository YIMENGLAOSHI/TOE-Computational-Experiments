"""E29: a 10% ruler is blind on this system. Pins the FAIL and the magnitude table it rests on."""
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


class TheBlindRulerRound(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E29_summary.json").read_text("utf-8"))

    def test_state_is_fail_with_zero_detection(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertEqual(self.s["claims"]["U1"]["detected"], 0)
        self.assertEqual(self.s["claims"]["U3"]["right"], 0)

    def test_instrument_is_the_coarse_one(self):
        self.assertEqual(self.s["instrument"], {"eps": 0.2, "theta": 0.1})

    def test_prereg_sha(self):
        pre = ROOT / "experiments" / "E29" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_controls(self):
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class TheFineRulerRound(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E29b_summary.json").read_text("utf-8"))

    def test_existence_transfers_but_length_does_not(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertEqual(self.s["claims"]["V1"]["detected"], 24)
        self.assertEqual(self.s["claims"]["V2"]["clean"], 24)
        self.assertEqual(self.s["claims"]["V3"]["right"], 4)
        self.assertEqual(self.s["claims"]["V4"]["no_fake"], 24)

    def test_instrument_is_the_fine_one(self):
        self.assertEqual(self.s["instrument"], {"eps": 0.05, "theta": 1e-09})

    def test_prereg_sha(self):
        pre = ROOT / "experiments" / "E29b" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_gate_stays_label_blind(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("ring", "planted", "with_ring", "meta"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
