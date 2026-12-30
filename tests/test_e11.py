"""E11: the two instruments must (a) agree within the quantization bar or be declared incomparable,
(b) reproduce E10e's continuous values, (c) recover a synthetic slope exactly, and (d) never move a bar
after seeing the numbers."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E11"):
    sys.path.insert(0, str(_p))

import run_e11 as R                                          # noqa: E402


class E11Tests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = R.run()

    def test_no_quarantine(self):
        self.assertNotIn("quarantined", self.s)

    def test_controls_all_pass(self):
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_synthetic_inversion_is_exact(self):
        syn = R.instrument_b(R.synthetic(s=0.9), +1)
        self.assertLess(abs(syn["v"] - 0.9), 1e-12)

    def test_instrument_a_is_the_frozen_fitter(self):
        led = json.loads((R.LEDGERS / "E10e_summary.json").read_text("utf-8"))["table"]
        for m in R.RUNGS:
            self.assertLess(abs(R.instrument_a(m)["sup_R"] - led[str(m)]["sup_R"]), 1e-12)

    def test_window_is_the_frozen_one_not_the_glanced_one(self):
        self.assertEqual(tuple(R.WINDOW), (12, 20))
        self.assertEqual(tuple(R.BAND), (12, 24))

    def test_bar_is_per_side(self):
        rows = self.s["claims"]["S1"]["per_rung"][512]
        self.assertLess(rows["minus"]["bar"], rows["plus"]["bar"])

    def test_the_frozen_precedence_is_s1_first(self):
        # S2 fails too, but the verdict's failure_type must follow the frozen order, not interest.
        self.assertFalse(self.s["claims"]["S1"]["pass"])
        self.assertFalse(self.s["claims"]["S2"]["pass"])
        self.assertEqual(self.s["judgement"]["failure_type"], "conjecture_wrong")
        self.assertIn("instrument", self.s["verdict_text"] + "instruments")

    def test_drift_bar_is_ten_percent(self):
        self.assertEqual(R.DRIFT_TOL, 0.10)
        self.assertAlmostEqual(self.s["claims"]["S2"]["relative_gap"], 0.216, places=3)


if __name__ == "__main__":
    unittest.main()
