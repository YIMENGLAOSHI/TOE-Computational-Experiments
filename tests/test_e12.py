"""E12: the per-hop delay must respect the cone, approach a plateau, put the band speed above the
plateau speed, and keep that plateau after the 1/m booking delay is removed. The last two are the
claims; the first is the instrument. Also: a claim that passes exactly on the bar must say so."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E12"):
    sys.path.insert(0, str(_p))

import run_e12 as R                                          # noqa: E402


class E12Tests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = R.run()

    def test_no_quarantine(self):
        self.assertNotIn("quarantined", self.s)

    def test_controls_pass(self):
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_delta_one_is_the_cone_plus_one_substep(self):
        for m in R.RUNGS:
            for sd in ("+", "-"):
                d1 = self.s["delta"][f"m{m}{sd}"][1]
                self.assertAlmostEqual(d1, 1.0 + 1.0 / m, places=12)

    def test_plateau_sits_below_the_band_speed(self):
        for m in R.RUNGS:
            for sd in ("+", "-"):
                row = self.s["claims"]["S2"]["rows"][f"m{m}{sd}"]
                self.assertLess(row["v_inf"], row["v_band"])
                self.assertLess(row["gap"], 1e-2)

    def test_at_the_bar_is_reported_not_hidden(self):
        # if either claim is exactly on its bar, the verdict text has to say so
        d = self.s["diagnostics"]
        if "S1" in d["claims_at_the_bar"] or "S3" in d["claims_at_the_bar"]:
            self.assertIn("at the bar", self.s["verdict_text"])
        self.assertEqual(d["claims_at_the_bar"], sorted(d["claims_at_the_bar"]))

    def test_window_and_plateau_are_the_frozen_ones(self):
        self.assertEqual(tuple(self.s["window"]), (1, 21))
        self.assertEqual(tuple(self.s["plateau"]), (16, 21))

    def test_verdict_is_pass_with_no_failure_type(self):
        self.assertEqual(self.s["judgement"]["state"], "PASS")
        self.assertIsNone(self.s["judgement"]["failure_type"])


if __name__ == "__main__":
    unittest.main()
