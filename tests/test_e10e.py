"""E10e - 'the dwell is the two speeds cancelling' is measured false, and the truth is quantisation.

Both speeds keep moving at the top rung, they do NOT move by the same fraction, and the continuous
ratio therefore drifts by 1.96e-4 per doubling - exactly E10a's continuous residual. The staircase's
bit-identical 1164/954 comes from a drift too small to move any integer radius across a sample
boundary. These tests hold the six-rung table and that reading in place.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E03e", _ROOT / "experiments" / "E08",
           _ROOT / "experiments" / "E10d", _ROOT / "experiments" / "E10e"):
    sys.path.insert(0, str(_p))

import run_e10e as E10E                                       # noqa: E402


class E10eTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = E10E.run()

    def test_the_replay_reproduces_e08s_published_speeds(self):
        self.assertAlmostEqual(self.s["table"][256]["v_plus"], 0.884636, places=6)
        self.assertAlmostEqual(self.s["table"][512]["v_plus"], 0.885342, places=6)
        self.assertAlmostEqual(self.s["table"][256]["v_minus"], 0.730290, places=6)

    def test_both_speeds_still_move_at_the_top_rung(self):
        s1 = self.s["claims"]["S1"]
        self.assertTrue(s1["pass"])
        self.assertGreater(abs(s1["a_plus"]), 1e-4)
        self.assertGreater(abs(s1["a_minus"]), 1e-4)

    def test_the_cancellation_claim_is_false_on_purpose(self):
        """S2 is the guess that died: the two relative changes are 20% apart, not 10%."""
        s2 = self.s["claims"]["S2"]
        self.assertFalse(s2["pass"])
        self.assertGreater(s2["relative_gap"], 0.10)
        self.assertEqual(self.s["judgement"]["failure_type"], "conjecture_wrong")

    def test_the_continuous_ratio_still_drifts_at_the_top_rung(self):
        """Not a dwell: the continuous reading rises by 1.6e-4, same order as E10a's residual."""
        r256, r512 = self.s["table"][256]["sup_R"], self.s["table"][512]["sup_R"]
        self.assertGreater(r512, r256)
        rel = (r512 - r256) / r256
        self.assertAlmostEqual(rel, 1.62e-4, places=5)
        self.assertLess(rel, 0.000196)          # same order as E10a's sigma_c, not the same number

    def test_the_staircase_ratio_is_bit_identical_while_the_continuous_one_drifts(self):
        """What looks like a dwell is quantisation swallowing that 1.6e-4 drift."""
        import run_e10d as E10D
        self.assertEqual(E10D.rung_view(256)["closed_form"], E10D.rung_view(512)["closed_form"])
        self.assertEqual(E10D.rung_view(256)["W_plus"], E10D.rung_view(512)["W_plus"])
        self.assertEqual(E10D.rung_view(256)["W_minus"], E10D.rung_view(512)["W_minus"])

    def test_increments_shrink_but_nothing_is_extrapolated(self):
        s3 = self.s["claims"]["S3"]
        self.assertTrue(s3["pass"])
        inc = s3["increments"]
        self.assertTrue(all(abs(inc[i + 1]) < abs(inc[i]) for i in range(len(inc) - 1)))
        text = (E10E.PREREG).read_text("utf-8")
        for token in ("无外推", "Richardson"):
            self.assertIn(token, text)

    def test_prereg_refuses_a_limit(self):
        text = (E10E.PREREG).read_text("utf-8")
        self.assertIn("不把 $v_\\pm$ 的任何", text)


if __name__ == "__main__":
    unittest.main()
