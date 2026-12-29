"""E10c - the ladder's reading must be *computable*, not merely explainable.

E10b left one untested sentence: the rung-to-rung wander comes from the ladder's own front fit.
E10c replays that fit exactly from committed arrival times and nails the two rungs to the committed
value, so the sentence has to stay true or these tests go red.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E03e", _ROOT / "experiments" / "E10c"):
    sys.path.insert(0, str(_p))

import run_e10c as E10C                                       # noqa: E402
import run_e03e as E3E                                        # noqa: E402


class E10cTests(unittest.TestCase):

    def test_grid_is_the_ladder_grid(self):
        ts = E10C.grid()
        self.assertEqual(len(ts), 25)                       # 24 steps, 25 samples
        self.assertAlmostEqual(ts[0], E3E.WINDOW_LO * 27, places=9)
        self.assertAlmostEqual(ts[-1], E3E.WINDOW_HI * 27, places=9)
        self.assertAlmostEqual(ts[1] - ts[0], 0.50625, places=9)

    def test_replay_reproduces_the_committed_level_at_both_rungs(self):
        r = E10C.run()
        for m in E10C.PAIR:
            self.assertEqual(r["clamped"][str(m)]["sup_R"], r["observed"][str(m)])
            self.assertEqual(r["observed"][str(m)], 1.220126)

    def test_replay_dwells_bit_for_bit_between_the_two_rungs(self):
        r = E10C.run()
        self.assertEqual(r["clamped"]["256"]["sup_R"], r["clamped"]["512"]["sup_R"])
        self.assertEqual(r["claims"]["S1"]["abs_rho_256_minus_512"], 0.0)

    def test_radius_cap_does_not_bite_so_the_stored_window_is_enough(self):
        r = E10C.run()
        self.assertEqual(set(r["clamp_bite"].values()), {0.0})
        self.assertEqual(r["unclamped"]["256"]["times_used"], 25)

    def test_control_records_the_reversed_expectation(self):
        """The clamp-bite control was pre-registered the other way round and measured false."""
        r = E10C.run()
        names = [c["name"] for c in r["controls"]]
        self.assertIn("radius_cap_does_not_bite_inside_the_window", names)
        self.assertTrue(all(c["ok"] for c in r["controls"]))

    def test_prereg_records_the_reversal(self):
        text = (E10C.PREREG).read_text("utf-8")
        self.assertIn("勘误一", text)
        self.assertIn("没有越过", text)
        for k in ("S1", "S2", "S3"):
            self.assertIn(f"**{k}", text)

    def test_verdict_is_pass_and_half_lattice_is_not_used_as_a_bar(self):
        r = E10C.run()
        self.assertEqual(r["judgement"]["state"], "PASS")
        self.assertIsNone(r["judgement"]["failure_type"])
        # the bar is one full lattice step measured in E10a, not a relaxed fraction of it
        self.assertAlmostEqual(r["claims"]["S2"]["bar"], 0.029943, places=9)


if __name__ == "__main__":
    unittest.main()
