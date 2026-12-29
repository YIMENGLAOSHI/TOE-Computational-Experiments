"""E09e tests.

E09e spends ~50 minutes of simulation, so the tests here are about whether it is allowed to spend it
and whether what it spent it on is the same experiment E09d analysed. Both are cheap to check and both
have real failure modes: the runner was rewritten to checkpoint per layer (an unverified rewrite of the
simulator would silently change the physics), and every decision bar was supposed to be inherited.
"""

import json
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d", "E09e")):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e09e", ROOT / "experiments" / "E09e" / "run_e09e.py")
E = _u.module_from_spec(spec)
spec.loader.exec_module(E)

spec_d = _u.spec_from_file_location("run_e09d", ROOT / "experiments" / "E09d" / "run_e09d.py")
D = _u.module_from_spec(spec_d)
spec_d.loader.exec_module(D)


class TestNothingWasRetuned(unittest.TestCase):
    def test_decision_bars_are_the_inherited_ones(self):
        self.assertEqual(E.DECIDE, D.DECIDE)
        self.assertEqual(E.HALF, D.HALF)

    def test_only_resolution_changed(self):
        self.assertEqual(E.T, 25)
        self.assertEqual(E.M_COARSE, 256)
        self.assertGreater(E.M_RUN, 967, "E09d's bisection said m >= 967 for delta_f <= 0.25")
        self.assertAlmostEqual(E.DT_RUN, 1.0 / E.M_RUN, places=9)

    def test_drift_budget_is_a_quarter_of_the_frozen_gap_not_of_a_new_number(self):
        self.assertEqual(E.G_REF, 0.011514)            # the E09b gap, frozen before this run
        self.assertAlmostEqual(E.DRIFT_MAX, round(E.G_REF / 4.0, 6), places=9)


class TestBandIdentity(unittest.TestCase):
    def test_the_same_26_nodes_as_e09b(self):
        n = E.band_nodes()
        self.assertEqual(len(n), 26)
        self.assertEqual(sorted({d for d, _ in n}), list(range(12, 25)))
        self.assertEqual({s for _, s in n}, {1, -1})


class TestEquivalenceLedger(unittest.TestCase):
    """The resumable simulator replaced a frozen one. It must be provably the same simulator."""

    def setUp(self):
        self.p = ROOT / "evidence" / "ledgers" / "E09e_equivalence.json"

    def test_layer_checkpoints_reproduce_the_committed_m128_run(self):
        if not self.p.exists():
            self.skipTest("equivalence check not run in this checkout")
        d = json.loads(self.p.read_text("utf-8"))
        self.assertTrue(d["ok"], f"resumable path diverges from run_tracked: {d}")
        self.assertEqual(d["field_mismatches"], [])
        self.assertEqual(d["max_time_diff"], 0.0,
                         "any non-zero time difference means E09e's numbers came from a different "
                         "simulator than E09b's")
        self.assertEqual(d["m"], 128)


class TestPreregistrationFreeze(unittest.TestCase):
    def test_preregistration_covers_the_bars_the_contract_uses(self):
        txt = (ROOT / "experiments" / "E09e" / "PREREGISTRATION.md").read_text("utf-8")
        plain = txt.replace(" ", "")
        for token in ("$m\\ge967$", "$\\Deltaf\\le0.25$", "$f_{hi}\\le0.5$", "$m=1024$"):
            self.assertIn(token, plain, f"PREREG must state {token} before any result exists")
        self.assertIn("f_{hi}\\le0.5", txt.replace(" ", ""))

    def test_run_mode_refuses_unverified_simulation(self):
        src = (ROOT / "experiments" / "E09e" / "run_e09e.py").read_text("utf-8")
        self.assertIn("refusing to run E09e", src,
                       "full mode must be gated on the equivalence check, not on my confidence")
        self.assertIn("pickle", src)
        self.assertGreater(src.index("def equiv_check"), src.index("def run_resumable"))


if __name__ == "__main__":
    unittest.main()
