"""E09d tests.

The substantive lesson here is arithmetic, not physics: resolving the gap g is NOT the same as
resolving the fraction f = 1 - D/g, because dividing by g ≈ D multiplies every uncertainty by
D/g^2-ish. My own prior (that switching delta_t from 1/W to 1/m would make the test decidable) was
wrong in exactly that way, and these tests pin the phenomenon so a future me cannot repeat it.

No lattice work: everything is synthetic algebra on the pure helpers reused from E09c.
"""

import math
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d")):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e09d", ROOT / "experiments" / "E09d" / "run_e09d.py")
D = _u.module_from_spec(spec)
spec.loader.exec_module(D)

spec_c = _u.spec_from_file_location("run_e09c", ROOT / "experiments" / "E09c" / "run_e09c.py")
C = _u.module_from_spec(spec_c)
spec_c.loader.exec_module(C)


class TestResolutionModel(unittest.TestCase):
    def test_substep_bound_is_the_one_that_matches_the_estimator(self):
        """E09d analyses arrival-time regressions, whose times are recorded per substep. The 1/W
        bound belongs to the extremal max-radius estimator, a different quantity."""
        self.assertLess(D.DT_SUBSTEP, D.DT_EXTREMAL)
        self.assertAlmostEqual(D.DT_SUBSTEP, 1.0 / 256, places=9)
        self.assertAlmostEqual(D.DT_EXTREMAL, 1.0 / (0.45 * 27), places=6)

    def test_tighter_delta_t_monotonically_shrinks_the_gap_interval(self):
        g_wide = C.fraction_interval(0.0115, 0.1125, 0.0116, 0.1125)
        g_narrow = C.fraction_interval(0.0115, 0.0053, 0.0116, 0.0053)
        self.assertIsNone(g_wide[0], "at 1/W the gap is unresolved: no fraction allowed")
        self.assertIsNotNone(g_narrow[0], "at 1/m the gap should be resolved and f defined")


class TestDenominatorInflation(unittest.TestCase):
    """The core trap: g resolved does not mean f resolved."""

    def test_resolved_gap_can_still_yield_an_undecidable_fraction(self):
        f_lo, f_hi, d_f = C.fraction_interval(g_c=0.011514, g_half=0.005336,
                                               d_c=0.011588, d_half=0.005336)
        self.assertGreater(0.011514, 0.005336, "gap itself is resolved by construction")
        self.assertGreater(d_f, C.DECIDE,
                           "yet f's interval is far too wide to decide - the failure mode I predicted "
                           "would not happen")

    def test_decidability_needs_the_half_width_under_a_quarter_of_the_gap(self):
        """Working backwards from fraction_interval: since f ~ 1 - D/g and D ~ g here, the total
        half-width is roughly 2*(halves)/g, so g must exceed ~8x its own half-width."""
        for gh in (0.0053, 0.0026, 0.0013):
            _, _, d_f = C.fraction_interval(0.011514, gh, 0.011588, gh)
            if d_f <= C.DECIDE:
                self.assertLessEqual(gh * 8, 0.011514)
                return
        self.fail("no tested half-width made f decidable; the sweep is wrong")

    def test_f_upper_bound_below_half_is_what_rejects_L(self):
        """Rule symmetry check: L is rejected by f_hi <= 0.5, not by a negative point estimate."""
        self.assertEqual(C.classify(-0.9, -0.6, 0.2), ("FAIL", "L"))
        self.assertEqual(C.classify(-1.74, 0.63, 1.18), ("INCONCLUSIVE", "instrument"))


class TestLedger(unittest.TestCase):
    def test_ledger_records_both_resolution_branches_and_the_requirement(self):
        import json
        p = ROOT / "evidence" / "ledgers" / "E09d_summary.json"
        if not p.exists():
            self.skipTest("E09d not executed in this checkout")
        d = json.loads(p.read_text("utf-8"))
        br = d["resolution_branches"]
        self.assertIn("substep_1_over_m", br)
        self.assertIn("extremal_1_over_W", br)
        # E09c's branch must reproduce E09c's own verdict: the gap is unresolved there
        self.assertFalse(br["extremal_1_over_W"]["g"]["resolved"])
        # while at 1/m the gap resolves but f still cannot decide
        self.assertTrue(br["substep_1_over_m"]["g"]["resolved"])
        self.assertFalse(br["substep_1_over_m"]["decidable"])
        req = d["resolution_requirement"]
        self.assertIsNotNone(req["m_needed"])
        self.assertGreater(req["m_needed"], 256)
        self.assertEqual(d["overall"]["classification"], "inconclusive")

    def test_provenance_fingerprint_shape(self):
        fp = D.code_fingerprint()
        self.assertRegex(fp, r"^[0-9a-f]{16}$")
        self.assertEqual(fp, D.code_fingerprint())


if __name__ == "__main__":
    unittest.main()
