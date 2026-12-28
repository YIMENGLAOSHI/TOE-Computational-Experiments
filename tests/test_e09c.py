"""E09c tests: the decision algebra, isolated from the caches.

E09c exists because E09b nearly claimed a result with an acceptance bar 2.3x wider than the effect.
These tests pin the two invariants that make that impossible to repeat:

  1. an unresolved denominator yields NO fraction (not a number computed anyway);
  2. the power test runs BEFORE any verdict about L, and can only downgrade.
"""

import json
import math
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c")):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e09c", ROOT / "experiments" / "E09c" / "run_e09c.py")
C = _u.module_from_spec(spec)
spec.loader.exec_module(C)


class TestFractionInterval(unittest.TestCase):
    def test_unresolved_gap_produces_no_fraction(self):
        f_lo, f_hi, d = C.fraction_interval(g_c=0.0115, g_half=0.1125, d_c=0.0116, d_half=0.112)
        self.assertIsNone(f_lo)
        self.assertIsNone(f_hi)
        self.assertTrue(math.isinf(d))

    def test_tight_bounds_reconstruct_the_point_estimate(self):
        f_lo, f_hi, d = C.fraction_interval(g_c=1.0, g_half=0.0, d_c=0.2, d_half=0.0)
        self.assertAlmostEqual(f_lo, 0.8, places=12)
        self.assertAlmostEqual(f_hi, 0.8, places=12)
        self.assertAlmostEqual(d, 0.0, places=12)

    def test_fraction_never_exceeds_one_and_can_be_negative(self):
        f_lo, f_hi, _ = C.fraction_interval(g_c=1.0, g_half=0.05, d_c=2.0, d_half=0.1)
        self.assertLessEqual(f_hi, 1.0)
        self.assertLess(f_lo, 0.0, "predicting twice the gap in the wrong direction must show up")

    def test_monotone_in_resolution(self):
        """Halving the resolution bound must not widen any interval - the bisection for the required
        delta_t relies on this, so it is asserted rather than assumed."""
        wide = C.fraction_interval(1.0, 0.4, 0.1, 0.3)[2]
        narrow = C.fraction_interval(1.0, 0.2, 0.1, 0.15)[2]
        self.assertLess(narrow, wide)


class TestClassify(unittest.TestCase):
    def test_undecidable_instrument_never_yields_a_verdict_about_L(self):
        state, about = C.classify(None, None, math.inf)
        self.assertEqual((state, about), ("INCONCLUSIVE", "instrument"))

    def test_power_check_precedes_the_science(self):
        """Even with f_lo clearly above the decision point, an unresolved width must not pass."""
        state, about = C.classify(0.9, 1.1, 0.6)
        self.assertEqual((state, about), ("INCONCLUSIVE", "instrument"))

    def test_resolved_and_high_supports(self):
        self.assertEqual(C.classify(0.6, 0.9, 0.2), ("PASS", "L"))

    def test_resolved_and_low_rejects(self):
        self.assertEqual(C.classify(-0.9, -0.6, 0.2), ("FAIL", "L"))

    def test_resolved_but_straddling_is_inconclusive_about_L(self):
        state, about = C.classify(0.4, 0.6, 0.2)
        self.assertEqual((state, about), ("INCONCLUSIVE", "L"))
        self.assertNotEqual(state, "PASS")

    def test_monotone_in_the_power_bar(self):
        """Directionally correct property: tightening `decide` may REMOVE verdicts, never create
        them. (My first attempt asserted the inverse - that a looser bar cannot add a verdict - and
        that is simply false, which is why it failed.)"""
        for f_lo, f_hi, df in ((0.6, 0.9, 0.2), (0.9, 1.1, 0.2), (-0.9, -0.6, 0.2),
                                (0.4, 0.6, 0.2), (0.6, 0.9, 0.6)):
            strict = C.classify(f_lo, f_hi, df, decide=0.25)
            loose = C.classify(f_lo, f_hi, df, decide=0.5)
            if strict[1] == "L":
                self.assertEqual(loose[1], "L",
                                  f"looser bar lost a verdict the strict bar had: {strict}->{loose}")


class TestLedger(unittest.TestCase):
    def test_ledger_records_the_infeasibility_not_a_placeholder(self):
        p = ROOT / "evidence" / "ledgers" / "E09c_summary.json"
        if not p.exists():
            self.skipTest("E09c has not been executed in this checkout")
        d = json.loads(p.read_text("utf-8"))
        pw = d["power"]
        self.assertFalse(pw["resolvable"])
        self.assertIsNone(pw["f_lo"], "a fraction was recorded although the gap is unresolved")
        self.assertEqual(d["overall"]["classification"], "inconclusive")
        self.assertIsInstance(pw["delta_t_needed"], float)
        self.assertGreater(pw["delta_t_needed"], 0.0)

    def test_provenance_is_recorded_because_contract_hashes_are_stable(self):
        """Contract.sha256 drops wall-clock stamps by design, so re-running after a code fix does not
        mint a new identity - the receipt must carry a code fingerprint or two analyses collide."""
        d = json.loads((ROOT / "evidence" / "ledgers" / "E09c_summary.json").read_text("utf-8"))
        self.assertIn("contract_sha256", d)
        fp = C.code_fingerprint()
        self.assertRegex(fp, r"^[0-9a-f]{16}$")
        self.assertEqual(fp, C.code_fingerprint(), "fingerprint must be deterministic")


if __name__ == "__main__":
    unittest.main()
