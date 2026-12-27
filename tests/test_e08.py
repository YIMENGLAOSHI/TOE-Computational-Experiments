"""E08 tests.

Two families. (1) The fitter, which carried a real arithmetic bug: the residual sum used slope/n
instead of slope, silently collapsing R^2 and quarantining the protocol for the wrong reason.
(2) The truth table, driven with fabricated fits. The lattice runs cost ~26 minutes and belong to the
runner, not to CI.
"""

import json
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "experiments" / "E03", ROOT / "experiments" / "E03b",
           ROOT / "experiments" / "E03d", ROOT / "experiments" / "E03e",
           ROOT / "experiments" / "E03f"):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e08", ROOT / "experiments" / "E08" / "run_e08.py")
F = _u.module_from_spec(spec)
spec.loader.exec_module(F)


def linear_pts(v=0.87, c=1.0, dmin=2, dmax=8):
    return [(float(d), c + d / v) for d in range(dmin, dmax + 1)]


def jitter_pts(v=0.87, c=1.0, amp=0.6):
    return [(float(d), c + d / v + (amp if i % 2 else -amp))
             for i, d in enumerate(range(2, 9))]


class TestFitter(unittest.TestCase):
    def test_perfect_line_gives_unit_r2_and_correct_speed(self):
        """Regression lock: the buggy residual term (slope/n) drove R^2 toward zero on exactly this
        input, which would have quarantined E08 for arithmetic rather than physics."""
        r = F.fit_line(linear_pts(v=0.87))
        self.assertIsNotNone(r["r2"])
        self.assertGreater(r["r2"], 0.999999)
        self.assertAlmostEqual(r["v"], 0.87, places=9)

    def test_noisy_data_lowers_r2(self):
        self.assertGreater(F.fit_line(linear_pts())["r2"], 0.99)
        self.assertLess(F.fit_line(jitter_pts())["r2"], F.fit_line(linear_pts())["r2"])

    def test_too_few_points_is_not_admissible(self):
        self.assertIsNone(F.fit_line(linear_pts()[:3]))
        self.assertIsNone(F.fit_line([]))

    def test_monotonicity_flag(self):
        r = F.fit_line([(2.0, 3.0), (3.0, 2.0), (4.0, 5.0), (5.0, 6.0), (6.0, 7.0)])
        self.assertIsNotNone(r)
        self.assertFalse(r["monotone"])


class TestRefit(unittest.TestCase):
    def test_refit_rebuilds_from_raw_arrivals(self):
        raw = {"T": F.T_MAIN, "axis": 0, "rho": F.RHO, "m": 512, "seconds": 1.0,
        # abs(d): arrival time must grow with DISTANCE. The earlier signed-d version made minus-side
        # times decrease with distance - unphysical, and it hid the signed-abscissa bug in fit().
               "arrivals": {str(d): 1.0 + abs(d) / 0.87 for d in range(-8, 9) if d}}
        got = F.refit(raw)
        self.assertTrue(got["refit_from_raw"])
        self.assertAlmostEqual(got["v_plus"], 0.87, places=5)
        self.assertAlmostEqual(got["sup_R_time"], 1.0, places=5)

    def test_d1_is_outside_the_fitted_window(self):
        """E07 measured t(1) = 1/m: that is source pinning, not propagation. Including d=1 would let
        the substep count masquerade as a converged speed."""
        pts_with = [(float(d), 0.05 * d) for d in range(1, 9)]
        pts_without = [(float(d), 0.05 * d) for d in range(2, 9)]
        self.assertAlmostEqual(F.fit_line(pts_with)["intercept"], 0.0, places=9)
        self.assertGreater(F.fit_line(pts_without)["intercept"], 0.0)
        self.assertEqual(F.D_LO, 2)


class TestTruthTable(unittest.TestCase):
    def _j(self, R256=1.22, R512=1.225, slope_ref=1.220126, r2=0.999, mono=True, sym=True):
        def side(R):
            return {"T": F.T_MAIN, "axis": 0, "rho": F.RHO, "v_plus": 0.87,
                    "v_minus": (0.87 / R) if R else None, "sup_R_time": R,
                    "fit_plus": {"r2": r2, "monotone": mono, "v": 0.87},
                    "fit_minus": {"r2": r2, "monotone": mono,
                                    "v": (0.87 / R) if R else None}}
        arr = {256: side(R256) | {"m": 256}, 512: side(R512) | {"m": 512}}
        cal = {"T": F.CAL_T, "axis": 0, "rho": 1.0, "m": 64, "arrivals": {}}
        for k in range(F.D_LO, F.D_HI + 1):
            base = 1.0 + k / 0.9
            cal["arrivals"][str(k)] = round(base, 9)
            cal["arrivals"][str(-k)] = round(base if sym else base * 1.5, 9)
        ref = {"sup_R_slope": slope_ref, "v_plus_slope": 0.87,
                "v_minus_slope": 0.87 / slope_ref, "e03e_contract": "f" * 64}
        return F.judge(arr, cal, ref)

    def test_agreement_plus_convergence_is_supported(self):
        o = F.overall(self._j(R256=1.22, R512=1.225))
        self.assertEqual(o["classification"], "supported")
        self.assertIn("two numerically independent estimators", o["reason"])

    def test_disagreement_withdraws_the_reading(self):
        o = F.overall(self._j(R256=1.60, R512=1.60))
        self.assertEqual((o["state"], o["classification"]), ("FAIL", "rejected"))
        self.assertEqual(o["failure_type"], "conjecture_wrong")
        self.assertIn("withdrawn", o["reason"])

    def test_agreement_without_convergence_confirms_lock_in(self):
        o = F.overall(self._j(R256=1.05, R512=1.25))
        self.assertEqual(o["state"], "INCONCLUSIVE")
        self.assertIn("staircase lock-in", o["reason"])

    def test_inadmissible_fit_quarantines(self):
        o = F.overall(self._j(r2=0.55))
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("not well posed", o["reason"])

    def test_non_monotone_arrivals_quarantine(self):
        self.assertEqual(F.overall(self._j(mono=False))["state"], "QUARANTINED")

    def test_g3_empty_comparison_set_is_not_a_pass(self):
        """The vacuum case is the trap: all() over an empty iterable is True. Asked to verify
        symmetry on d in [12,24] with a lattice that only reached d=8, G3 would "pass" having
        compared nothing - the same failure mode found in E03f's F0 gate."""
        arr = {256: {"T": F.T_MAIN, "axis": 0, "rho": F.RHO, "m": 256, "v_plus": 0.88,
                      "v_minus": 0.72, "sup_R_time": 1.22,
                      "fit_plus": {"r2": 0.999, "monotone": True, "v": 0.88},
                      "fit_minus": {"r2": 0.999, "monotone": True, "v": 0.72}}}
        arr[512] = dict(arr[256], m=512)
        cal_only_near = {"T": F.T_MAIN, "axis": 0, "rho": 1.0, "m": 256,
                          "arrivals": {str(d): 1.0 + abs(d) for d in range(-8, 9) if d}}
        ref = {"sup_R_slope": 1.220126, "v_plus_slope": 0.88433,
                "v_minus_slope": 0.724786, "e03e_contract": "f" * 64}
        j = F.judge(arr, cal_only_near, ref, d_lo=12, d_hi=24)
        self.assertFalse(j["G"]["G3"]["pass"], "G3 passed on an empty comparison set")
        self.assertEqual(j["G"]["G3"]["detail"], {})
        self.assertEqual(F.overall(j)["state"], "QUARANTINED")

    def test_broken_rho1_symmetry_quarantines(self):
        o = F.overall(self._j(sym=False))
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("the construction is symmetric", o["reason"])

    def test_reason_strings_fit_the_receipt_cap(self):
        for kw in ({"R256": 1.60, "R512": 1.60}, {"R256": 1.05, "R512": 1.25},
                    {"r2": 0.55}, {"mono": False}, {"sym": False}):
            r = F.overall(self._j(**kw))["reason"]
            self.assertLessEqual(len(r), 400, r[:80])


class TestReferenceIntegrity(unittest.TestCase):
    def _dirs(self, td, contract, rung):
        d = pathlib.Path(td)
        (d / "E03f_cells.json").write_text(json.dumps(
            {f"T{F.T_MAIN}|ax0|rho{F.RHO}": {"per_m": {"256": rung}}}), "utf-8")
        (d / "E03e_summary.json").write_text(json.dumps(
            {"contract_sha256": contract, "overall": {"state": "PASS"}}), "utf-8")
        return d

    def test_refuses_a_moved_ledger(self):
        with tempfile.TemporaryDirectory() as td:
            d = self._dirs(td, "0123456789" * 6 + "12",
                            {"sup_vp0": 0.88433, "sup_vm0": 0.724786, "sup_R0": 1.220126})
            old_d, old_r = F.DERIVED, F.ROOT
            F.DERIVED, F.ROOT = d, d
            try:
                with self.assertRaises(RuntimeError):
                    F.load_reference()
            finally:
                F.DERIVED, F.ROOT = old_d, old_r

    def test_refuses_an_inconsistent_quoted_rung(self):
        with tempfile.TemporaryDirectory() as td:
            d = self._dirs(td, "fdb80e53" + "0" * 56,
                            {"sup_vp0": 0.9, "sup_vm0": 0.7, "sup_R0": 7.7})
            old_d, old_r = F.DERIVED, F.ROOT
            F.DERIVED, F.ROOT = d, d
            try:
                with self.assertRaises(RuntimeError):
                    F.load_reference()
            finally:
                F.DERIVED, F.ROOT = old_d, old_r


class TestProvenance(unittest.TestCase):
    def test_g1_is_stricter_than_the_propagated_bound(self):
        """PREREG 1: 0.10 is deliberately tighter than half of the 0.25 bound, because a tolerance
        bar can only be allowed to cause false rejection, never false acceptance."""
        self.assertLess(F.G1_TOL, F.G1_FULL_BUDGET)
        pre = (ROOT / "experiments" / "E08" / "PREREGISTRATION.md").read_text("utf-8")
        self.assertIn("只可能造成误否", pre)
        self.assertIn("一半应为 0.125", pre)

    def test_inherited_bars_are_not_reinvented(self):
        self.assertEqual(F.G2_TOL, 0.05)
        self.assertEqual(F.PAIR, (256, 512))


if __name__ == "__main__":
    unittest.main()
