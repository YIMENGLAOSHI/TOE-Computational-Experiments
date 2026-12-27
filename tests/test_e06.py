"""E06 tests.

E06 never runs the graded size in tests (the T=25 surrogate is minutes of pure Python); the truth
table is driven with fabricated blocks, and only the smallest surrogate is exercised for real, to
prove the code path produces something internally consistent and asymmetric.
"""

import json
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "experiments" / "E03", ROOT / "experiments" / "E03b",
           ROOT / "experiments" / "E03d", ROOT / "experiments" / "E03e"):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e06", ROOT / "experiments" / "E06" / "run_e06.py")
E = _u.module_from_spec(spec)
spec.loader.exec_module(E)


def block(tol=0.1646, c1=True, c2=True, d1=True, sup_R=1.22, A=1.224138,
          dR=0.0, dv=0.0, dA=0.0249):
    return {"tol": tol,
            "cf": {"sup_R": sup_R, "v_plus": 0.88433, "v_minus": 0.724786, "A_theta": A - dA},
            "measured": {"sup_R": 1.220126, "v_plus": 0.88433, "v_minus": 0.724786, "A": A},
            "abs_diff_sup_R": dR, "abs_diff_v_plus": dv, "abs_diff_v_minus": dv,
            "abs_diff_A_theta": dA, "C1_pass": c1, "C2_pass": c2, "D1_pass": d1}


def r2block(passed=True, n=0):
    return {"checked_entries": 24, "violations": [], "n_violations": n, "pass": passed}


def rpblock(gap=0.0625, passed=True, npairs=18):
    return {"Rprime_pairs": [{"displacement": i, "t_proxy": float(i), "t_lattice": float(i),
                               "abs_diff": gap} for i in range(1, npairs + 1)],
            "Rprime_max_abs_time_gap": gap, "Rprime_n_pairs": npairs, "Rprime_pass": passed,
            "R2_coefficient_identity": r2block(), "note": ""}


def judg(Rp=None, R2=None, C=None, flags=None):
    flags = flags or {}
    Rp = Rp or rpblock()
    Rp["R2_coefficient_identity"] = R2 or r2block()
    C = C or {f"T{E.T_MAIN}": block(), f"T{E.T_ALT}": block(tol=E.TOL[E.T_ALT])}
    A = {"targets_loaded": True, "e05_linear_cached": True,
          "Rprime_pass": Rp["Rprime_pass"], "R2_pass": Rp["R2_coefficient_identity"]["pass"],
          "alt_size_computed": True, "profile_found": True, "state": "PASS"}
    for k, v in flags.items():
        A[k] = v
        A["state"] = "PASS" if all(x is True for kk, x in A.items()
                                    if kk != "state" and isinstance(x, bool)) else "FAIL"
    return {"A": A, "R": Rp, "C": C}


class TestVerdict(unittest.TestCase):
    def test_all_certificates_hold_supported(self):
        o = E.overall(judg())
        self.assertEqual(o["classification"], "supported")
        self.assertIn("infinite-lattice object", o["reason"])

    def test_surrogate_disagreement_rejects_the_infinite_claim(self):
        C = {f"T{E.T_MAIN}": block(c1=False, dR=0.9, dv=0.5, dA=0.9),
             f"T{E.T_ALT}": block()}
        o = E.overall(judg(C=C))
        self.assertEqual((o["state"], o["classification"]), ("FAIL", "rejected"))
        self.assertEqual(o["failure_type"], "conjecture_wrong")
        self.assertIn("finite", o["reason"])

    def test_reversed_d1_rejects_the_explanation_not_the_numbers(self):
        C = {f"T{E.T_MAIN}": block(d1=False, dA=0.0001, dR=0.05, c1=True, c2=True),
             f"T{E.T_ALT}": block()}
        jud = judg(C=C)
        jud["C"][f"T{E.T_MAIN}"]["C1_pass"] = True       # sup_R within tolerance
        jud["C"][f"T{E.T_ALT}"] = block(tol=E.TOL[E.T_ALT])
        jud["C"][f"T{E.T_ALT}"]["C1_pass"] = True
        o = E.overall(jud)
        self.assertEqual(o["classification"], "rejected")
        self.assertIn("explanation, not the numbers", o["reason"])

    def test_Rprime_failure_quarantines_before_any_verdict(self):
        """This is the case that actually happened during development: a clamp-dominated surrogate
        returns a symmetric cone-bound profile. Grading that as 'sup_R is finite-size' would have
        manufactured a refutation out of my own bug - so R-prime has to gate it."""
        Rp = rpblock(gap=6.0, passed=False)
        o = E.overall(judg(Rp=Rp))
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertEqual(o["failure_type"], "tool_wrong")
        self.assertIn("45 min per rung", o["reason"])

    def test_recurrence_selfcheck_failure_quarantines(self):
        Rp = rpblock()
        Rp["R2_coefficient_identity"] = r2block(passed=False, n=21)
        o = E.overall(judg(Rp=Rp, R2=Rp["R2_coefficient_identity"]))
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("vertical multiplicity fold", o["reason"])

    def test_missing_alt_size_is_a_precondition_failure(self):
        j = judg()
        j["A"]["alt_size_computed"] = False
        j["A"]["state"] = "FAIL"
        o = E.overall(j)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("alt_size_computed", o["reason"])

    def test_size_sensitivity_is_reported_not_absorbed(self):
        """The main size decides the verdict, but a flip at the mandatory second size must appear in
        the reason text - otherwise a size-dependent result gets to read as a general one."""
        C = {f"T{E.T_MAIN}": block(),
             f"T{E.T_ALT}": block(tol=E.TOL[E.T_ALT], c1=False, d1=False, dR=0.9, dv=0.4, dA=0.9)}
        o = E.overall(judg(C=C))
        self.assertEqual(o["classification"], "supported")     # decided at T_MAIN
        self.assertIn("mandatory second size", o["reason"])
        self.assertIn("FLIPS", o["reason"])


class TestReceiptShape(unittest.TestCase):
    def test_passing_metrics_always_state_a_separation(self):
        j = judg()
        for row in E.metric_rows({E.T_MAIN: {}}, {"nodes": 1, "extent": 1, "sup_vp0": 0.88,
                                                    "sup_vm0": 0.72, "A0": 1.22},
                                  {"e03e_contract": "f" * 64}, j):
            for rec in E.metrics_for(row, j):
                if rec["verdict"] == "PASS" and rec.get("baseline_value") is not None:
                    self.assertIsNotNone(rec.get("separation_vs_null"),
                                          f"{rec['metric_name']} PASSes without separation")

    def test_loader_refuses_an_inconsistent_quote(self):
        """E06 grades against E03e's numbers. If they fail sup_R = v+/v- the quote is stale or
        hand-copied, and no verdict may be taken from it (E05 once carried a hand-typed figure)."""
        import json as _json
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            cells = d / "cells.json"
            summ = d / "summ.json"
            cells.write_text(_json.dumps({
                f"T{E.T_MAIN}|ax{E.AXIS_MAIN}|rho{E.RHO}": {
                    "T": E.T_MAIN, "axis": E.AXIS_MAIN, "rho": E.RHO, "per_m": {
                        "256": {"sup_vp0": 0.9, "sup_vm0": 0.7, "sup_R0": 9.9, "A0": 1.22}}},
                f"T{E.T_ALT}|ax{E.AXIS_MAIN}|rho{E.RHO}": {
                    "T": E.T_ALT, "axis": E.AXIS_MAIN, "rho": E.RHO, "per_m": {
                        "16": {"sup_vp0": 0.9, "sup_vm0": 0.7, "sup_R0": 1.2, "A0": 1.22}}}}),
                "utf-8")
            summ.write_text(_json.dumps({"contract_sha256": "f" * 64,
                                          "overall": {"state": "PASS"}}), "utf-8")
            old_c, old_s = E.CELLS_E03E, E.SUMMARY_E03E
            E.CELLS_E03E, E.SUMMARY_E03E = cells, summ
            try:
                with self.assertRaises(RuntimeError):
                    E.load_targets()
            finally:
                E.CELLS_E03E, E.SUMMARY_E03E = old_c, old_s

    def test_loader_refuses_a_non_passing_source_ledger(self):
        import json as _json
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            (d / "c.json").write_text("{}", "utf-8")
            (d / "s.json").write_text(_json.dumps({"overall": {"state": "QUARANTINED"}}), "utf-8")
            old_c, old_s = E.CELLS_E03E, E.SUMMARY_E03E
            E.CELLS_E03E, E.SUMMARY_E03E = d / "c.json", d / "s.json"
            try:
                with self.assertRaises(RuntimeError):
                    E.load_targets()
            finally:
                E.CELLS_E03E, E.SUMMARY_E03E = old_c, old_s


class TestSurrogateSmall(unittest.TestCase):
    @unittest.expectedFailure
    def test_smallest_surrogate_is_consistent_and_directional(self):
        """KNOWN DEFECT (PREREG 0d): the surrogate is symmetric (v+ = v- = 0.5) because it was
        written from an assumed one-bucket-per-hop delay. The committed rule lags sub-bucket, so a
        surrogate with the wrong delay cannot be used to say anything about infinite vs finite.
        Marked expectedFailure on purpose: the gap must stay visible in the test log, and E06
        stays registered-but-unexecuted until E07's measured delay is built into the surrogate."""
        cf = E.path_sum_fronts(E.T_ALT, 8)
        r2 = E.r2_substep_consistency(cf)
        self.assertTrue(r2["pass"], r2["violations"][:2])
        self.assertEqual(cf["coefficients"]["1"]["1,0"], 3.0)      # dx=+1, 3 vertical choices
        self.assertAlmostEqual(cf["coefficients"]["1"]["-1,0"], E.MULT[2], places=9)  # 3*rho
        self.assertIsNotNone(cf["sup_R"])
        # the source must break left/right symmetry; a symmetric profile means the fold bug of rev2
        self.assertNotAlmostEqual(cf["v_plus"], cf["v_minus"], places=3,
                                     msg="surrogate is cone-bound/symmetric again (PREREG 0c)")

    def test_no_target_means_no_run(self):
        # load_targets reads the committed matrix; in a clone without it, it must refuse loudly
        # rather than grade against nothing
        old = E.CELLS_E03E
        E.CELLS_E03E = pathlib.Path("/nonexistent/E03e_cells.json")
        try:
            with self.assertRaises(RuntimeError):
                E.load_targets()
        finally:
            E.CELLS_E03E = old


if __name__ == "__main__":
    unittest.main()
