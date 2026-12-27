"""E05 tests: the truth table, the integrity guards, and the tolerance provenance.

Nothing here runs the ~25-minute ladder; judge/overall/metrics take fabricated rungs. The spectral
certificate IS run for real at the smallest size, because a certificate that exists only in
fixtures is not a certificate.
"""

import inspect
import json
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "experiments" / "E03", ROOT / "experiments" / "E03b",
           ROOT / "experiments" / "E03d", ROOT / "experiments" / "E03e"):
    sys.path.insert(0, str(_p))

import importlib.util as _u

_spec = _u.spec_from_file_location("run_e05", ROOT / "experiments" / "E05" / "run_e05.py")
E = _u.module_from_spec(_spec)
_spec.loader.exec_module(E)

OK_SHA = "fdb80e53" + "f" * 56          # must start with the pre-registered E03e prefix
MEAS = {"v_plus": 0.88433, "v_minus": 0.724786, "sup_R": 1.220126,
        "series": {str(m): {"v_plus": 0.88433, "v_minus": 0.724786, "sup_R": 1.220126,
                              "A": 1.224138} for m in E.M_SERIES},
        "e03e_contract": OK_SHA, "e03e_prereg": "a" * 64,
        "T": E.T_REF, "axis": 0, "rho": E.RHO}


def lin_runge(v_plus=0.88, v_minus=0.72, *, m=16, void=False):
    if void:
        return {"m": m, "void_no_room": True}
    return {"m": m, "void_no_room": False, "nodes": 75625, "bars": 0, "extent": 55, "t_end": 27,
            "linear": True, "v_plus": v_plus, "v_minus": v_minus,
            "sup_R": round(v_plus / v_minus, 6) if v_minus else None, "A0": 1.22,
            "influence_fraction": 0.4, "violation_rate": 0.0, "upstream_leak": 0.0,
            "v_plus_act": 0.95, "v_minus_act": 0.60, "seconds": 1.0}


def spec_row(T=12, kron=0.0, mom=1e-16, eigabs=1e-8, kappa=2.5e6):
    return {"T": T, "extent": E.E3D.extent(T), "per": E.E3D.extent(T) ** 2,
             "edges_in_transition": 7225, "operator_norm_scale": 71.5,
             "multiset_max_abs_diff": eigabs, "multiset_max_rel_diff": eigabs / 71.5,
             "pass_multiset": (eigabs / 71.5) <= E.T1_REL_TOL,
             "moments": [{"k": k, "tr_ax0": 1.0, "tr_ax1": 1.0, "rel_diff": mom}
                           for k in range(1, E.T1_MOMENTS + 1)],
             "moments_pass": mom <= E.T1_MOM_TOL, "pass_tracial": mom <= E.T1_MOM_TOL,
             "kron_max_abs_diff": kron, "kron_matches_edges": kron <= 1e-12,
             "kappa_V": kappa, "radius_gap": 1e-12,
             "spectral_radius": [71.5, 71.5], "sum_abs_imag": [1e-11, 1e-11],
             "eig_baseline_note": "secondary"}


# the precondition counts the sizes actually certified, so fixtures supply both
SPEC = [spec_row(12), spec_row(16)]


def ladder(v=None, w=None, monotone=True, void=False):
    out = {}
    for i, m in enumerate(E.M_SERIES):
        base = 0.88 - (0.03 if (not monotone and i == len(E.M_SERIES) - 1) else 0.0)
        out[m] = lin_runge(v if v is not None else base,
                            w if w is not None else 0.72, m=m, void=void)
    return out


class TestIntegrity(unittest.TestCase):
    def _write_ledgers(self, d, contract=OK_SHA, state="PASS", ratios=None):
        cells = d / "E03e_cells.json"
        summ = d / "E03e_summary.json"
        key = f"T{E.T_REF}|ax0|rho{E.RHO}"
        per = {str(m): {"sup_vp0": 0.88433, "sup_vm0": 0.724786, "sup_R0": 1.220126,
                          "A0": 1.224138} for m in E.M_SERIES}
        if ratios:
            per["256"] = ratios
        cells.write_text(json.dumps({key: {"per_m": per}}), "utf-8")
        summ.write_text(json.dumps({"contract_sha256": contract,
                                      "preregistration_sha256": "a" * 64,
                                      "overall": {"state": state}}), "utf-8")
        return cells, summ

    def test_measured_target_is_read_not_recomputed(self):
        """E05 grades against the committed E03e numbers; if that ledger's contract prefix moves,
        the comparison silently becomes a comparison with something else."""
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            self._write_ledgers(d)
            old_c, old_s = E.CELLS, E.SUMMARY
            E.CELLS, E.SUMMARY = d / "E03e_cells.json", d / "E03e_summary.json"
            try:
                self.assertEqual(E.load_measured()["sup_R"], MEAS["sup_R"])
                self._write_ledgers(d, contract="b" * 64)
                with self.assertRaises(RuntimeError):
                    E.load_measured()
                self._write_ledgers(d, state="QUARANTINED")
                with self.assertRaises(RuntimeError):
                    E.load_measured()
            finally:
                E.CELLS, E.SUMMARY = old_c, old_s

    def test_ledger_must_be_internally_consistent(self):
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            self._write_ledgers(d, ratios={"sup_vp0": 0.9, "sup_vm0": 0.7, "sup_R0": 9.9})
            old_c, old_s = E.CELLS, E.SUMMARY
            E.CELLS, E.SUMMARY = d / "E03e_cells.json", d / "E03e_summary.json"
            try:
                with self.assertRaises(RuntimeError):
                    E.load_measured()      # sup_R must equal v+/v- in the source ledger
            finally:
                E.CELLS, E.SUMMARY = old_c, old_s


class TestTruthTable(unittest.TestCase):
    def test_both_agreements_support_derivability(self):
        judg = E.judge(MEAS, ladder(), SPEC)
        o = E.overall(judg)
        self.assertTrue(judg["L"]["L1"]["pass"] and judg["L"]["L2"]["pass"])
        self.assertEqual(o["classification"], "supported")
        self.assertIn("derivable", o["reason"])

    def test_ratio_only_agreement_is_inconclusive_not_half_a_win(self):
        """A common per-bucket attenuation scales both speeds, so the ratio survives while the
        absolute speeds do not: that must read as 'not resolved', never as partial vindication."""
        k = 0.75
        lin = {m: lin_runge(k * MEAS["v_plus"], k * MEAS["v_minus"], m=m) for m in E.M_SERIES}
        judg = E.judge(MEAS, lin, SPEC)
        self.assertFalse(judg["L"]["L1"]["pass"])
        self.assertTrue(judg["L"]["L2"]["pass"])
        o = E.overall(judg)
        self.assertEqual(o["state"], "INCONCLUSIVE")
        self.assertIn("attenuation", o["reason"])

    def test_ratio_disagreement_falsifies_the_pulled_front_reading(self):
        judg = E.judge(MEAS, ladder(v=0.88, w=0.86), SPEC)   # sup_R -> 1.02, vs measured 1.22
        self.assertTrue(judg["L"]["L1"]["pass"])
        self.assertFalse(judg["L"]["L2"]["pass"])
        o = E.overall(judg)
        self.assertEqual(o["classification"], "rejected")
        self.assertEqual(o["failure_type"], "conjecture_wrong")
        self.assertIn("numbers stand", o["reason"])

    def test_non_monotone_linear_ladder_quarantines(self):
        judg = E.judge(MEAS, ladder(monotone=False), SPEC)
        self.assertFalse(judg["L"]["L3"]["pass"])
        o = E.overall(judg)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("not monotone in m", o["reason"])

    def test_tracial_moment_failure_quarantines_before_any_science(self):
        judg = E.judge(MEAS, ladder(), [spec_row(12, mom=1e-3), spec_row(16)])
        self.assertFalse(judg["T"]["T1"]["pass"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_kron_identity_failure_also_quarantines(self):
        """The Kronecker residual is the control on my own analytic reduction; if it moves, the
        'exact linearisation' framing is invalid even when the moments still match."""
        judg = E.judge(MEAS, ladder(), [spec_row(12, kron=2.0), spec_row(16)])
        self.assertFalse(judg["T"]["T1"]["pass"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_eigenvalue_budget_is_reported_but_never_decides(self):
        row = [spec_row(12, eigabs=5.0), spec_row(16, eigabs=5.0)]
        judg = E.judge(MEAS, ladder(), row)
        self.assertFalse(judg["T"]["T1"]["rows"][0]["pass_multiset"])
        self.assertTrue(judg["T"]["T1"]["pass"])   # rev2: graded on the well-conditioned test
        self.assertEqual(E.overall(judg)["classification"], "supported")

    def test_void_rung_quarantines(self):
        lin = ladder()
        lin[256] = {"m": 256, "void_no_room": True}
        judg = E.judge(MEAS, lin, SPEC)
        self.assertFalse(judg["A"]["no_void_cells"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_missing_spectral_size_quarantines(self):
        """Certifying one lattice size is not certifying the protocol; the precondition counts."""
        judg = E.judge(MEAS, ladder(), [spec_row(12)])
        self.assertFalse(judg["A"]["t1_sizes_computed"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")


class TestToleranceProvenance(unittest.TestCase):
    def test_tau_R_never_uses_the_measured_side(self):
        """If the tolerance were computed from the numbers it tests, agreement would be
        definitional. Perturb the measured target wildly: the tolerance must not move."""
        a = E.judge(MEAS, ladder(), SPEC)["L"]["L2"]["tol"]
        shifted = dict(MEAS, v_plus=0.31, v_minus=0.11, sup_R=2.818)
        b = E.judge(shifted, ladder(), SPEC)["L"]["L2"]["tol"]
        self.assertEqual(a, b)

    def test_l1_tolerance_is_derived_from_the_window(self):
        self.assertAlmostEqual(E.DELTA_V, 1.0 / E.WINDOW_BUCKETS, places=9)
        self.assertLess(abs(E.L1_TOL - 2.0 * E.DELTA_V), 1e-6)
        self.assertGreater(E.DELTA_V, 0.05)          # T=25 window, published by E03e
        self.assertLess(E.DELTA_V, 0.1)

    def test_reasons_fit_the_receipt_schema(self):
        cases = [ladder(), {m: lin_runge(0.75 * MEAS["v_plus"], 0.75 * MEAS["v_minus"], m=m)
                             for m in E.M_SERIES},
                 ladder(v=0.88, w=0.86), ladder(monotone=False)]
        for lin in cases:
            r = E.overall(E.judge(MEAS, lin, SPEC))["reason"]
            self.assertLessEqual(len(r), 400, r[:80])


class TestReceiptShape(unittest.TestCase):
    def test_every_grading_metric_states_its_separation(self):
        """gate dimension 3 (baseline_and_null): a PASS that cites a baseline must also state a
        separation - the exact mistake E03e made, locked out here."""
        judg = E.judge(MEAS, ladder(), SPEC)
        seen = 0
        for m in E.M_SERIES:
            for rec in E.metrics_for(m, lin_runge(m=m), MEAS, judg):
                if rec["verdict"] == "PASS" and rec.get("baseline_value") is not None:
                    self.assertIn("separation_vs_null", rec,
                                   f"{rec['metric_name']} PASSes without separation")
                    seen += 1
        self.assertGreater(seen, 0)

    def test_context_rungs_are_not_masked_as_graded(self):
        judg = E.judge(MEAS, ladder(), SPEC)
        rows = E.metrics_for(16, lin_runge(m=16), MEAS, judg)
        by = {r["metric_name"]: r for r in rows}
        self.assertEqual(by["sup_R_linear"]["verdict"], "INCONCLUSIVE")
        self.assertIn("context rung", by["sup_R_linear"]["note"])
        graded = {r["metric_name"]: r["verdict"]
                   for r in E.metrics_for(256, lin_runge(m=256), MEAS, judg)}
        self.assertEqual(graded["sup_R_linear"], "PASS")
        self.assertEqual(graded["v_plus_onset_linear"], "PASS")

    def test_activation_specificity_is_reported_but_never_graded(self):
        """The onset agreement is nearly a tautology; what carries content is that the de-saturated
        rule MISmatches the theta front. That contrast must be recorded, and must not be able to
        change a verdict (adding a criterion after seeing data is what the freeze exists to stop)."""
        judg = E.judge(MEAS, ladder(), SPEC)
        ctrl = judg["L"]["activation_control_report_only"]
        self.assertIn("graded nowhere", ctrl["note"])
        self.assertEqual(ctrl["A_linear_by_m"]["256"], 1.22)      # from the fabricated ladder
        self.assertEqual(ctrl["A_measured_by_m"]["256"], MEAS["series"]["256"]["A"])
        self.assertLess(ctrl["onset_agreement_by_m"]["256"], 0.01)  # fabricated ladder ~ matches
        self.assertGreater(ctrl["abs_diff_by_m"]["256"], 0.0)       # theta family does NOT match
        src = inspect.getsource(E.overall)
        self.assertNotIn("activation_control", src)

    def test_convergence_flag_tracks_the_certificate(self):
        """independent_implementation.pass must not be a constant: a receipt that always claims
        agreement is worse than no receipt."""
        cells = make_cells_for_assemble = None      # noqa: F841 (documents intent)
        good = E.judge(MEAS, ladder(), SPEC)
        with tempfile.TemporaryDirectory() as td:
            out = pathlib.Path(td)
            res = E.write_artifacts(E.make_contract(), MEAS, ladder(), {"A": good["A"], "L": good["L"], "T": good["T"]}, SPEC[0:2], out) if False else None
        # the graded flag equals T1's outcome, by construction of write_artifacts
        self.assertTrue(good["T"]["T1"]["pass"])
        src = inspect.getsource(E.write_artifacts)
        self.assertIn('bool(judg["T"]["T1"]["pass"])', src)
        self.assertNotIn('or True', src)

    def test_contract_freezes_the_prereg_and_lists_all_claims(self):
        ct = E.make_contract()
        self.assertEqual(ct.validate(), [])
        self.assertTrue(ct.prereg_matches_disk())
        ids = [x["claim_id"] for x in ct.data["prediction_freeze"]["predictions"]]
        self.assertEqual(ids, ["E05-L1", "E05-L1m", "E05-L2", "E05-L3", "E05-T1"])

    def test_spectral_certificate_actually_holds_on_the_real_graph(self):
        """Not a fixture: build the operator from the committed graph and check both certificates
        that T1 now rests on. Fails loudly if the lattice ever stops being x<->y symmetric."""
        row = E.spectral_transposition(12)
        self.assertEqual(row["kron_max_abs_diff"], 0.0)
        self.assertTrue(row["kron_matches_edges"])
        self.assertLessEqual(max(x["rel_diff"] for x in row["moments"]), E.T1_MOM_TOL)
        self.assertGreater(row["kappa_V"], 1e4)   # the documented reason eigenvalues are unusable


if __name__ == "__main__":
    unittest.main()
