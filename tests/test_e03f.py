"""E03f tests.

The m=512 ladder costs about an hour of real compute, so these drive judge()/overall() with
fabricated cells. The points worth locking are: the F0 gate fires on runner drift, the four outcomes
of the convergence question are all reachable, and nothing in this protocol introduces a new tunable.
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

spec = _u.spec_from_file_location("run_e03f", ROOT / "experiments" / "E03f" / "run_e03f.py")
F = _u.module_from_spec(spec)
spec.loader.exec_module(F)

spec_e = _u.spec_from_file_location("run_e03e", ROOT / "experiments" / "E03e" / "run_e03e.py")
E3E = _u.module_from_spec(spec_e)
spec_e.loader.exec_module(E3E)


def rung(sup_R=1.19, A=1.224138, *, vp=0.863, sup_vp=0.90, vm=0.705, sup_vm=0.79,
         rho1=False, nodes=75625):
    """One rung. With rho1=True every field is exactly 1.0 (rho=1 is isotropic by construction)."""
    if rho1:
        return {"nodes": 40500, "A0": 1.0, "A1": 1.0, "sup_R0": 1.0, "sup_R1": 1.0,
                "vp0": 0.8, "vm0": 0.8, "vp1": 0.8, "vm1": 0.8,
                "sup_vp0": 0.85, "sup_vm0": 0.85, "sup_vp1": 0.85, "sup_vm1": 0.85,
                "violation_rate": 0.0, "upstream_leak": 0.0, "premature_onset_rate": 0.0}
    return {"nodes": nodes, "A0": A, "A1": A, "sup_R0": sup_R, "sup_R1": sup_R,
            "vp0": vp, "vm0": vm, "vp1": vp, "vm1": vm,
            "sup_vp0": sup_vp, "sup_vm0": sup_vm, "sup_vp1": sup_vp, "sup_vm1": sup_vm,
            "violation_rate": 0.0, "upstream_leak": 0.0, "premature_onset_rate": 0.0}


def cells(sup_512=1.19, sup_256=1.220126, axis_overrides=None, drift=None, rho1_bad=False,
           cone_bad=False):
    axis_overrides = axis_overrides or {}
    out = {}
    for ax in (0, 1):
        s512 = axis_overrides.get(ax, sup_512)
        ladder = {16: rung(1.220556), 32: rung(1.220556), 64: rung(1.171779),
                   128: rung(1.190183), 256: rung(sup_256),
                   512: rung(s512, sup_vp=0.55 if cone_bad else 0.90)}
        out[f"T{F.T_TREAT}|ax{ax}|rho{F.RHO_TREAT}"] = {
            "T": F.T_TREAT, "axis": ax, "rho": F.RHO_TREAT,
            "per_m": {str(k): v for k, v in ladder.items()},
            "extent": 55, "t_end": 27,
            "f0_drift": (drift or {}), "f0_pass": not (drift or {})}
    cal = {16: rung(rho1=True), 32: rung(rho1=True), 64: rung(rho1=True),
            128: rung(rho1=True),
            256: ({"nodes": 40500, "A0": 1.4, "A1": 1.0, "sup_R0": 1.0, "sup_R1": 1.0,
                    "vp0": 0.8, "vm0": 0.8, "vp1": 0.8, "vm1": 0.8, "sup_vp0": 0.85,
                    "sup_vm0": 0.85, "sup_vp1": 0.85, "sup_vm1": 0.85, "violation_rate": 0.0,
                    "upstream_leak": 0.0, "premature_onset_rate": 0.0} if rho1_bad
                  else rung(rho1=True)),
            512: rung(rho1=True)}
    out[f"T{F.T_CALIB}|ax0|rho{F.RHO_CAL}"] = {"T": F.T_CALIB, "axis": 0, "rho": F.RHO_CAL,
                                                 "per_m": {str(k): v for k, v in cal.items()},
                                                 "extent": 29, "t_end": 14,
                                                 "f0_drift": {}, "f0_pass": True}
    return out


class TestInheritance(unittest.TestCase):
    def test_no_new_tunables(self):
        """E03f must introduce exactly one new object: the (256,512) pair. Every bar is inherited."""
        self.assertEqual(F.RESID_TOL, E3E.RESID_TOL)
        self.assertEqual(F.PLATEAU_HIGH, E3E.PLATEAU_HIGH)
        self.assertEqual(F.MIR_TOL, E3E.MIR_TOL)
        self.assertEqual(F.CAL_TOL, E3E.CAL_TOL)
        self.assertEqual((F.M_OLD, F.M_NEW), (256, 512))
        self.assertEqual(F.T_TREAT, E3E.T_TREAT)

    def test_metrics_helper_is_the_same_code_path_as_e03e(self):
        src = pathlib.Path(ROOT / "experiments" / "E03f" / "run_e03f.py").read_text("utf-8")
        self.assertIn("E3E.metrics_at(T, ax, rho, M_OLD)", src)
        self.assertIn("E3E.metrics_at(T, ax, rho, M_NEW)", src)
        self.assertNotIn("def metrics_at", src)   # no clone of the estimator


class TestGates(unittest.TestCase):
    def test_f0_drift_quarantines_before_any_comparison(self):
        """If today's runner cannot reproduce E03e's archived rung, '512 vs 256' compares apples to
        oranges, so the protocol must stop rather than interpret the difference."""
        j = F.judge(cells(drift={"sup_R0": [1.220126, 1.2199]}))
        self.assertFalse(j["A"]["f0_bitwise_invariance"])
        o = F.overall(j)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertEqual(o["failure_type"], "tool_wrong")
        self.assertIn("not be measuring the same", o["reason"])
        # the literal-braces bug: an f-prefix was once missing on a continuation line, which would have
        # printed "m={M_NEW}" into a receipt reason
        self.assertNotIn("{M_NEW}", o["reason"])
        self.assertNotIn("{M_OLD}", o["reason"])

    def test_f2_calibration_drift_quarantines(self):
        j = F.judge(cells(rho1_bad=True))
        self.assertFalse(j["F"]["F2_cal_exact"])
        o = F.overall(j)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("estimator drifted", o["reason"])

    def test_f3_cone_ordering_quarantines(self):
        j = F.judge(cells(cone_bad=True))
        self.assertFalse(j["F"]["F3_cone_ordering"])
        self.assertEqual(F.overall(j)["state"], "QUARANTINED")

    def test_missing_new_rung_is_not_silently_graded(self):
        c = cells()
        del c[f"T{F.T_TREAT}|ax1|rho{F.RHO_TREAT}"]["per_m"]["512"]
        j = F.judge(c)
        self.assertFalse(j["A"]["ladder_complete"])
        self.assertEqual(F.overall(j)["state"], "QUARANTINED")


class TestOutcomes(unittest.TestCase):
    def test_platform_survives_but_the_wording_is_capped(self):
        j = F.judge(cells(sup_512=1.21, sup_256=1.220126))
        self.assertTrue(j["F"]["F1_pass"])
        o = F.overall(j)
        self.assertEqual(o["classification"], "supported")
        # The conclusion is capped on purpose: m=256 -> 512 moved raw fields (A0, means) while the
        # two fitted slopes repeated bit-for-bit, so "limit exists" is not what this evidence says.
        self.assertIn("stable at the graded pair", o["reason"])
        self.assertNotIn("asymptotic", o["reason"])
        self.assertIn("not a proof of a limit", o["reason"])   # the cap must be in the text
        self.assertEqual({x["band"] for x in j["F"]["plateau_reading"]}, {"C_same"})

    def test_collapse_to_one_is_also_a_passing_outcome(self):
        j = F.judge(cells(sup_512=1.02, sup_256=1.03))
        self.assertTrue(j["F"]["F1_pass"])
        o = F.overall(j)
        self.assertEqual(o["classification"], "supported")
        self.assertIn("refinement artefact", o["reason"])

    def test_middle_band_does_not_get_rescued(self):
        j = F.judge(cells(sup_512=1.07, sup_256=1.08))
        self.assertTrue(j["F"]["F1_pass"])            # converged
        self.assertEqual({x["band"] for x in j["F"]["plateau_reading"]}, {"middle_band"})
        o = F.overall(j)
        self.assertEqual(o["state"], "INCONCLUSIVE")
        self.assertIn("decides nothing", o["reason"])

    def test_non_convergence_does_not_become_asymptotic(self):
        j = F.judge(cells(sup_512=1.55, sup_256=1.19))
        self.assertFalse(j["F"]["F1_pass"])
        o = F.overall(j)
        self.assertEqual(o["classification"], "inconclusive")
        self.assertIn("may not be called", o["reason"])
        # the bands are irrelevant once F1 failed - no limit value exists to place in a band
        self.assertNotIn("asymptotic statement", o["reason"])

    def test_axes_in_different_bands_breaks_transposition_and_rejects(self):
        j = F.judge(cells(axis_overrides={0: 1.22, 1: 1.01}, sup_256=1.220126))
        self.assertFalse(j["F"]["F4_transposition"]["pass"])
        o = F.overall(j)
        self.assertEqual(o["classification"], "rejected")
        self.assertEqual(o["failure_type"], "conjecture_wrong")

    def test_no_unformatted_placeholder_leaks_into_reasons(self):
        """A continuation line once lost its f-prefix, which would have written the literal
        'm={M_NEW}' into a receipt. Cheap to check, silent to miss."""
        import re as _re
        # an unformatted template looks like {NAME}; a legitimately embedded dict repr starts with
        # a quote, so the pattern below cannot be satisfied by ordinary data
        # {NAME} alone is an unformatted template; a dict repr always carries a quote or colon
        # right after the brace, so requiring a bare identifier between braces avoids false hits
        pat = _re.compile(r"\{[A-Za-z_][A-Za-z0-9_]*\}(?!\s*:)")
        for c in (cells(), cells(sup_512=1.55, sup_256=1.19),
                   cells(drift={"A0": [1.2, 1.1]}), cells(rho1_bad=True),
                   cells(cone_bad=True), cells(axis_overrides={0: 1.22, 1: 1.01})):
            r = F.overall(F.judge(c))["reason"]
            self.assertIsNone(pat.search(r), r[:110])

    def test_reasons_respect_the_receipt_cap(self):
        for c in (cells(sup_512=1.21), cells(sup_512=1.02), cells(sup_512=1.07),
                   cells(sup_512=1.55, sup_256=1.19),
                   cells(drift={"A0": [1.2, 1.1]}),
                   cells(axis_overrides={0: 1.22, 1: 1.01})):
            r = F.overall(F.judge(c))["reason"]
            self.assertLessEqual(len(r), 400, r[:90])


class TestArtefacts(unittest.TestCase):
    def test_metrics_never_claim_baseline_without_separation(self):
        j = F.judge(cells(sup_512=1.21))
        for k, c in j and cells(sup_512=1.21).items():
            rows = F.metrics_for(k, c, j)
            for rec in rows:
                if rec["verdict"] == "PASS" and rec["baseline_value"] is not None:
                    self.assertIsNotNone(rec["separation_vs_null"], rec["metric_name"])

    def test_contract_freezes_prereg_and_claims(self):
        ct = F.make_contract()
        self.assertEqual(ct.validate(), [])
        self.assertTrue(ct.prereg_matches_disk())
        ids = [x["claim_id"] for x in ct.data["prediction_freeze"]["predictions"]]
        self.assertEqual(ids, ["E03f-F0", "E03f-F1", "E03f-F2", "E03f-F3", "E03f-F4"])
        pars = {x["name"]: x["value"] for x in ct.data["math_definition"]["parameters"]}
        self.assertEqual(pars["m_graded_pair"], [256, 512])
        self.assertEqual(pars["m_ladder"], [16, 32, 64, 128, 256, 512])


if __name__ == "__main__":
    unittest.main()
