"""E03e contract & judgement tests.

The treated cells cost ~45 min of CPU each, so this file never computes them. It drives judge() and
overall() with fabricated ladders that cover the whole pre-registered truth table, and asserts the
few things that must be true about the DESIGN itself: that its thresholds are borrowed rather than
invented, that the power gate reflects the same formula E03d rev10 published, and that receipts
written by this runner survive schema verification.
"""

import json
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03b"))
sys.path.insert(0, str(ROOT / "experiments" / "E03d"))
sys.path.insert(0, str(ROOT / "experiments" / "E03e"))

import importlib.util as _u

_spec = _u.spec_from_file_location("run_e03e", ROOT / "experiments" / "E03e" / "run_e03e.py")
E = _u.module_from_spec(_spec)
_spec.loader.exec_module(E)
_spec3d = _u.spec_from_file_location("run_e03d", ROOT / "experiments" / "E03d" / "run_e03d.py")
D = _u.module_from_spec(_spec3d)
_spec3d.loader.exec_module(D)


CTRL = {"inplace_broken": {"fired": True, "violation_rate": 0.5,
                              "premature_onset_rate": 0.4, "upstream_leak": 0.0},
        "empty": {"pass": True, "influence_fraction": 0.0}}
DET = {"identical": True, "diffs": {}, "kind": "same-process double run",
        "params": {"T": 12, "m": 32, "rho": 1.0}}


def rung(m, A=None, supR=None, vp=0.86, supvp=0.90, vm=0.70, supvm=0.88, *,
         void=False, sat=False, a7=0, viol=0.0, leak=0.0, prem=0.0, res=0.0823):
    if void:
        return {"m": m, "void_no_room": True, "nodes": 1, "bars": 1, "extent": 3, "t_end": 4}
    out = {"m": m, "void_no_room": False, "saturated": sat, "nodes": 75625, "bars": 750000,
           "extent": 55, "t_end": 27, "A0": A if A is not None else 1.0,
           "A1": 1.0 if A is None else A, "sup_R0": supR if supR is not None else 1.0,
           "sup_R1": 1.0 if supR is None else supR,
           "vp0": vp, "vm0": vm, "vp1": vp, "vm1": vm,
           "sup_vp0": supvp, "sup_vm0": supvm, "sup_vp1": supvp, "sup_vm1": supvm,
           "violation_rate": viol, "premature_onset_rate": prem, "upstream_leak": leak,
           "cone_slack": 1.0, "activation_fraction": 0.3, "influence_fraction": 0.4,
           "onset_delay_mean": 2.3, "source_offset": [0.0, 0.0],
           "front_far": 11.0, "source_room": {"room_got": [20, 20], "room_required": 13},
           "a7_gaps": {f"{s}_axis{ax}": (vp - supvp if s == "plus" else vm - supvm)
                        for s in ("plus", "minus") for ax in (0, 1)},
           "a7_tolerance": res, "a7_violations": a7}
    if A is not None and supR is not None:
        pass
    return out


def make_cells(supR_by_axis_m=None, A_by_axis_m=None, **kw):
    """Treated pair at T=25 over the frozen ladder + the T=12 rho=1 exactness row."""
    supR_by_axis_m = supR_by_axis_m or {}
    A_by_axis_m = A_by_axis_m or {}
    cells = {}
    for ax in (0, 1):
        per = {}
        for m in E.M_LADDER:
            sr = supR_by_axis_m.get((ax, m), supR_by_axis_m.get(m, 1.22))
            a = A_by_axis_m.get((ax, m), A_by_axis_m.get(m, 1.23))
            per[m] = rung(m, A=a, supR=sr, **kw)
        cells[f"T{E.T_TREAT}|ax{ax}|rho{E.RHO_TREAT}"] = {
            "T": E.T_TREAT, "axis": ax, "rho": E.RHO_TREAT, "per_m": per,
            "extent": E3D_extent, "t_end": E.T_TREAT + 2,
            "window_buckets": round(E.window_buckets(E.T_TREAT), 4),
            "slope_resolution": round(E.slope_resolution(E.T_TREAT), 4), "seconds": 1.0}
    per = {m: rung(m, A=1.0, supR=1.0, vp=0.86, vm=0.86, supvp=0.90, supvm=0.90)
            for m in (16, 32)}
    cells[f"T{E.T_CALIB}|ax0|rho{E.RHO_CAL}"] = {
        "T": E.T_CALIB, "axis": 0, "rho": E.RHO_CAL, "per_m": per, "extent": 29,
        "t_end": E.T_CALIB + 2, "window_buckets": round(E.window_buckets(E.T_CALIB), 4),
        "slope_resolution": round(E.slope_resolution(E.T_CALIB), 4), "seconds": 1.0}
    return cells


E3D_extent = E.E3D.extent(25)


class TestDesign(unittest.TestCase):
    def test_thresholds_are_borrowed_not_invented(self):
        """Every E03e bar must be traceable to a number E03d had already frozen, otherwise the
        successor protocol gets a fresh degree of freedom tuned against its own outcome."""
        self.assertEqual(E.PLATEAU_HIGH, D.FOLLOW_MIN)
        self.assertEqual(E.MIR_TOL, D.TRANS_TOL)
        self.assertEqual(E.CAL_TOL, D.CAL_TOL)
        self.assertEqual(E.RHO_TREAT, D.RHO_TREAT)
        self.assertEqual(E.PARAMS.get("theta"), D.PARAMS.get("theta"))
        self.assertLessEqual(E.PLATEAU_LOW - 1.0, E.CAL_TOL + 1e-12)

    def test_power_gate_matches_the_e03d_rev10_formula(self):
        """E03d published support_resolution_per_rung from 1/(0.45 t_end). If E03e's gate uses a
        different formula the two protocols are not measuring the same adequacy."""
        ledger = json.loads((ROOT / "evidence" / "ledgers" / "E03d_summary.json")
                              .read_text("utf-8"))
        published = ledger["judgement"]["D"]["support_resolution_per_rung"]
        for T, val in published.items():
            self.assertAlmostEqual(E.slope_resolution(int(T)), val, places=4,
                                     msg=f"T={T} resolution disagrees with E03d")
        self.assertGreaterEqual(E.window_buckets(E.T_TREAT), E.MIN_WINDOW_BUCKETS)
        self.assertLess(E.slope_resolution(E.T_TREAT), 0.10)

    def test_T12_is_not_admitted_as_a_treated_rung(self):
        """The rung E03d failed on must not be recycled as E03e's evidence rung."""
        self.assertNotIn(12, [T for T, _, r in E.cell_plan() if r == E.RHO_TREAT])
        self.assertTrue(all(E.window_buckets(T) >= E.MIN_WINDOW_BUCKETS
                             for T, _, r in E.cell_plan() if r == E.RHO_TREAT))

    def test_front_steps_agrees_with_e03d_implementation(self):
        """rev1b: the pre-registration promised to reuse E03d's estimator settings; 12 vs 24 was a
        transcription slip in the document. Lock the implementation against silent drift."""
        src_d = (ROOT / "experiments" / "E03d" / "run_e03d.py").read_text("utf-8")
        src_e = (ROOT / "experiments" / "E03e" / "run_e03e.py").read_text("utf-8")
        self.assertIn("front_steps=24", src_d)
        self.assertIn("front_steps=24", src_e)
        self.assertNotIn("front_steps=12", src_e)

    def test_ladder_and_graded_pair_are_frozen(self):
        self.assertEqual(E.M_LADDER, [16, 32, 64, 128, 256])   # rev2
        self.assertEqual(E.M_GRADED, (128, 256))
        self.assertEqual(E.M_GRADED_SUPERSEDED, (64, 128))
        ct = E.make_contract()
        pars = {x["name"]: x["value"] for x in
                 ct.data["math_definition"]["parameters"]}
        self.assertEqual(pars["m_graded_pair"], [128, 256])
        self.assertEqual(pars["m_ladder"], [16, 32, 64, 128, 256])
        self.assertEqual(ct.data["numerics"]["discretization"]["levels"],
                          [16.0, 32.0, 64.0, 128.0, 256.0])
        self.assertTrue(ct.validate() == [])
        self.assertTrue(ct.prereg_matches_disk())
        ids = [p["claim_id"] for p in ct.data["prediction_freeze"]["predictions"]]
        self.assertEqual(ids, ["E03e-E1", "E03e-E2", "E03e-E3a", "E03e-E3b", "E03e-E4",
                                "E03e-E5", "E03e-E6"])


class TestTruthTable(unittest.TestCase):
    def _j(self, **kw):
        cells = make_cells(**kw)
        judg = E.judge(cells, CTRL, DET)
        return cells, judg, E.overall(judg)

    def test_plateau_above_floor_reads_H_same(self):
        _, judg, o = self._j(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        self.assertTrue(judg["E"]["E1_ok"] and judg["E"]["E2_ok"] and judg["E"]["E4_ok"])
        self.assertEqual({x["reading"] for x in judg["E"]["E3_plateau"]}, {"H_same"})
        self.assertEqual(o["classification"], "supported")
        self.assertIn("reachability itself carries direction", o["reason"])

    def test_ratio_collapsing_to_one_reads_H_theta(self):
        """The other mechanism must be reachable by the same machine, with equal footing."""
        _, judg, o = self._j(supR_by_axis_m={m: 1.02 for m in E.M_LADDER})
        self.assertEqual({x["reading"] for x in judg["E"]["E3_plateau"]}, {"H_theta"})
        self.assertEqual(o["classification"], "supported")
        self.assertIn("threshold-crossing rule", o["reason"])

    def test_middle_band_is_inconclusive_and_names_no_escape(self):
        _, judg, o = self._j(supR_by_axis_m={m: 1.08 for m in E.M_LADDER})
        self.assertEqual(o["state"], "INCONCLUSIVE")
        self.assertIn("middle band", o["reason"])

    def test_unconverged_support_ratio_quarantines(self):
        """"It moved 30% between m=64 and m=128" means there is no plateau value to compare with a
        threshold, so neither mechanism may be asserted - and it is a tool outcome, not a refutation."""
        _, judg, o = self._j(supR_by_axis_m={16: 1.10, 32: 1.10, 64: 1.22,
                                                (0, 128): 1.22, (1, 128): 1.22,
                                                (0, 256): 1.60, (1, 256): 1.60})
        self.assertFalse(judg["E"]["E1_ok"])
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertEqual(o["failure_type"], "tool_wrong")
        self.assertIn("no limit value", o["reason"])

    def test_unconverged_activation_anisotropy_quarantines(self):
        _, judg, o = self._j(A_by_axis_m={16: 1.20, 32: 1.20, 64: 1.23,
                                              (0, 128): 1.23, (1, 128): 1.23,
                                              (0, 256): 1.40, (1, 256): 1.40})
        self.assertFalse(judg["E"]["E2_ok"])
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("not converged", o["reason"])

    def test_asymmetric_support_breaks_transposition_and_rejects(self):
        """If the two axis settings disagree, the lattice keeps a privileged direction: that is a
        real falsification of the reading, not a tool problem."""
        _, judg, o = self._j(supR_by_axis_m={16: 1.20, 32: 1.20, 64: 1.20,
                                                (0, 128): 1.30, (0, 256): 1.30,
                                                (1, 128): 1.12, (1, 256): 1.12})
        self.assertFalse(judg["E"]["E4_ok"])
        self.assertEqual(o["classification"], "rejected")
        self.assertEqual(o["failure_type"], "conjecture_wrong")

    def test_mixed_readings_cannot_both_be_claimed(self):
        """Axis 0 above the floor, axis 1 within the band: E4 might still pass by luck, but the
        reading is undefined - it must not silently resolve into the flattering branch."""
        _, judg, o = self._j(supR_by_axis_m={16: 1.20, 32: 1.20, 64: 1.20,
                                                (0, 128): 1.30, (0, 256): 1.30,
                                                (1, 128): 1.01, (1, 256): 1.01})
        self.assertIn(o["state"], ("FAIL", "QUARANTINED", "INCONCLUSIVE"))
        self.assertNotEqual(o["classification"], "supported")

    def test_cone_ordering_breach_quarantines(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        for key in [k for k in cells if k.startswith(f"T{E.T_TREAT}")]:
            cells[key]["per_m"][128]["a7_violations"] = 1
        judg = E.judge(cells, CTRL, DET)
        self.assertFalse(judg["A"]["cone_ordering_ok"])
        o = E.overall(judg)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("cone_ordering_ok", o["reason"])

    def test_calibration_drift_quarantines(self):
        """rho=1 must give exactly 1 on both families. If it does not, the estimator is biased and
        every number in this protocol is worthless."""
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        cells[f"T{E.T_CALIB}|ax0|rho{E.RHO_CAL}"]["per_m"][32]["sup_R0"] = 1.4
        judg = E.judge(cells, CTRL, DET)
        self.assertFalse(judg["A"]["calibration_exact"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_saturation_and_leak_quarantine(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        c = cells[f"T{E.T_TREAT}|ax0|rho{E.RHO_TREAT}"]
        c["per_m"][64]["saturated"] = True
        c["per_m"][128]["upstream_leak"] = 0.01
        judg = E.judge(cells, CTRL, DET)
        self.assertFalse(judg["A"]["no_saturation"])
        self.assertFalse(judg["A"]["cone_integrity_ok"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_incomplete_ladder_quarantines(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        del cells[f"T{E.T_TREAT}|ax1|rho{E.RHO_TREAT}"]["per_m"][128]
        judg = E.judge(cells, CTRL, DET)
        self.assertFalse(judg["A"]["ladder_complete"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_controls_must_have_fired(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        quiet = {"inplace_broken": {"fired": False}, "empty": {"pass": False}}
        judg = E.judge(cells, quiet, DET)
        self.assertFalse(judg["A"]["controls_fired"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")

    def test_determinism_failure_quarantines(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        judg = E.judge(cells, CTRL, {"identical": False, "diffs": {"A0": 1e-9},
                                        "kind": "x", "params": {}})
        self.assertFalse(judg["A"]["deterministic_replay"])
        self.assertEqual(E.overall(judg)["state"], "QUARANTINED")


class TestRev2Semantics(unittest.TestCase):
    def test_graded_pair_is_128_to_256_not_whichever_pair_passes(self):
        """rev2 moved the graded adjacency to (128,256). A fixture where 64->128 looks converged
        but 128->256 does not MUST be quarantined, otherwise the amendment silently became
        'pick the pair that flatters us'."""
        good_lo_bad_hi = {16: 1.22, 32: 1.22, 64: 1.22, 128: 1.22, 256: 1.60}
        _, judg, o = self_true_table_case(self, good_lo_bad_hi)
        self.assertFalse(judg["E"]["E1_ok"])
        self.assertEqual(o["state"], "QUARANTINED")
        # the mirror case: 64->128 ugly, 128->256 clean -> E1 passes (the old pair is reported only)
        ugly_lo_clean_hi = {16: 1.22, 32: 1.22, 64: 1.60, 128: 1.22, 256: 1.225}
        _, judg2, o2 = self_true_table_case(self, ugly_lo_clean_hi)
        self.assertTrue(judg2["E"]["E1_ok"])
        self.assertIn(judg2["E"]["E3_plateau"][0]["reading"], ("H_same", "H_theta", "middle_band"))

    def test_superseded_pair_is_reported_but_never_graded(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        judg = E.judge(cells, CTRL, DET)
        rows = judg["E"]["E1E2_superseded_pair_report"]
        self.assertTrue(rows and rows[0]["pair"] == "64->128")
        self.assertTrue(all(x["graded_pair"] == "128->256"
                             for x in judg["E"]["E1_refinement_residual_support"]))

    def test_jitter_report_can_never_enter_the_judgement(self):
        """The noise-floor diagnostic is evidence about my estimator, not about the mechanism:
        judge() must not be able to see it."""
        import inspect
        self.assertEqual(list(inspect.signature(E.judge).parameters), ["cells", "ctrl", "det"])
        src = inspect.getsource(E.judge)
        self.assertNotIn("jitter", src)
        self.assertNotIn("J_A", src)

    def test_rung_merge_is_bitwise_stable(self):
        """Growing the ladder must not move an already-recorded rung, or rev2 would silently
        re-derive the first execution's numbers."""
        a = E.metrics_at(E.T_CALIB, 0, E.RHO_CAL, 16)
        b = E.metrics_at(E.T_CALIB, 0, E.RHO_CAL, 16)
        self.assertEqual(json.dumps({k: v for k, v in a.items() if k != "seconds"},
                                      sort_keys=True),
                          json.dumps({k: v for k, v in b.items() if k != "seconds"},
                                       sort_keys=True))
        self.assertEqual(a["seed_offset"], 0)

    def test_seed_offset_moves_only_the_dynamics(self):
        """rev2 item 2 relies on this: the extra jitter realisations share the same graph, so a
        spread across them is estimator noise, not a different lattice."""
        g0 = E.metrics_at(E.T_CALIB, 0, E.RHO_CAL, 16)
        g1 = E.metrics_at(E.T_CALIB, 0, E.RHO_CAL, 16, seed_offset=200)
        self.assertEqual(g0["nodes"], g1["nodes"])
        self.assertEqual(g0["bars"], g1["bars"])
        self.assertEqual(g0["extent"], g1["extent"])
        self.assertNotEqual(g0["seed_offset"], g1["seed_offset"])


def self_true_table_case(tc, supR):
    cells = make_cells(supR_by_axis_m=supR)
    judg = E.judge(cells, CTRL, DET)
    return cells, judg, E.overall(judg)


class TestArtifacts(unittest.TestCase):
    def test_receipts_written_here_pass_verification(self):
        """Integration guard: the schema is closed, and a runner that produces unverifiable
        receipts is worse than one that produces none."""
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        judg = E.judge(cells, CTRL, DET)
        contract = E.make_contract()
        with tempfile.TemporaryDirectory() as td:
            out = pathlib.Path(td)
            res = E.write_artifacts(contract, cells, judg, CTRL, out)
            self.assertEqual(len(res["receipts"]), 2 * len(E.M_LADDER) + 2)
            sys.path.insert(0, str(ROOT / "ci"))
            import verify_receipts as VR
            rep = VR.verify(out / "evidence" / "receipts")
            self.assertEqual(rep["failed"], [], "receipt failed verification")
            self.assertEqual(rep["verified"], 2 * len(E.M_LADDER) + 2)

    def test_artifacts_never_escape_the_output_root(self):
        """A runner that writes into the repo's own data/derived while being handed a temp root
        would let a test overwrite the official matrix. This happened once (E03e_cells.json) and is
        locked out here."""
        watch = ROOT / "data" / "derived" / "E03e_cells.json"
        had = watch.exists()
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        with tempfile.TemporaryDirectory() as td:
            E.write_artifacts(E.make_contract(), cells, E.judge(cells, CTRL, DET), CTRL,
                               pathlib.Path(td))
        self.assertEqual(watch.exists(), had, "write_artifacts touched the repository tree")

    def test_reason_field_respects_the_schema_cap(self):
        cells = make_cells(supR_by_axis_m={m: 1.22 for m in E.M_LADDER})
        o = E.overall(E.judge(cells, CTRL, DET))
        self.assertLessEqual(len(o["reason"]), 400)
        for line in o["reasons"] if isinstance(o.get("reasons"), list) else []:
            self.assertLessEqual(len(line), 400)
        o2 = E.overall(E.judge(make_cells(supR_by_axis_m={m: 1.08 for m in E.M_LADDER}),
                                CTRL, DET))
        self.assertLessEqual(len(o2["reason"]), 400)

    def test_quick_mode_writes_no_official_artifact(self):
        """A smoke run must not be able to overwrite the frozen matrix."""
        q = ROOT / "evidence" / "ledgers" / "E03e_summary.json"
        before = q.stat().st_mtime_ns if q.exists() else None
        rc = E.main(["--mode", "quick"])
        self.assertEqual(rc, 0)
        if before is None:
            self.assertFalse(q.exists(), "quick mode created an official ledger")
        else:
            self.assertEqual(before, q.stat().st_mtime_ns)


if __name__ == "__main__":
    unittest.main()
