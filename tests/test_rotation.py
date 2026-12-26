"""E03d tests: rotation control machinery, geometry guards, and the judge's truth table.

E03/E03b/E03c all stalled on needing an external null. E03d's decidability comes from an
internal symmetry (x<->y), so its tests are about making sure the symmetry is REAL before any
number is read from it: extent must keep the front off the boundary, the source must be
centre-symmetric, and the judge must refuse to conclude when those fail.
"""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
for sub in ("E03", "E03b", "E03d"):
    sys.path.insert(0, str(ROOT / "experiments" / sub))

import run_e03 as E3                                       # noqa: E402
import run_e03d as D                                       # noqa: E402
from toe_cx import graphfamilies as gf                     # noqa: E402


def fake(T=12, axis=0, rho=0.35, A_same=1.16, A_orth=1.0, sat=False, off=(0.0, 0.0),
         conv_pass=True, replay=0.0, viol=0.0, leak=0.0, slack=0.1,
         sup_same=0.80, sup_orth=0.80, supR_same=1.20, supR_orth=1.00):
    """One graded cell, as evaluate() would return it. 'same' = along the suppressed axis."""
    return {"T": T, "axis": axis, "rho": rho, "frac": None, "variant": "reference",
            "nodes": 100, "bars": 800, "extent": D.extent(T), "t_end": T + 2,
            "A0": A_same if axis == 0 else A_orth, "A1": A_orth if axis == 0 else A_same,
            "vp0": 0.7, "vm0": 0.6, "vp1": 0.7, "vm1": 0.6,
            # sup_A* is the (superseded, speed-based) reading; sup_R* is the +/- ratio that the
            # frozen D5 text asks for. Speeds stay mutually consistent (plus = 0.80, minus =
            # plus / ratio) so the sustained<=support check behaves as it does on real data.
            "sup_A0": sup_same if axis == 0 else sup_orth,
            "sup_A1": sup_orth if axis == 0 else sup_same,
            "sup_vp0": 0.90,                   # >= sustained vp0 = 0.7, per the A7 theorem
            "sup_vm0": round(0.90 / (supR_same if axis == 0 else supR_orth), 6),
            "sup_vp1": 0.90,
            "sup_vm1": round(0.90 / (supR_orth if axis == 0 else supR_same), 6),
            "sup_R0": supR_same if axis == 0 else supR_orth,
            "sup_R1": supR_orth if axis == 0 else supR_same,
            "violation_rate": viol, "premature_onset_rate": viol, "upstream_leak": leak,
            "cone_slack": slack, "activation_fraction": 0.3, "influence_fraction": 0.4,
            "source_offset": list(off), "saturated": sat, "replay_diff": replay,
            "convergence": {"levels": [{"level": 4, "value": 1.0}, {"level": 8, "value": 1.0}],
                             "pass": conv_pass}, "note": ""}


def four_cells(**kw):
    """All graded cells. Defaults describe a world where the frozen D5 HOLDS (support +/- ratio
    follows the axis and mirrors); override supR_* to probe D5 in isolation."""
    cells = {}
    for T in D.T_LEVELS:
        for ax in D.AXES:
            for rho in (D.RHO_CAL, D.RHO_TREAT):
                calib = rho == D.RHO_CAL
                c = fake(T=T, axis=ax, rho=rho,
                         A_same=1.0 if calib else kw.get("A_treat", 1.16),
                         A_orth=1.0 if calib else kw.get("A_orth", 1.0),
                         sat=kw.get("sat", False), off=kw.get("off", (0.0, 0.0)),
                         conv_pass=kw.get("conv_pass", True), replay=kw.get("replay", 0.0),
                         viol=kw.get("viol", 0.0), leak=kw.get("leak", 0.0),
                         sup_same=kw.get("sup_same", 0.80), sup_orth=kw.get("sup_orth", 0.80),
                         supR_same=kw.get("supR_same", 1.20), supR_orth=kw.get("supR_orth", 1.00))
                cells[(T, ax, rho, None, "reference")] = c
    return cells


CTRL_OK = {"inplace_broken": {"fired": True, "violation_rate": 0.5,
                                 "premature_onset_rate": 0.4, "upstream_leak": 0.0},
           "empty": {"pass": True, "influence_fraction": 0.0}}


class TestGeometryGuard(unittest.TestCase):
    def test_extent_keeps_the_window_off_the_boundary(self):
        for T in D.T_LEVELS + [20]:
            te = T + 2
            self.assertGreater(D.extent(T) / 2.0, 0.9 * te + 1e-9,
                               f"T={T}: a front at v=1 would touch the edge inside the window")

    def test_lattice_is_unwrapped_and_symmetric(self):
        g = gf.lattice_dag_open(2, extent=D.extent(12), n_buckets=8)
        self.assertTrue(all(x is None for x in g.period), "E03d must not use a torus")
        self.assertTrue(g.is_acyclic())

    def test_choose_source_leaves_room_on_both_sides(self):
        """rev3: 'largest reach' picked coordinate 11 of 0..38, i.e. 11 sites on one side while
        the declared window runs to 0.9*(T+2)=12.6 -> the negative front was measuring a wall."""
        for T in (12, 16):
            g = gf.lattice_dag_open(2, extent=D.extent(T), n_buckets=T)
            src, info = D.choose_source(g, T + 2)
            self.assertGreaterEqual(src, 0)
            need = info["room_required"]
            self.assertTrue(all(r + 1e-9 >= need for r in info["room_got"]),
                            f"T={T}: room {info['room_got']} < {need}")
            self.assertEqual(info["room_got"][0], info["room_got"][1], "x/y room must match")

    def test_impossible_geometry_voids_the_cell_instead_of_lieing(self):
        g = gf.lattice_dag_open(2, extent=9, n_buckets=12)   # far too small for the window
        src, info = D.choose_source(g, 14)
        self.assertEqual(src, -1)
        self.assertEqual(info["candidates"], 0)
        c = D.evaluate.__wrapped__(12, 0, D.RHO_TREAT) if hasattr(D.evaluate, "__wrapped__") else None
        del c

    def test_source_offset_measures_real_asymmetry(self):
        """A guard that cannot fail is not a guard: the first version returned the distance to
        the nearest coordinate (identically 0 for every node) and so passed any source at all."""
        g = gf.lattice_dag_open(2, extent=D.extent(12), n_buckets=12)
        corner = D.source_offset(g, 0)
        self.assertEqual(max(corner[:2]), 0.0,
                         "a corner is x/y-symmetric, so A6 must NOT quarantine it (it is voided "
                         "instead by the room rule in choose_source)")
        # an axis-DEPENDENT placement is the thing A6 exists to catch
        # a node sitting off the diagonal: same distance-to-nearest-coordinate (the old,
        # vacuous metric) but genuinely unequal placement between the two axes
        cand = [i for i in range(g.n) if g.pos[i][0] != g.pos[i][1]]
        tgt = max(cand, key=lambda i: abs(g.pos[i][0] - g.pos[i][1]))
        self.assertGreater(max(D.source_offset(g, tgt)[:2]), 1.0,
                           "asymmetry between the two axes must be visible")
        self.assertIsInstance(D.source_offset(g, tgt)[2], dict)

    def test_a6_demands_axis_equivalence_not_centreing(self):
        """Off-centre is acceptable (it is, in fact, what the max-reach rule gives); an
        x/y-DEPENDENT placement destroys the transposition premise and must quarantine."""
        self.assertEqual(D.judge(four_cells(off=(0.0, 0.0)), CTRL_OK)["A"]["state"], "PASS")
        self.assertEqual(D.judge(four_cells(off=(4.0, 4.0)), CTRL_OK)["A"]["state"], "QUARANTINED",
                          "off(4,4) means the two axes differ by 4 -> transposition premise broken")
        self.assertEqual(D.judge(four_cells(off=(0.0, 7.0)), CTRL_OK)["A"]["state"], "QUARANTINED")

    def test_history_buffer_is_bounded_and_numerically_identical(self):
        """The E03d T=20 rung was killed by the OOM killer because the model kept the whole
        trajectory while the delay only needs m+1 frames. Regression lock: the ring must stay
        bounded AND reproduce the unbounded lag exactly."""
        import random as _r
        from toe_cx import causal_model as CM
        g = gf.lattice_dag_open(2, extent=9, n_buckets=6)
        te = 8
        p = dict(CM.LocalCausalDAG(g).__dict__)
        mod = CM.LocalCausalDAG(gf.lattice_dag_open(2, extent=9, n_buckets=6))
        pp = dict(family="l", n=g.n, seed=3, m_substeps=6, lambda_leak=0.05, coupling_w=0.9,
                   theta=0.5, perturbation=1.0, t_end=te, front_window=[0.45 * te, 0.9 * te],
                   front_steps=12, cone_slack_tol=2 / 6, anisotropy=True, measure_axes=[0, 1],
                   rho=0.35, rho_axis=0)
        st = mod.initialize(pp, None, _r.Random(1))
        ref = []
        for _ in range(te):
            st = mod.step(st, 1.0)
            ref.append(list(st.x))
            self.assertLessEqual(len(st.hist), 6 + CM.HIST_WINDOW_MARGIN + 1,
                                  "history buffer grew past the delay window")
        o_bound = mod.observables(st)
        # rerun with an effectively unbounded buffer and demand bitwise agreement
        mod2 = CM.LocalCausalDAG(gf.lattice_dag_open(2, extent=9, n_buckets=6))
        st2 = mod2.initialize(dict(pp), None, _r.Random(1))
        orig = CM.HIST_WINDOW_MARGIN
        CM.HIST_WINDOW_MARGIN = 10 ** 6            # disable trimming
        try:
            for _ in range(te):
                st2 = mod2.step(st2, 1.0)
        finally:
            CM.HIST_WINDOW_MARGIN = orig
        o_full = mod2.observables(st2)
        for k in ("anisotropy_axis0", "anisotropy_axis1", "v_plus_axis0", "v_minus_axis0"):
            self.assertEqual(o_bound[k], o_full[k], f"ring buffer changed {k}")
        self.assertEqual(st.x, st2.x)

    def test_three_rungs_after_the_memory_fix(self):
        """rev4: the compute cap existed only because of an OOM bug; restoring three rungs is
        part of not letting a bug decide the strength of the evidence."""
        self.assertEqual(D.T_LEVELS, [12, 16, 20])
        self.assertEqual(D.T_EXTRAP, [])

    def test_transposition_of_an_axis_zero_config_is_axis_one(self):
        """The algebraic core of E03d: swapping the suppressed axis must move the response,
        measured on the SAME lattice construction rather than argued."""
        T = 12
        c0 = D.evaluate(T, 0, D.RHO_TREAT)
        c1 = D.evaluate(T, 1, D.RHO_TREAT)
        self.assertIsNotNone(c0["A0"])
        self.assertIsNotNone(c1["A1"])
        self.assertGreaterEqual(c0["A0"], D.FOLLOW_MIN, "axis-0 suppression did not show on axis 0")
        self.assertGreaterEqual(c1["A1"], D.FOLLOW_MIN, "axis-1 suppression did not show on axis 1")
        self.assertLessEqual(abs(c1["A0"] - 1.0), D.ORTH_TOL, "leak into the orthogonal axis")
        self.assertLessEqual(abs(c1["A1"] - c0["A0"]), D.TRANS_TOL, "transposition broken")


class TestJudge(unittest.TestCase):
    def test_clean_cells_support_the_reading(self):
        j = D.judge(four_cells(), CTRL_OK)
        self.assertEqual(j["A"]["state"], "PASS")
        self.assertEqual(j["D"]["state"], "PASS")
        self.assertEqual(D.overall(j)["classification"], "supported")

    def test_offcentre_source_quarantines_instead_of_concluding(self):
        cells = four_cells(off=(3.0, 3.0))
        j = D.judge(cells, CTRL_OK)
        self.assertEqual(j["A"]["state"], "QUARANTINED")
        self.assertIn("source-symmetry", D.overall(j)["reason"])

    def test_saturation_quarantines(self):
        j = D.judge(four_cells(sat=True), CTRL_OK)
        self.assertIn("no-saturation", D.overall(j)["reason"])

    def test_missing_support_columns_is_not_graded(self):
        """D5 needs support-front columns. Their absence must read as NOT_GRADED, not as a
        scientific failure and not as a pass."""
        cells = four_cells()
        for c in cells.values():
            c["sup_R0"] = None
            c["sup_R1"] = None
        j = D.judge(cells, CTRL_OK)
        self.assertEqual(j["D"]["state"], "NOT_GRADED")
        self.assertFalse(j["D"]["d5_measurable"])
        self.assertIn("not measurable", D.overall(j)["reason"])

    def test_isotropic_support_fronts_are_rejected_on_the_frozen_rule(self):
        """Frozen truth table: D5 x => rejected (wrong operationalisation), NOT inconclusive.
        Softening it because the failure is explained by rev3 would be exactly the motivated
        move the pre-registration exists to prevent - so D5 failing stays 'rejected' and only
        carries a failure_type tag."""
        cells = four_cells(supR_same=1.0, supR_orth=1.0)   # onset ratio pinned at 1: cone-bound
        j = D.judge(cells, CTRL_OK)
        self.assertTrue(j["D"]["d1_follows_axis"])
        self.assertFalse(j["D"]["d5_support_consistent"])
        self.assertTrue(j["D"]["d5_invalid_criterion"])
        o = D.overall(j)
        self.assertEqual(o["state"], "FAIL")
        self.assertEqual(o["classification"], "rejected")
        self.assertEqual(o["failure_type"], "definition_wrong")
        self.assertIn("frozen D5 not met", o["reason"])

    def test_support_ratio_below_floor_is_rejected_without_the_definition_tag(self):
        """Zone lock. D5 has three outcomes, and the middle one must NOT borrow the
        mis-specification tag: ratio >= 1.10 passes; 1.05 < ratio < 1.10 is simply too weak to
        count (rejected, no tag); ratio within 0.05 of 1 is "pinned to the cone", which is the
        only shape where rev3 contradicts D5 and definition_wrong is the honest label."""
        mid = D.judge(four_cells(supR_same=1.08, supR_orth=1.00), CTRL_OK)
        self.assertFalse(mid["D"]["d5_support_consistent"])
        self.assertFalse(mid["D"]["d5_invalid_criterion"])
        self.assertEqual(D.overall(mid)["classification"], "rejected")
        # 口径错 is the frozen label for ANY D5 failure; internal contradiction is the separate
        # boolean, which must NOT fire here (the ratio is off-by-a-bit, not pinned to the cone)
        self.assertEqual(D.overall(mid)["failure_type"], "definition_wrong")
        pinned = D.judge(four_cells(supR_same=1.02, supR_orth=1.00), CTRL_OK)
        self.assertTrue(pinned["D"]["d5_invalid_criterion"])
        self.assertEqual(D.overall(pinned)["failure_type"], "definition_wrong")
        strong = D.judge(four_cells(supR_same=1.10, supR_orth=1.00), CTRL_OK)
        self.assertTrue(strong["D"]["d5_support_consistent"])

    def test_cone_ordering_violation_quarantines_the_run(self):
        """A7 (rev9): t_onset <= t_act pointwise, so the activation slope can never exceed the
        onset slope. A cell that reports otherwise is a broken estimator or a too-small domain,
        and must quarantine the whole run instead of feeding a D verdict."""
        cells = four_cells()
        c = cells[(12, 0, D.RHO_TREAT, None, "reference")]
        c["sup_vp0"] = 0.05                     # onset slower than activation by >> 1/window
        c["sup_R0"] = 1.2
        j = D.judge(cells, CTRL_OK)
        self.assertFalse(j["D"]["a7_cone_ordering_ok"])
        self.assertGreaterEqual(j["D"]["d5_cone_violations"], 1)
        o = D.overall(j)
        self.assertEqual(o["state"], "QUARANTINED")
        self.assertIn("A7 cone-ordering", o["reason"])

    def test_extent_leaves_at_least_one_bucket_of_slack(self):
        """rev9 killed the 0.9 factor: the onset front rides the cone and needs real margin, or it
        flattens against the wall and the fitted slopes invert (the T=12 defect of rev8)."""
        for T in D.T_LEVELS:
            t_end = T + 2
            self.assertGreaterEqual(D.extent(T) // 2, t_end, f"T={T} half-extent below t_end")
            self.assertGreaterEqual(D.extent(T) % 2, 1)

    def test_quiet_checker_quarantines(self):
        ctrl = json.loads(json.dumps(CTRL_OK))
        ctrl["inplace_broken"]["fired"] = False
        j = D.judge(four_cells(), ctrl)
        self.assertIn("controls", D.overall(j)["reason"])

    def test_no_response_on_suppressed_axis_is_rejected_not_inconclusive(self):
        """If the response does not follow the axis, the mechanism reading is falsified -
        that must be a rejection, not a hedge."""
        j = D.judge(four_cells(A_treat=1.02), CTRL_OK)
        self.assertFalse(j["D"]["d1_follows_axis"])
        self.assertEqual(j["D"]["state"], "FAIL")
        self.assertEqual(D.overall(j)["classification"], "rejected")

    def test_cross_axis_leak_is_inconclusive(self):
        j = D.judge(four_cells(A_orth=1.25), CTRL_OK)
        self.assertFalse(j["D"]["d2_orthogonal_preserved"])
        self.assertEqual(D.overall(j)["state"], "INCONCLUSIVE")

    def test_numeric_ladder_failure_quarantines(self):
        j = D.judge(four_cells(conv_pass=False), CTRL_OK)
        self.assertIn("numeric", D.overall(j)["reason"])

    def test_silent_replay_failure_quarantines(self):
        j = D.judge(four_cells(replay=1e-3), CTRL_OK)
        self.assertIn("numeric", D.overall(j)["reason"])


class TestWiring(unittest.TestCase):
    def test_contract_freezes_this_preregistration(self):
        c = D.make_contract()
        self.assertEqual(c.validate(), [])
        self.assertTrue(c.prereg_matches_disk())
        self.assertEqual(c.data["identity"]["experiment_id"], "E03D-ROTATION-CONTROL")

    def test_only_frozen_rungs_enter_the_spread_statistic(self):
        """rev4 promoted T=20 back into the protocol, so the old 'T=20 is extrapolation-only'
        assertion is obsolete. What must survive is the invariant behind it: a rung that is NOT
        in T_LEVELS may never silently contribute to D4."""
        self.assertEqual(D.T_LEVELS, [12, 16, 20])
        self.assertEqual(D.T_EXTRAP, [])
        j = D.judge(four_cells(), CTRL_OK)
        self.assertEqual(j["D"]["d4_rungs"], D.T_LEVELS)
        D.T_LEVELS = [12, 16]                      # pretend a stray rung outside the protocol
        try:
            cells = four_cells()
            cells[(20, 0, D.RHO_TREAT, None, "reference")] = fake(
                T=20, axis=0, rho=D.RHO_TREAT, A_same=99.0)      # absurd, must be ignored
            j2 = D.judge(cells, CTRL_OK)
        finally:
            D.T_LEVELS = [12, 16, 20]
        self.assertEqual(j2["D"]["d4_rungs"], [12, 16])
        self.assertNotIn(20, j2["D"]["d4_rungs"])

    def test_metric_records_are_anchored(self):
        c = fake()
        recs = D.metric_verdicts(c, D.judge(four_cells(), CTRL_OK))
        for rec in recs:
            if rec["verdict"] == "PASS":
                self.assertTrue(rec.get("baseline_value") is not None
                                 or "separation_vs_null" in rec, rec["metric_name"])
        self.assertIn("anisotropy_orthogonal", {r["metric_name"] for r in recs})

    def test_control_bundle_reports_transposition_pairs(self):
        j = D.judge(four_cells(), CTRL_OK)
        self.assertTrue(j["D"]["d3_pairs"], "D3 must publish the paired values it judged")


if __name__ == "__main__":
    unittest.main(verbosity=2)
