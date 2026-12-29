"""E09g tests: the theta grid, the two tiers, and the fact that a gate can only downgrade.

The registered claim is "the activation-ratio gap keeps its sign and stays within 2x across
theta in {0.25, 0.5, 0.75}". Three things deserve a test rather than a paragraph:

  * the grid and the bars are frozen in the preregistration AND in the contract, so widening the
    grid after seeing g(theta) fails a test instead of passing unnoticed;
  * theta genuinely does not enter the dynamics - if it did, the replay tier would be quoting a
    different system at each theta;
  * the verdict function must return QUARANTINED (not PASS) when the theta=0.5 link stops matching
    E09b, and must never let a failing replay anchor silently drop a cell from the sweep.
"""

import importlib.util as _ilu
import json
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b")):
    sys.path.insert(0, str(_p))

import run_e09 as E09                                          # noqa: E402
import run_e09b as E09B                                        # noqa: E402

_spec = _ilu.spec_from_file_location("run_e09g", ROOT / "experiments" / "E09g" / "run_e09g.py")
G = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(G)


def _row(theta, gap, *, A_rep_sat=1.2548, A_rep_lin=1.2432, estimable=True, f=0.0, points=None):
    """A synthetic cell in the same shape judge() consumes (no lattice needed)."""
    return {"theta": theta, "measured": True, "estimable": estimable,
            "gap_meas": gap, "gap_rep": gap, "A_sat_rep": A_rep_sat, "A_lin_rep": A_rep_lin,
            "A_sat_meas": (None if gap is None else 1.2432 + gap), "A_lin_meas": 1.2432,
            "f": f, "points": points or {"sat": [13, 13], "lin": [13, 13]},
            "r2": {"sat": [0.99, 0.99], "lin": [0.99, 0.99]}}


class TestPreregFrozen(unittest.TestCase):
    def test_grid_and_bars_are_frozen_in_code(self):
        self.assertEqual(tuple(G.THETAS), (0.25, 0.5, 0.75))
        self.assertEqual(G.STABILITY_FACTOR, 2.0)
        self.assertEqual(G.MIN_POINTS, 4)
        # the anchor bar and the band are inherited, not re-derived: a new tolerance here would be
        # a silent retune of E09b's line
        self.assertEqual(G.BAR_B, E09B.BAR_B)
        self.assertEqual((G.D_LO, G.D_HI), (E09B.D_LO, E09B.D_HI))

    def test_preregistration_names_the_grid_and_the_bar(self):
        text = (ROOT / "experiments" / "E09g" / "PREREGISTRATION.md").read_text("utf-8")
        for needle in ("0.25", "0.5", "0.75", "2.0", "12,24", "先注册，后计算"):
            self.assertIn(needle, text, f"preregistration lost {needle!r}")

    def test_contract_freezes_the_same_numbers(self):
        ct = G.make_contract()
        self.assertEqual(ct.validate(), [])
        preds = {p["claim_id"]: p for p in ct.data["prediction_freeze"]["predictions"]}
        self.assertEqual(preds["E09g-S1"]["threshold"], G.STABILITY_FACTOR)
        self.assertEqual(preds["E09g-G2"]["threshold"], G.MIN_POINTS)
        params = {p["name"]: p["value"] for p in ct.data["math_definition"]["parameters"]}
        self.assertEqual(params["theta_grid"], list(G.THETAS))
        self.assertEqual(params["band"], [G.D_LO, G.D_HI])
        self.assertEqual(params["tolerances"]["stability_factor"], G.STABILITY_FACTOR)


class TestThetaOnlyMovesTheEvent(unittest.TestCase):
    def test_onset_time_is_theta_independent(self):
        # a drive series that crosses eps early and theta later; eps crossing must not care about
        # theta, which is exactly what makes the replay tier legitimate
        series = [0.0] * 4 + [0.9] * 900
        t_eps = {th: E09.integrate_scalar(series, 1.0 / 256, theta=th)[0] for th in G.THETAS}
        self.assertEqual(len({round(v, 12) for v in t_eps.values()}), 1)
        # ...while the theta crossing does move, and monotonically later as theta rises
        t_th = [E09.integrate_scalar(series, 1.0 / 256, theta=th)[1] for th in G.THETAS]
        self.assertLess(t_th[0], t_th[1])
        self.assertLess(t_th[1], t_th[2])

    def test_replay_refuses_a_drive_that_never_reaches_theta(self):
        weak = [0.02] * 300
        self.assertIsNone(E09.integrate_scalar(weak, 1.0 / 256, theta=0.75)[1])


class TestRatio(unittest.TestCase):
    def test_ratio_recovers_the_measured_speed_ratio(self):
        times = {}
        for d in range(12, 25):
            times[(d, +1)] = 1.0 + d / 1.25
            times[(d, -1)] = 1.0 + d / 1.0
        r = G.ratio(times)
        self.assertTrue(r["estimable"])
        self.assertAlmostEqual(r["A"], 1.25, places=6)

    def test_too_few_points_is_not_estimable(self):
        times = {(d, +1): 1.0 + d for d in (12, 13, 14)}
        times.update({(d, -1): 1.0 + d for d in range(12, 25)})
        r = G.ratio(times)
        self.assertFalse(r["estimable"])
        self.assertIsNone(r["A"])


class TestJudge(unittest.TestCase):
    def _judge(self, rows):
        return G.judge({"rows": rows})

    def test_stable_gap_is_supported(self):
        J = self._judge([_row(0.25, 0.0112), _row(0.5, G.GAP_LEDGER), _row(0.75, 0.0121)])
        self.assertEqual(J["overall"]["state"], "PASS")
        self.assertEqual(J["overall"]["classification"], "supported")
        self.assertLessEqual(J["A"]["abs_gap_max_over_min"], 2.0)

    def test_sign_flip_is_rejected_as_definition_wrong(self):
        J = self._judge([_row(0.25, 0.0112), _row(0.5, G.GAP_LEDGER), _row(0.75, -0.0119)])
        self.assertEqual(J["overall"]["state"], "FAIL")
        self.assertEqual(J["overall"]["failure_type"], "definition_wrong")
        self.assertIn("per theta", J["overall"]["reason"])

    def test_magnitude_blowup_is_rejected(self):
        J = self._judge([_row(0.25, 0.0031), _row(0.5, G.GAP_LEDGER), _row(0.75, 0.0121)])
        self.assertEqual(J["overall"]["state"], "FAIL")
        self.assertGreater(J["A"]["abs_gap_max_over_min"], 2.0)

    def test_link_mismatch_quarantines_even_if_stable(self):
        J = self._judge([_row(0.25, 0.0112), _row(0.5, 0.0116), _row(0.75, 0.0121)])
        self.assertEqual(J["overall"]["state"], "QUARANTINED")
        self.assertEqual(J["overall"]["failure_type"], "tool_wrong")

    def test_single_estimable_theta_cannot_be_claimed(self):
        J = self._judge([_row(0.25, None, estimable=False), _row(0.5, G.GAP_LEDGER),
                          _row(0.75, None, estimable=False)])
        self.assertEqual(J["overall"]["state"], "QUARANTINED")
        self.assertEqual(list(J["A"]["gaps"]), [0.5])

    def test_dead_replay_anchor_does_not_drop_the_cell(self):
        # G1 failing makes the replay tier unquotable; it must NOT remove the measured cell from
        # the sweep (that would be exactly "挑一个让结论最干净的样本")
        J = self._judge([_row(0.25, 0.0112), _row(0.5, G.GAP_LEDGER, A_rep_sat=1.20),
                          _row(0.75, 0.0121)])
        self.assertFalse(J["A"]["G1_replay_quotable"])
        self.assertEqual(len(J["A"]["gaps"]), 3)
        self.assertEqual(J["overall"]["state"], "PASS")


class TestLedgerIfPresent(unittest.TestCase):
    LEDGER = ROOT / "evidence" / "ledgers" / "E09g_summary.json"

    def test_theta_half_still_reproduces_e09b(self):
        if not self.LEDGER.exists():
            self.skipTest("E09g ledger not emitted yet (lattice tier pending)")
        led = json.loads(self.LEDGER.read_text("utf-8"))
        half = [c for c in led["cells"] if c["theta"] == 0.5][0]
        e09b = json.loads((ROOT / "evidence" / "ledgers" / "E09b_summary.json").read_text("utf-8"))
        self.assertLessEqual(abs(half["gap_meas"] - e09b["judgement"]["gap_line_sat_minus_desat"]),
                             1e-6)

    def test_ledger_grid_is_the_registered_grid(self):
        if not self.LEDGER.exists():
            self.skipTest("E09g ledger not emitted yet")
        led = json.loads(self.LEDGER.read_text("utf-8"))
        self.assertEqual([c["theta"] for c in led["cells"]], list(G.THETAS))
        self.assertEqual(led["theta_grid"], list(G.THETAS))

    def test_program_status_quotes_the_generated_numbers(self):
        """§4p must quote the ledger, not a remembered value (handoff 3.11 / red line 5)."""
        if not self.LEDGER.exists():
            self.skipTest("E09g ledger not emitted yet")
        led = json.loads(self.LEDGER.read_text("utf-8"))
        doc = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        sec = doc.split("## 4p.")[1].split("## 5.")[0]
        for c in led["cells"]:
            self.assertIn(f"{c['gap_meas']:.6f}", sec, f"gap at theta={c['theta']} missing from §4p")
        self.assertIn(f"{led['judgement']['A']['abs_gap_max_over_min']:.4f}", sec)
        # reverse control: a gap that no run produced must not appear as data
        self.assertNotIn("0.011500", sec)
        self.assertNotIn("1.5000", sec)

    def test_readme_lists_the_e09g_entry_points(self):
        readme = (ROOT / "README.md").read_text("utf-8")
        self.assertIn("experiments.E09g.run_e09g --mode full", readme)
        self.assertIn("experiments.E09g.run_e09g --mode lattice", readme)


if __name__ == "__main__":
    unittest.main()
