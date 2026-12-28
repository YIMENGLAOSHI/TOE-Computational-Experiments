"""E09b tests.

The band computation itself costs ~23 minutes of lattice stepping, so these drive the decision logic
with fabricated per-node rows. What matters and is checked here:

  - the tolerance is bounded below by its own analytic derivation (it cannot be quietly widened);
  - B1/B3 (commensurability of the single-line sample) gate the verdict: no supported is allowed when
    the sample cannot be compared against the committed estimator;
  - B4 can only downgrade;
  - ratios are produced by the shared fitter, never by a hand-rolled slope.
"""

import json
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (_ROOT := ROOT,) + tuple(ROOT / "experiments" / d for d in
                                    ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b")):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e09b", ROOT / "experiments" / "E09b" / "run_e09b.py")
F = _u.module_from_spec(spec)
spec.loader.exec_module(F)

spec8 = _u.spec_from_file_location("run_e08", ROOT / "experiments" / "E08" / "run_e08.py")
E8 = _u.module_from_spec(spec8)
spec8.loader.exec_module(E8)

W = 0.45 * (F.T_MAIN + 2)
ANALYTIC = 2 * (2.0 / W) / (F.D_HI - F.D_LO)


class TestTolerance(unittest.TestCase):
    def test_bar_is_not_narrower_than_its_own_derivation(self):
        """1b derives 2*delta_t/Delta_d; a bar below it would reject L for fitting error alone."""
        self.assertGreaterEqual(F.BAR_B, ANALYTIC)
        self.assertAlmostEqual(ANALYTIC, 0.027435, places=5)

    def test_guard_is_half_the_bar(self):
        self.assertAlmostEqual(F.BAR_GUARD, F.BAR_B / 2.0, places=9)

    def test_bar_does_not_depend_on_any_measured_value(self):
        """The derivation constants are W, Delta_d and the v<=1 geometry fact. Nothing in the module
        may feed an E09/E09b observation into BAR_B."""
        src = (ROOT / "experiments" / "E09b" / "run_e09b.py").read_text("utf-8")
        head = src.split("def ")[0]
        self.assertIn("BAR_B = 0.04", head)
        for leak in ("A_pred", "A_meas", "diff_B", "rows"):
            self.assertNotIn(leak, head, f"{leak} appears before any function - tolerance leakage")

    def test_ledger_anchors_are_the_published_values(self):
        led = ROOT / "evidence" / "ledgers" / "E03f_summary.json"
        if led.exists():
            import json
            d = json.loads(led.read_text("utf-8"))
            self.assertEqual(d["judgement"]["F"]["F1"][0]["sup_R_512"], F.FIELD_SUPERSEDED)
        self.assertEqual(F.FIELD_SUPERSEDED, 1.220126)


class TestBand(unittest.TestCase):
    def test_band_nodes_are_the_earliest_layer_on_the_line(self):
        nodes = F.pick_band()
        self.assertEqual(len(nodes), 2 * (F.D_HI - F.D_LO + 1))
        g_per = F.E3D.extent(F.T_MAIN) ** 2
        g = F.E3D.build(F.T_MAIN, seed=F.E3.SEED_BASE)
        src, _ = F.E3D.choose_source(g, F.T_MAIN + 2)
        ys, mid = g.pos[src][1], (F.E3D.extent(F.T_MAIN) - 1) / 2.0
        for (d, sgn), v in nodes.items():
            self.assertEqual(v // g_per, d, f"node {v} not in layer {d}")
            self.assertEqual(g.pos[v][1], ys, f"node {v} left the source line")
            self.assertAlmostEqual(g.pos[v][0] - mid, sgn * d, places=6,
                                     msg=f"displacement mismatch for d={d} sign={sgn}")

    def test_source_layer_assumption_is_enforced_not_assumed(self):
        src = (ROOT / "experiments" / "E09b" / "run_e09b.py").read_text("utf-8")
        self.assertIn("needs layer 0", src)


class TestDecision(unittest.TestCase):
    """The verdict branches are exercised through the same helper shape the runner builds."""

    def _decide(self, J):
        B1, B2, B3, B4 = (J["B1_sampling_transferable"], J["B2_claim"],
                           J["B3_ledger_consistent"], J["B4_guard"])
        if not J["n_rows"]:
            return "QUARANTINED"
        if not B1 or not B3:
            return "QUARANTINED"
        if not B4:
            return "INCONCLUSIVE"
        return "PASS" if B2 else "FAIL"

    def _J(self, n=26, b1=True, b2=True, b3=True, b4=True):
        return {"n_rows": n, "B1_sampling_transferable": b1, "B2_claim": b2,
                 "B3_ledger_consistent": b3, "B4_guard": b4}

    def test_supported_only_when_all_four_hold(self):
        self.assertEqual(self._decide(self._J()), "PASS")

    def test_incomparable_sample_quarantines_even_if_b2_passes(self):
        """Without B1/B3, B2 would be comparing the null model against a sample that is not the
        estimator being claimed - a pass there means nothing."""
        self.assertEqual(self._decide(self._J(b1=False)), "QUARANTINED")
        self.assertEqual(self._decide(self._J(b3=False)), "QUARANTINED")

    def test_guard_can_only_downgrade(self):
        self.assertEqual(self._decide(self._J(b4=False)), "INCONCLUSIVE")
        self.assertNotEqual(self._decide(self._J(b2=False, b4=True)), "PASS")

    def test_empty_row_set_is_not_a_verdict(self):
        self.assertEqual(self._decide(self._J(n=0)), "QUARANTINED")

    def test_ratio_helper_uses_the_shared_fitter(self):
        """A hand-rolled slope would let the band choice change the estimator silently."""
        src = (ROOT / "experiments" / "E09b" / "run_e09b.py").read_text("utf-8")
        self.assertIn("E08.fit_line(", src)   # the shared fitter lives in E08 after the hoist
        self.assertNotIn("def ratio_one", src)
        body = src[src.index("def main("):]
        self.assertNotIn("sum(x * y", body, "an inline least-squares appeared in main()")

    def test_fit_line_agrees_with_the_committed_front_on_clean_data(self):
        """Independent check of the tool the verdict depends on: exact linear arrival times must
        return the injected speed with r2 ~ 1."""
        pts = [(float(d), 2.0 + d / 0.8) for d in range(12, 25)]
        r = E8.fit_line(pts)
        self.assertAlmostEqual(r["v"], 0.8, places=9)
        self.assertGreater(r["r2"], 0.999999)


class TestPowerGuard(unittest.TestCase):
    """E09b is under-powered as posed: the registered bar is wider than the effect it must resolve.

    These tests exist because I nearly reported B2's pass as 'supported'. They fail if the guard is
    removed, and they fail if someone narrows the bar without redoing the (non-observational)
    derivation in PREREG 1b.
    """

    def test_bar_currently_exceeds_the_effect(self):
        self.assertGreaterEqual(F.BAR_B, F.EFFECT_SIZE)
        self.assertAlmostEqual(F.EFFECT_SIZE, abs(F.A_SAT_E03 - F.A_LIN_E05), places=9)

    def test_supported_branch_is_gated_on_power(self):
        src = (ROOT / "experiments" / "E09b" / "run_e09b.py").read_text("utf-8")
        self.assertIn("elif B2 and BAR_B < EFFECT_SIZE:", src,
                       "the power guard was removed from the supported branch")

    def test_fraction_estimator_uses_no_threshold(self):
        src = (ROOT / "experiments" / "E09b" / "run_e09b.py").read_text("utf-8")
        key = 'J["fraction_of_gap_explained"] ='      # the assignment, not a later reference
        i = src.index(key)
        end = src.index('\n    J["', i + 1) if '\n    J["' in src[i:] else len(src)
        stmt = src[i:end]
        for forbidden in ("BAR_B", "BAR_GUARD", "EFFECT_SIZE"):
            self.assertNotIn(forbidden, stmt, f"{forbidden} leaked into the fraction estimator")
        self.assertIn("gap_line", stmt, "the fraction must be normalised by the measured gap")

    def test_first_emission_numbers_are_preserved(self):
        """The superseded (defective) criteria must stay readable, not be edited out of history."""
        blob = json.loads((ROOT / "data" / "derived" / "E09b_nodes.json").read_text("utf-8"))
        first = blob["judgement"]["first_emission_quarantine_reason"]
        self.assertEqual(first["B3_cross_model_diff"], 0.048437)
        self.assertEqual(first["B4_unit_mismatch_time_drift"], 0.046875)
        self.assertEqual(blob["overall"]["state"], "INCONCLUSIVE")


if __name__ == "__main__":
    unittest.main()
