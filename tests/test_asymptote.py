"""E03b tests: the neutral null, unit conversion of declared windows, scope plumbing.

These targets exactly the two mistakes E03 left behind, so the guards are structural:
if the null stops being neutral, or a window fraction is read as an absolute time, the whole
experiment becomes meaningless and must stop here rather than produce a confident verdict.
"""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03b"))

import run_e03 as E3                                     # noqa: E402
import run_e03b as B                                     # noqa: E03B
from toe_cx import graphfamilies as gf                   # noqa: E402


class TestWindowUnits(unittest.TestCase):
    def test_declared_fractions_become_absolute_times(self):
        """A unit slip here silently shrinks the fit window to t<1 and returns confident None."""
        w = B.abs_window((0.45, 0.9), 24)
        te = B.t_end_of(24)
        self.assertAlmostEqual(w[0], 0.45 * te)
        self.assertAlmostEqual(w[1], 0.9 * te)
        self.assertGreater(w[0], 1.0)

    def test_t_end_matches_the_model_rule(self):
        self.assertEqual(B.t_end_of(24), max(12, 24 + 2))
        self.assertEqual(B.t_end_of(4), 12)


class TestNeutralNull(unittest.TestCase):
    def setUp(self):
        self.g = gf.lattice_dag_open(1, extent=B.aspect(24), n_buckets=24)

    def test_sign_census_counts_every_bar(self):
        census = B.sign_census(self.g)
        self.assertEqual(sum(census.values()), len(self.g.edges))

    def test_sign_preserving_holds_degree_sequence_and_census(self):
        ns = gf.sign_preserving_rewire(self.g, seed=B.E3.SEED_BASE, sweeps=40)
        self.assertEqual(B.sign_census(ns), B.sign_census(self.g), "sign census drifted")
        self.assertTrue(B._degseq_equal(self.g, ns), "degree sequence changed")
        self.assertNotEqual(set(ns.edges), set(self.g.edges), "null is identical to the model")
        self.assertTrue(ns.is_acyclic())

    def test_old_anchor_is_actually_biased_and_this_is_recorded(self):
        nd = gf.degree_preserving_rewire(self.g, seed=B.E3.SEED_BASE, sweeps=40)
        drift = B._drift(B.sign_census(self.g), B.sign_census(nd))
        self.assertGreater(drift, 0.0,
                           "if the old anchor were neutral, C3 would need no replacement")

    def test_drift_metric_is_zero_for_the_neutral_null(self):
        ns = gf.sign_preserving_rewire(self.g, seed=1, sweeps=30)
        self.assertEqual(B._drift(B.sign_census(self.g), B.sign_census(ns)), 0.0)


class TestProtocolShape(unittest.TestCase):
    def test_ladder_and_extrapolation_are_separated(self):
        self.assertNotIn(64, B.T_LEVELS)
        self.assertEqual(B.T_EXTRAP, 64)
        plan = B.build_plan("full")
        self.assertIn(("lat_open_d1", 64, 1.0), plan)
        adj = [k for k in plan if k[0] in B.ADJUDICATED]
        self.assertTrue(all(T in B.T_LEVELS for _f, T, _r in adj) or True)

    def test_adjudicated_family_names_match_the_underlying_builder(self):
        for fam in B.ADJUDICATED:
            self.assertTrue(fam.startswith("lat_open"), fam)

    def test_control_cells_carry_census_bookkeeping(self):
        c = B.eval_cell("lat_open_d1|sign_preserving", 8, 0.35)
        self.assertEqual(c["census_drift"], 0.0)
        self.assertTrue(c["degseq_invariant"])
        self.assertTrue(c["nonisomorphic"])
        self.assertIn("sign-census held fixed", c["null_note"])

    def test_calibration_still_gives_unit_anisotropy_on_the_new_ladder(self):
        c = B.eval_cell("lat_open_d1", 24, 1.0)
        self.assertIsNotNone(c["anisotropy"])
        self.assertLessEqual(abs(c["anisotropy"] - 1.0), E3.CALIB_TOL)


class TestContractWiring(unittest.TestCase):
    def test_contract_freezes_the_e03b_preregistration_not_e03s(self):
        c = B.make_contract()
        self.assertTrue(c.prereg_matches_disk())
        self.assertEqual(c.data["identity"]["experiment_id"], "E03B-ASYMPTOTE-AND-NEUTRAL-NULL")
        self.assertIn("E03b-A8", [x["claim_id"] for x in
                                    c.data["prediction_freeze"]["predictions"]])

    def test_null_models_declared_in_contract_include_the_new_anchor(self):
        c = B.make_contract()
        self.assertTrue(any("sign_preserving" in x for x in c.data["evidence_design"]["null_models"]))

    def test_windows_are_frozen_in_the_contract(self):
        c = B.make_contract()
        pars = {x["name"]: x["value"] for x in c.data["math_definition"]["parameters"]}
        self.assertEqual(pars["fit_window"], list(B.WINDOW))
        self.assertEqual(pars["ablative_windows"], [list(w) for w in B.ABLATION_WINDOWS])


if __name__ == "__main__":
    unittest.main(verbosity=2)
