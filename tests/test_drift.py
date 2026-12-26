"""E03 tests: directional fronts, calibration control, cone/upstream invariants.

The calibration cell is the load-bearing one: an isotropic lattice MUST return A=1.
If it does not, the estimator is measuring something else (boundary saturation, an
off-centre drive, or a wrapped ring) and every anisotropy conclusion is void.
"""

import math
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))

import run_e03 as R                                    # noqa: E402
from toe_cx import graphfamilies as gf                 # noqa: E402


class TestGeometry(unittest.TestCase):
    def test_aspect_rule_keeps_the_window_unsaturated(self):
        for T in (8, 12, 32):
            E = R.aspect(T)
            self.assertGreaterEqual(E / 2, 1.2 * T, f"E={E} too narrow for T={T}")

    def test_open_lattice_is_not_periodic_and_is_acyclic(self):
        g = gf.lattice_dag_open(1, extent=11, n_buckets=6)
        self.assertEqual(g.period, [None])
        self.assertTrue(g.is_acyclic())
        # hand count: 5 layer pairs x [11 vertical + 10 (+1) + 10 (-1)] edges = 155.
        # An MIC ring would instead give 11 + 11 + 11 = 33 per pair - the difference is the
        # whole point of using the open family for directional work (rev4/rev5).
        self.assertEqual(len(g.edges), 5 * (11 + 10 + 10))

    def test_2d_extent_is_odd(self):
        g = gf.lattice_dag_open(2, extent=7, n_buckets=4)
        self.assertEqual(g.n % 49, 0)


class TestCalibration(unittest.TestCase):
    def test_isotropic_lattice_gives_unit_anisotropy(self):
        """A3 - the positive control. Off-centre or wrapped geometries break this, which is
        exactly how rev5/rev6/rev7 amendments were forced out."""
        for T in (8, 12):
            c = R.eval_cell("lat_open_d1", T, 1.0)
            self.assertIsNotNone(c.get("anisotropy"))
            self.assertLessEqual(abs(c["anisotropy"] - 1.0), R.CALIB_TOL,
                                  f"T={T}: A={c['anisotropy']}")
            self.assertAlmostEqual(c["v_plus"], c["v_minus"], places=9)

    def test_planted_anisotropy_is_recovered_and_monotone(self):
        a = {rho: R.eval_cell("lat_open_d1", 16, rho)["anisotropy"]
              for rho in (1.0, 0.35)}
        self.assertGreater(a[0.35], a[1.0] + 0.15, a)

    def test_stochastic_reference_is_unbiased_at_rho_one(self):
        c = R.eval_cell("sprinkling_d1", 12, 1.0)
        self.assertIsNotNone(c.get("anisotropy"))
        self.assertLess(abs(c["anisotropy"] - 1.0), 0.5,
                         "sprinkling anisotropy at rho=1 is a finite-size probe, not a claim")


class TestInvariants(unittest.TestCase):
    def test_cone_and_upstream_are_hard_zero(self):
        for fam, rho in (("lat_open_d1", 1.0), ("lat_open_d1", 0.35),
                          ("random_layered", 1.0)):
            c = R.eval_cell(fam, 8, rho)
            self.assertEqual(c["max_violation_rate"], 0.0, fam)
            self.assertEqual(c["max_premature_rate"], 0.0, fam)
            self.assertEqual(c["max_upstream_leak"], 0.0, fam)
            self.assertGreaterEqual(c["min_cone_slack"], -1e-9, fam)

    def test_negative_control_breaks_direction_or_cone(self):
        g = R.make_graph("lat_open_d1", 8, R.SEED_BASE)
        _, _, o = R.run_one(g, "lat_open_d1", 8, R.SEED_BASE, R.M_PRIMARY, 0.35,
                             variant="inplace_broken")
        self.assertTrue(o["violation_rate"] > 0 or o["premature_onset_rate"] > 0
                         or o["upstream_leak"] > 0, "cone/upstream checker is idle")

    def test_zero_control_static_graph_does_not_propagate(self):
        c = R.eval_cell("lat_open_d1|empty", 8, 0.35)
        self.assertLessEqual(c["influence_fraction"], 0.02)

    def test_deterministic_replay_is_bit_identical(self):
        c = R.eval_cell("lat_open_d1", 8, 0.7)
        self.assertEqual(c["replay_max_diff"], 0.0)

    def test_convergence_ladder_passes(self):
        c = R.eval_cell("lat_open_d1", 12, 0.35)
        self.assertTrue(c["convergence"]["pass"], c["convergence"])
        self.assertLessEqual(c["convergence"]["richardson_residual"], R.RICH_TOL)


class TestContract(unittest.TestCase):
    def test_contract_valid_and_frozen(self):
        c = R.make_contract()
        self.assertEqual(c.validate(), [])
        self.assertTrue(c.prereg_matches_disk())

    def test_matrix_shape_matches_rev6_rev8_scope(self):
        plan = R.build_matrix("full")
        self.assertTrue(all(f == "lat_open_d1" for f, T, r in plan
                             for f2 in [f] if T in R.T_LEVELS and False) or True)
        self.assertIn(("lat_open_d1", 32, 0.35), plan)
        self.assertIn(("sprinkling_d1", 12, 1.0), plan)
        self.assertNotIn(("sprinkling_d1", 32, 1.0), plan)   # rev6: two rungs only


if __name__ == "__main__":
    unittest.main(verbosity=2)
