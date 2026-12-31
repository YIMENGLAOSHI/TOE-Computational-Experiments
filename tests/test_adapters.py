"""Adapter tests: the transcribed upstream formulas and their refusal boundaries."""

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import adapters                                       # noqa: E402
from toe_cx.adapters import cavewire, cdsi, garden_simulator, hoptether   # noqa: E402


class TestHoptether(unittest.TestCase):
    def test_free_fall_without_tether_is_analytic(self):
        r = hoptether.simulate_rk4(k=1.0, c=0.0, v0=2.0, alpha_deg=0.0, t_end=0.2, dt=1e-4)
        self.assertLess(abs(r["energy_dissipated"]), 1e-12)
        self.assertFalse(r["pass"] is None)

    def test_refinement_and_event_locator_agree(self):
        g = hoptether.reproduction_gate()
        self.assertTrue(g["pass"], g)
        self.assertLess(g["abs_diff_refinement_deg"], 0.5)
        self.assertLess(g["abs_diff_vs_event_deg"], 0.5)

    def test_nominal_vertical_passes_and_lateral_fails(self):
        """Reproduces the direction of upstream's C-T1 finding without importing its numbers."""
        vertical = hoptether.simulate_rk4(k=100.0, c=2.0, v0=4.0, alpha_deg=0.0)
        lateral = hoptether.simulate_rk4(k=100.0, c=2.0, v0=4.0, alpha_deg=90.0)
        self.assertTrue(vertical["pass"])
        self.assertFalse(lateral["pass"])

    def test_no_global_mass_mutation(self):
        before = hoptether.MASS
        hoptether.simulate_rk4(k=5.0, c=0.5, v0=3.0, alpha_deg=10.0, m=7.0)
        self.assertEqual(hoptether.MASS, before, "adapter reintroduced the global write")

    def test_physics_model_surface_for_runner(self):
        m = hoptether.HoptetherTetherReference()
        st = m.initialize({"l0": 2.0, "k": 20.0, "c": 0.5, "v0": 4.0, "alpha_deg": 0.0},
                          None, None)
        o = m.observables(st)
        self.assertIn("height_m", o)
        self.assertTrue(all(math.isfinite(v) for v in m.conserved_or_balance_terms(st).values()
                            if isinstance(v, float)))


class TestCavewire(unittest.TestCase):
    def test_j1_to_j4_nominal_case(self):
        c = cavewire.check_judges(length_m=50.0, area_mm2=1.31, freq_hz=433e6, coax=False)
        self.assertLessEqual(c["values"]["J1_drop_ratio"], 0.10)
        self.assertGreaterEqual(c["values"]["J2_rssi_dbm"], -80.0)
        self.assertLessEqual(c["values"]["J3_mass_kg"], 3.0)
        self.assertGreaterEqual(c["values"]["J4_break_n"], 50.0)
        self.assertTrue(c["pass"])

    def test_negative_controls_are_worse_not_equivalent(self):
        base = cavewire.check_judges()
        self.assertLess(base["negative_controls"]["2450_mhz_over_long_coax"],
                         cavewire.rssi_dbm(50.0, 433e6, d_m=50.0))
        self.assertGreater(base["negative_controls"]["hair_thin_conductor"],
                            base["values"]["J1_drop_ratio"])

    def test_mass_and_resistance_scale_linearly_with_length(self):
        r1 = cavewire.copper_resistance(50.0, 1.31)
        r2 = cavewire.copper_resistance(100.0, 1.31)
        self.assertAlmostEqual(r2 / r1, 2.0, places=9)
        m1 = cavewire.tether_mass_kg(10.0, 1.31)
        m2 = cavewire.tether_mass_kg(20.0, 1.31)
        self.assertAlmostEqual(m2 / m1, 2.0, places=9)

    def test_assumed_parameters_are_declared(self):
        prov = cavewire.cavewire_provenance()
        self.assertIn("sigma_kevlar", prov["assumed_parameters"])
        self.assertIn("insul_kg_per_m", prov["assumed_parameters"])

    def test_constraints_report_magnitudes_not_boolean_pass(self):
        c = cavewire.CavewireTetherReference()
        bad = c.constraints(length_m=500.0, area_mm2=0.128)
        self.assertGreater(bad["J1_drop"], 0.0)
        self.assertGreaterEqual(bad["J3_mass"], 0.0)


class TestCdsiL1(unittest.TestCase):
    """PG1/PG2 style structural accounting on the minimal singletons."""

    def test_braced_square_is_rigid_modulo_rigid_modes(self):
        d = cdsi.pg1_four_node_net().mode_decomposition()
        self.assertEqual(d["nullity_K"], 3)
        self.assertEqual(d["rigid_in_null_rank"], 3)
        self.assertEqual(d["internal_soft_modes"], 0)
        self.assertTrue(d["closure_ok"])

    def test_unbraced_square_carries_one_mechanism(self):
        d = cdsi.pg1_square_unbraced().mode_decomposition()
        self.assertEqual(d["internal_soft_modes"], 1)
        self.assertEqual(d["nullity_K"], 4)

    def test_triangle_net_closure_residual_below_pg2_threshold(self):
        d = cdsi.pg2_triangle_net().mode_decomposition()
        self.assertLess(d["closure_residual_max"], cdsi.CLOSURE_TOL)

    def test_tension_only_never_compresses(self):
        net = cdsi.pg1_four_node_net()
        compressed = [(-0.1, -0.1), (0.1, 0.1), (0.1, 0.1), (-0.1, 0.1)]
        self.assertTrue(all(t >= 0.0 for t in net.tensions(compressed)))

    def test_maxwell_count_is_reported_but_not_used_as_rigidity(self):
        """The M1 contract forbids reading a Maxwell count as rigidity: the unbraced square has
        count +1 yet is a mechanism, the braced one is -1 yet is not infinitesimally rigid
        beyond rigid modes. Both must be visible in the same record."""
        a = cdsi.pg1_square_unbraced().mode_decomposition()
        b = cdsi.pg1_four_node_net().mode_decomposition()
        self.assertGreater(a["maxwell_count"], b["maxwell_count"])
        self.assertGreater(a["internal_soft_modes"], b["internal_soft_modes"])

    def test_provenance_states_which_path_ran(self):
        self.assertIn(cdsi.cdsi_provenance()["path"],
                      ("upstream_import", "reference_reimplementation"))


class TestGardenSimulatorBoundary(unittest.TestCase):
    def setUp(self):
        self.g = garden_simulator.GardenSimulatorGraph(
            [{"id": "A", "state": "blocked"}, {"id": "B", "state": "ok"},
             {"id": "C", "state": "ok"}, {"id": "D", "state": "ok"}],
            [{"from": "A", "to": "B", "kind": "prereq"},
             {"from": "B", "to": "C", "kind": "prereq"},
             {"from": "A", "to": "D", "kind": "audit"}])

    def test_structural_analysis_works(self):
        self.assertEqual(self.g.blocked_nodes(), {"A"})
        self.assertIn("B", self.g.effectively_blocked())
        self.assertEqual(self.g.consumers_of("A"), ["B", "D"])
        self.assertEqual(len(self.g.simulate_budget(max_b=2)), 2)

    def test_refused_as_physics(self):
        with self.assertRaises(garden_simulator.GovernanceIsNotPhysics):
            self.g.rhs()
        with self.assertRaises(garden_simulator.GovernanceIsNotPhysics):
            self.g.initialize()

    def test_falsification_record_travels_with_the_tool(self):
        rec = self.g.summary()["falsification_record"]
        self.assertEqual(rec["verdict"], "rejected for scheduling use")
        self.assertLess(rec["observed"]["prevalence_baseline_rmse"],
                         min(rec["observed"]["rmse_three_blocking_semantics"]))

    def test_unknown_edge_kind_is_rejected(self):
        with self.assertRaises(ValueError):
            garden_simulator.GardenSimulatorGraph(
                [{"id": "A", "state": "ok"}], [{"from": "A", "to": "A", "kind": "vibes"}])

    def test_no_physics_model_interface_exposed(self):
        self.assertFalse(hasattr(self.g, "step"))
        self.assertFalse(hasattr(self.g, "conserved_or_balance_terms"))


class TestAdapterRegistry(unittest.TestCase):
    def test_all_adapters_declare_pins(self):
        for fn in (cdsi.cdsi_provenance, cavewire.cavewire_provenance,
                   hoptether.hoptether_provenance):
            self.assertIn("pinned", fn())

    def test_pinned_table_covers_every_adapter(self):
        """T1 契约：pin 必须是不可变 commit SHA（40 位十六进制），
        并逐文件记录当时的 git blob SHA。main@日期 这种可变引用一律不允许。"""
        self.assertEqual(set(adapters.PINNED), {"CDSI", "hoptether", "cavewire",
                                                 "garden-simulator"})
        for name, pin in adapters.PINNED.items():
            self.assertIsInstance(pin, dict, name)
            self.assertRegex(pin["commit"], r"^[0-9a-f]{40}$", name)
            self.assertTrue(pin["files"], name)
            for path, blob in pin["files"].items():
                self.assertRegex(blob, r"^[0-9a-f]{40}$", "%s/%s" % (name, path))
        self.assertNotIn("main@", str(adapters.PINNED),
                         "PINNED 里不允许再出现可变引用 main@…")


if __name__ == "__main__":
    unittest.main(verbosity=2)
