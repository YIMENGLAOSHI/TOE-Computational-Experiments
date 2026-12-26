"""E04 tests: analytic anchors, bar bookkeeping, and rung-spacing-agnostic order estimation.

Three bugs found by these tests during development, kept here as regression locks:
  * a cut bar was assembled as a bar to ground, so removing bars STIFFENED the net (spectra
    moved up instead of down);
  * the convergence order was computed as log2(e1/e2), which is only right when the spacing
    halves - on a 32->48 probe it read a genuine second-order error as "order 1.14";
  * pairing the two eigenvalues closest to the degenerate value conflated "split" with "moved
    away", so the mode-density count had to be reported alongside the gap.
"""

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E04"))

import run_e04 as Q                                          # noqa: E402
import numpy as np                                           # noqa: E402


class TestBarsAndAssembly(unittest.TestCase):
    def test_ring_bars_are_counted_separate_from_cut_bars(self):
        """The bug: diag += tau*(4-deg) turned every CUT bar into a ground spring."""
        E = 8
        full = Q.bars_grid(E)
        ghosts = [b for b in full if b[1] < 0]
        interior = [b for b in full if b[1] >= 0]
        self.assertEqual(len(ghosts), 4 * E, "perimeter bars to the clamped ring")
        K = Q.assemble(E, interior)                     # all ring bars removed
        self.assertTrue(np.allclose(np.diag(K), 0.0, atol=1e-12) is False)
        sp_cut = Q.spectrum(E, interior)
        sp_full = Q.spectrum(E)
        self.assertLess(min(sp_cut), min(sp_full), "removing supports must soften, not stiffen")

    def test_cutting_bars_always_softens(self):
        E = 12
        base = Q.bars_grid(E)
        rng = __import__("random").Random(3)
        f0 = min(Q.spectrum(E))
        for frac in (0.05, 0.10, 0.20):
            bars = rng.sample(base, int(round((1 - frac) * len(base))))
            self.assertLess(min(Q.spectrum(E, bars)), f0 * (1 - 1e-9),
                             f"drop {frac} did not soften the fundamental")

    def test_assembly_matches_closed_form(self):
        """A1/B3: three independent eigenvalue paths on the perfect grid."""
        E = 16
        sp = Q.spectrum(E)
        ref = sorted(Q.omega_closed(E, m, n) for m in range(1, E + 1) for n in range(1, E + 1))
        self.assertLess(max(abs(a - b) / b for a, b in zip(sp[:12], ref[:12])), 1e-9)
        self.assertLess(abs(Q.omega_closed(E, 2, 1) - Q.omega_numeric(E, 2, 1)), 1e-9)

    def test_degeneracy_is_exact_on_the_square_net(self):
        for E in (8, 16, 32):
            st = Q.pair_stat(Q.spectrum(E), Q.omega_closed(E, 2, 1))
            self.assertEqual(st["n_peak"], 2, f"E={E}")
            self.assertLess(st["pair_gap"], 1e-9, f"E={E}")


class TestAnchors(unittest.TestCase):
    def test_discrete_always_below_continuum(self):
        """P1 - the sin(x) < x sign prediction, the reason no external reference is needed."""
        for E in (8, 16, 32, 64):
            for (m, n) in Q.MODES:
                r = Q.omega_closed(E, m, n) / Q.omega_cont(m, n)
                self.assertLess(r, 1.0, f"E={E} mode={(m, n)}")
                self.assertGreater(r, 0.9)

    def test_order_estimator_is_spacing_agnostic(self):
        """rev2 lock: order must not depend on whether the rungs halve."""
        e1, h1 = 1.0e-2, 1.0 / 33
        e2, h2 = 2.5e-3, 1.0 / 65
        p_halving = Q.convergence_order(e1, e2, h1, h2)
        # same physical h^2 law on a non-halving pair (32 -> 48)
        h3 = 1.0 / 49
        e3 = 1.0e-2 * (h3 / h1) ** 2
        p_other = Q.convergence_order(1.0e-2, e3, h1, h3)
        # h(16->32) is not exactly 2, so the honest expectation is the value the formula gives
        self.assertAlmostEqual(p_halving, math.log(4.0) / math.log(h1 / h2), places=9)
        self.assertAlmostEqual(p_other, 2.0, places=6,
                                msg="a log2-based estimator reads ~1.14 here - that was rev2's bug")

    def test_energy_converges_at_second_order(self):
        vals = [abs(Q.energy_discrete(E, 1, 1) / Q.energy_cont(1, 1) - 1.0) for E in (16, 32, 64)]
        o = Q.convergence_order(vals[1], vals[2], Q.h_of(32), Q.h_of(64))
        self.assertGreater(o, 1.6)
        self.assertLess(o, 2.4)

    def test_energy_matches_continuum_at_the_preregistered_rung(self):
        for (m, n) in Q.MODES:
            rel = abs(Q.energy_discrete(16, m, n) / Q.energy_cont(m, n) - 1.0)
            self.assertLessEqual(rel, 0.15, f"mode {(m, n)}")


class TestDegeneracyDetector(unittest.TestCase):
    def test_band_count_distinguishes_split_from_shift(self):
        sp = [50.0, 70.4, 70.5, 120.0]          # both partners present, slightly split
        st = Q.pair_stat(sp, 70.0, band=0.10)
        self.assertEqual(st["n_peak"], 2)
        self.assertLess(st["pair_gap"], 0.01)
        sp2 = [50.0, 77.6, 90.0, 120.0]         # pair moved out of the band together
        st2 = Q.pair_stat(sp2, 70.0, band=0.10)
        self.assertLess(st2["n_peak"], 2, "a pure shift must not be read as a split")

    def test_dropping_bars_lifts_the_double_peak(self):
        E = 16
        ref = Q.omega_closed(E, 2, 1)
        base = Q.pair_stat(Q.spectrum(E), ref)
        self.assertEqual(base["n_peak"], 2)
        broke = 0
        for k in range(4):
            bars = Q.drop_bars(Q.bars_grid(E), Q.SEED_BASE + k, 0.10)
            if Q.pair_stat(Q.spectrum(E, bars), ref)["n_peak"] < 2:
                broke += 1
        self.assertEqual(broke, 4)

    def test_rewire_degree_sequence_is_measured_not_assumed(self):
        """rev1(b): the rewirer keeps the bar COUNT, and the test checks whether degrees survive."""
        E = 16
        r = Q.eval_perturb(0, E, "rewire")
        self.assertIn("degseq_equal", r)
        self.assertIsInstance(r["degseq_equal"], bool)


class TestJudgement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = {E: Q.eval_grid(E) for E in (16, 32)}
        cls.grid[32]["runtime_ms"] = 1.0
        cls.pert = {"drop": Q.run_perturb_series(16, "drop", 3),
                     "rewire": Q.run_perturb_series(16, "rewire", 3)}
        cls.ctrl = Q.controls()
        cls.j = Q.judge(cls.grid, cls.pert, cls.ctrl)

    def test_a_layer_passes(self):
        self.assertEqual(self.j["A"]["state"], "PASS")

    def test_b3_degeneracy_reported_with_magnitude(self):
        self.assertTrue(self.j["B"]["b3"])
        self.assertLessEqual(self.j["B"]["b3_max_degeneracy_error"], Q.DEGEN_TOL)

    def test_c_layer_degeneracy_lift_detected(self):
        self.assertTrue(self.j["C"]["c1_degeneracy_liftable"])
        self.assertTrue(self.j["C"]["c2_softening_sign"])

    def test_every_mode_lands_in_exactly_one_bucket(self):
        """'listed, never dropped' is only true if modes we CANNOT grade also get a bucket."""
        B = self.j["B"]
        allm = {f"{m}{n}" for (m, n) in Q.MODES}
        buckets = [B["b4_modes_in_band"], B["b4_modes_out_of_band"], B["b4_modes_ungradeable"]]
        union = set().union(*buckets)
        self.assertEqual(union, allm, f"missing: {allm - union}")
        for i in range(len(buckets)):
            for j in range(i + 1, len(buckets)):
                self.assertFalse(set(buckets[i]) & set(buckets[j]), "buckets overlap")
        self.assertTrue(B["b4_partition_ok"])
        self.assertEqual(B["b4_note"], "out-of-band modes are listed, never dropped from the count")


class TestWiring(unittest.TestCase):
    def test_contract_is_valid_and_frozen(self):
        c = Q.make_contract()
        self.assertEqual(c.validate(), [])
        self.assertTrue(c.prereg_matches_disk())
        self.assertEqual(c.data["identity"]["experiment_id"], "E04-CONTINUUM-SPECTRUM")
        names = {p["claim_id"] for p in c.data["prediction_freeze"]["predictions"]}
        self.assertIn("E04-B1", names)

    def test_zero_bar_net_is_identically_soft(self):
        self.assertTrue(Q.controls()["empty"]["all_zero"])

    def test_pipeline_replays_bit_for_bit(self):
        self.assertEqual(Q.controls()["replay_diff"], 0.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
