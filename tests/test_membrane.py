"""E02 tests: membrane convergence, negative controls, reference agreement.

Anchors: if these fail, every E02 number is void - the tool is wrong, not the conjecture.
"""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E02"))

from toe_cx.membrane import (Chain1D, Net, ShapeError,    # noqa: E402
                             fd_reference, sample_reference)

P = dict(k=1.0e4, t0=100.0, LOAD=10.0)


def l2_chain(N: int, mode: str = "direct", load: str = "variable") -> float:
    g = Chain1D(N)
    f = g.load_variable(P["LOAD"]) if load == "variable" else g.load(P["LOAD"])
    K = (g.assemble_swapped() if mode == "swapped"
         else g.assemble_direct(diag_only=(mode == "diag_only")))
    w = g.solve(K, f)
    an = (g.analytic_variable if load == "variable" else g.analytic)
    errs = [abs(w[u] - an(g.coords[u][0], P["LOAD"])) for u in g.interior]
    return math.sqrt(sum(d * d for d in errs) / len(errs))


class TestChain(unittest.TestCase):
    def test_second_order_convergence(self):
        e16, e32 = l2_chain(16), l2_chain(32)
        p = math.log2(e16 / e32)
        self.assertGreaterEqual(p, 1.6, f"order {p}")
        self.assertLessEqual(p, 2.4, f"order {p}")

    def test_uniform_load_is_superconvergent(self):
        """The quadratic deflection is EXACT for the 3-point stencil; documenting this
        prevents someone from 'measuring' a convergence order on it later."""
        for N in (16, 64):
            self.assertLess(l2_chain(N, load="uniform"), 1e-12)

    def test_missing_inv_l_control_fires(self):
        e16, e32 = l2_chain(16, mode="swapped"), l2_chain(32, mode="swapped")
        p = math.log2(e16 / e32) if e32 else 0.0
        self.assertFalse(1.6 <= p <= 2.4, "the wrong assembly converged - control is idle")
        self.assertGreater(e32, 100 * l2_chain(32), "wrong assembly is not wrong enough")

    def test_frequency_converges(self):
        g = Chain1D(64)
        rel = abs(g.fundamental_frequency() - g.analytic_frequency()) / g.analytic_frequency()
        self.assertLess(rel, 0.01, f"freq rel err {rel}")

    def test_nodal_mass_is_consistent(self):
        """Fixed node mass would push omega to 0 as h -> 0: the lumping must be mu*h."""
        self.assertAlmostEqual(Chain1D(16).nodal_mass(), 1.0 / 16, places=12)


class TestNet2D(unittest.TestCase):
    def test_direct_vs_hessian_agree(self):
        g = Net(9)
        d = float(abs(g.assemble_hessian() - g.assemble_direct()).max())
        rel = d / float(abs(g.assemble_direct()).max())
        self.assertLessEqual(rel, 1e-8, f"assembly paths disagree: {rel}")

    def test_swapped_assembly_same_shape_wrong_physics(self):
        g = Net(9)
        K = g.assemble_swapped()
        self.assertEqual(K.shape, (g.dofs, g.dofs))
        w = g.solve(K, g.load(10.0))
        wr = g.solve(g.assemble_direct(), g.load(10.0))
        self.assertGreater(float(w.max()) / max(float(wr.max()), 1e-12), 4.0,
                           "the wrong assembly is not sufficiently wrong")

    def test_net_converges_to_reference(self):
        ref = fd_reference(129, p=10.0, tau=100.0)
        if ref is None:
            self.skipTest("scipy unavailable: the 2D reference channel is INCONCLUSIVE, "
                          "not failing - matches the contract's declared degradation")
        errs = []
        for n in (9, 17):
            g = Net(n)
            w = g.solve(g.assemble_direct(), g.load(10.0))
            se = cnt = 0
            for u in g.interior:
                x, y = g.coords[u]
                d = w[u] - sample_reference(ref, x, y)
                se += d * d
                cnt += 1
            errs.append(math.sqrt(se / cnt))
        p = math.log2(errs[0] / errs[1])
        self.assertGreaterEqual(p, 1.6, f"2D order {p}")

    def test_unloaded_net_stays_flat(self):
        g = Net(9)
        w = g.solve(g.assemble_direct(), g.load(0.0))
        self.assertEqual(float(abs(w).max()), 0.0)

    def test_tension_only_agrees_with_linearised(self):
        g = Net(9)
        f = g.load(10.0)
        w_full = g.solve_full_tension_only(f)
        w_lin = g.solve(g.assemble_direct(), f)
        self.assertLessEqual(float(abs(w_full - w_lin).max()), 1e-9)
        self.assertTrue(all(g.bar_tension(b) > 0 for b in g.bars))

    def test_drop20_drops_about_a_fifth_of_interior_bars(self):
        sys.path.insert(0, str(ROOT / "experiments" / "E02"))
        import run_e02                                  # noqa: E402
        g_full = Net(17)
        g = run_e02.make_net("net_2d|drop20", 17, 20261225)
        interior_full = sum(1 for b in g_full.bars
                             if 0 < min(g_full.coords[b[0]][0], g_full.coords[b[1]][0])
                             and max(g_full.coords[b[0]][0], g_full.coords[b[1]][0]) < 1.0
                             and 0 < min(g_full.coords[b[0]][1], g_full.coords[b[1]][1])
                             and max(g_full.coords[b[0]][1], g_full.coords[b[1]][1]) < 1.0)
        dropped = len(g_full.bars) - len(g.bars)
        self.assertAlmostEqual(dropped / interior_full, 0.2, delta=0.05)

    def test_rewire_preserves_degree_sequence(self):
        sys.path.insert(0, str(ROOT / "experiments" / "E02"))
        import run_e02                                  # noqa: E402
        from collections import Counter
        g0 = Net(17)
        g = run_e02.make_net("net_2d|rewire", 17, 20261225)
        self.assertEqual(Counter([u for b in g0.bars for u in b]),
                          Counter([u for b in g.bars for u in b]))
        self.assertNotEqual(set(g0.bars), set(g.bars))


class TestContract(unittest.TestCase):
    def test_e02_contract_valid_and_frozen(self):
        sys.path.insert(0, str(ROOT / "experiments" / "E02"))
        import run_e02                                  # noqa: E402
        c = run_e02.make_contract()
        self.assertEqual(c.validate(), [])
        self.assertTrue(c.prereg_matches_disk())
        self.assertEqual(c.data["evidence_design"]["evidence_level"], "E4_local_numeric")


if __name__ == "__main__":
    unittest.main(verbosity=2)
