"""Physics tests: graph families, causal cone, dimensions, baseline agreement.

These are the correctness anchors of E01. If any of them fails the experiment must be
quarantined rather than reported, because the estimators - not the conjecture - would then
be in question.
"""

import math
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import graphfamilies as gf            # noqa: E402
from toe_cx import observables as ob              # noqa: E402
from toe_cx.causal_model import LocalCausalDAG    # noqa: E402
from baselines.ballistic import cone_violations   # noqa: E402

P = {"lambda_leak": 0.05, "coupling_w": 0.9, "theta": 0.5, "epsilon_onset": 1e-6,
     "perturbation": 1.0, "gain_depth_cap": 4}


def cascade(family, n, seed=5, m=16, **over):
    if "|" in family:
        g = gf.with_transform(*family.split("|", 1)[::1][:1], n, seed, family.split("|")[1]) \
            if False else gf.with_transform(family.split("|")[0], n, seed, family.split("|")[1])
    else:
        g = gf.build(family, n, seed)
    mod = LocalCausalDAG(g)
    p = dict(P, family=family, n=n, seed=seed, m_substeps=m, t_end=max(12, g.n_buckets() + 2),
             front_window=[0.25 * 14, 0.9 * 14], front_steps=24, cone_slack_tol=2.0 / m)
    p.update(over)
    p["t_end"] = max(12, g.n_buckets() + 2)
    p["front_window"] = [0.25 * p["t_end"], 0.9 * p["t_end"]]
    st = mod.initialize(p, None, random.Random(1))
    for _ in range(p["t_end"]):
        st = mod.step(st, 1.0)
    return mod, st, mod.observables(st), g


class TestGraphFamilies(unittest.TestCase):
    def test_all_families_are_finite_dags(self):
        for fam in sorted(gf.FAMILIES):
            for n in (64, 256):
                g = gf.build(fam, n, 3)
                self.assertTrue(g.is_acyclic(), f"{fam} not acyclic")
                for u, v in g.edges:
                    self.assertGreater(g.rank[v], g.rank[u])
                    self.assertGreaterEqual(g.layers[v], g.layers[u])

    def test_determinism_per_seed(self):
        for fam in sorted(gf.FAMILIES):
            a = gf.build(fam, 128, 42).summary()
            b = gf.build(fam, 128, 42).summary()
            self.assertEqual(a, b, fam)

    def test_degree_preserving_rewire_keeps_degree_sequences(self):
        g = gf.build("sprinkling_d1", 256, 11)
        d = gf.degree_preserving_rewire(g, seed=11)
        self.assertEqual(sorted(len(x) for x in g.inn), sorted(len(x) for x in d.inn))
        self.assertEqual(sorted(len(x) for x in g.out), sorted(len(x) for x in d.out))
        self.assertEqual(len(g.edges), len(d.edges))
        self.assertTrue(d.is_acyclic())
        self.assertNotEqual(set(g.edges), set(d.edges), "rewire did not move anything")

    def test_nulls_are_extremes(self):
        g = gf.build("sprinkling_d1", 128, 7)
        self.assertEqual(len(gf.empty_graph(g).edges), 0)
        s = gf.shuffled_links(g, seed=7)
        self.assertLessEqual(abs(len(s.edges) - len(g.edges)), len(g.edges))

    def test_bucket_resolution_formula(self):
        for fam, dim in (("lattice_dag_d1", 1), ("lattice_dag_d2", 2), ("sprinkling_d1", 1)):
            g = gf.build(fam, 256, 2)
            self.assertEqual(g.n_buckets(), gf.bucket_count(256, dim), fam)


class TestCausalCone(unittest.TestCase):
    def test_support_stays_inside_forward_reach(self):
        for fam in ("lattice_dag_d1", "lattice_dag_d2", "sprinkling_d1", "sprinkling_d2",
                    "random_layered"):
            _, _, o, _ = cascade(fam, 256)
            self.assertEqual(o["violation_rate"], 0.0, f"{fam}: influence left the cone")
            self.assertEqual(o["premature_onset_rate"], 0.0, f"{fam}: arrived faster than one edge per DELTA")
            self.assertLessEqual(o["cone_violation_depth"], 0.0 + 1e-9)

    def test_negative_control_breaks_the_cone(self):
        _, _, o, _ = cascade("lattice_dag_d1", 128, variant="inplace_broken")
        self.assertGreater(o["premature_onset_rate"], 0.0,
                           "cone test is idle - a checker that never fires is a tool_wrong")

    def test_state_stays_bounded(self):
        mod, st, o, _ = cascade("sprinkling_d2", 256)
        self.assertTrue(all(0.0 <= v <= 1.0 for v in st.x.values()))
        self.assertLessEqual(o["peak_inventory"], float(mod.graph.n) + 1e-9)

    def test_no_drive_no_propagation(self):
        """Zero control with an empty graph: an estimator that reports propagation here is invalid."""
        _, _, o, _ = cascade("sprinkling_d1|empty", 128)
        self.assertLessEqual(o["influence_fraction"], 0.02)

    def test_front_is_monotone(self):
        for fam in ("lattice_dag_d1", "sprinkling_d1", "random_layered"):
            _, _, o, _ = cascade(fam, 128)
            self.assertEqual(o["front_monotonic"], 1.0, fam)

    def test_speed_respects_analytic_cone(self):
        for fam in ("lattice_dag_d1", "lattice_dag_d2", "sprinkling_d1", "sprinkling_d2",
                    "random_layered"):
            _, _, o, _ = cascade(fam, 256)
            if o["v_eff"] is not None:
                self.assertLessEqual(o["v_eff"], 1.0 + 1e-9, f"{fam} exceeded the light cone")

    def test_agreement_with_analytic_baseline_counts(self):
        mod, st, o, g = cascade("lattice_dag_d1", 128)
        base = cone_violations(st.onset, g.directed_dist(mod._src), g.reach(mod._src),
                              mod._src, slack=2.0 / 16)
        self.assertEqual(base["violation_rate"], o["violation_rate"])
        self.assertEqual(base["cone_speed_bound"], 1.0)

    def test_refinement_converges_first_order(self):
        """The scheme must be demonstrably converging, on the transient statistic."""
        vals = [cascade("lattice_dag_d1", 256, m=m)[2]["onset_delay_mean"] for m in (8, 16, 32, 64)]
        rel = [abs(vals[i + 1] - vals[i]) / abs(vals[i + 1]) for i in range(len(vals) - 1)]
        self.assertTrue(all(rel[i + 1] < rel[i] for i in range(len(rel) - 1)), f"not decreasing: {rel}")
        self.assertLess(rel[-1], 0.05, f"finest pair too coarse: {rel}")
        x_inf = 2 * vals[-1] - vals[-2]
        self.assertLess(abs(x_inf - vals[-1]) / abs(x_inf), 0.03)
        self.assertLess(abs(vals[0] - x_inf), 0.5, "coarse level wildly off the extrapolated limit")

    def test_amplitude_statistic_is_step_size_independent_by_construction(self):
        """Documents WHY the convergence primary is a transient: the Euler fixed point
        x* = wS/(wS+lambda) does not depend on ds, so amplitude checks prove nothing."""
        a = cascade("lattice_dag_d1", 128, m=4)[2]["log_gain_slope"]
        b = cascade("lattice_dag_d1", 128, m=64)[2]["log_gain_slope"]
        self.assertLess(abs(a - b), 1e-3)


class TestDimensions(unittest.TestCase):
    def _ring(self, n):
        return [sorted([(i - 1) % n, (i + 1) % n]) for i in range(n)]

    def _torus(self, L):
        adj = []
        for i in range(L):
            for j in range(L):
                adj.append(sorted({((i + di) % L) * L + ((j + dj) % L)
                                   for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1))}))
        return adj

    def test_spectral_dimension_known_graphs(self):
        for name, adj, expect in (("ring", self._ring(40), 1.0),
                                   ("torus6", self._torus(6), 2.0),
                                   ("torus12", self._torus(12), 2.0)):
            ts = list(range(1, 25))
            srcs = [0, len(adj) // 3, (2 * len(adj)) // 3]
            de = ob.spectral_dimension(ts, ob.return_prob_from_eigs(adj, ts, srcs), (3, 15))
            self.assertAlmostEqual(de, expect, delta=0.25, msg=name)

    def test_two_implementations_agree(self):
        adj = self._torus(8)
        ts = list(range(1, 25))
        srcs = [0, 20, 44]
        pe = ob.return_prob_from_eigs(adj, ts, srcs)
        pw = ob.return_prob_walk_stdlib(adj, ts, srcs)
        self.assertTrue(pe and pw)
        self.assertLess(max(abs(a - b) for a, b in zip(pe, pw)), 1e-9)

    def test_isolated_nodes_are_not_silently_wrong(self):
        adj = [[1], [0], []]                      # node 2 is isolated
        self.assertIsNone(ob.normalized_laplacian_eigs(adj))
        self.assertEqual(ob.return_prob_walk_stdlib(adj, [1, 2], [2]), [])

    def test_ball_growth_dimension_torus(self):
        d = ob.ball_growth_dim(self._torus(16), [0, 60, 120], (2, 5))
        self.assertIsNotNone(d)
        self.assertLess(abs(d - 2.0), 0.4, f"d_B={d}")

    def test_block_graph_accounts_for_edges(self):
        adj = self._torus(4)
        blocks = [i // 4 for i in range(16)]           # merge rows
        cadj, loss = ob.block_graph(adj, blocks)
        self.assertEqual(loss["nodes_after"], 4.0)
        self.assertLessEqual(loss["edges_after"], loss["edges_before"])
        self.assertGreater(loss["intra_block_edges_absorbed"], 0)

    def test_bootstrap_ci_brackets_mean(self):
        vals = [1.0 + 0.01 * i for i in range(40)]
        ci = ob.bootstrap_ci(vals, nb=300)
        self.assertTrue(ci[0] < statistics_mean(vals) < ci[1])

    def test_window_outside_range_returns_none(self):
        self.assertIsNone(ob.spectral_dimension([1, 2], [0.5, 0.4], (50, 60)))


def statistics_mean(v):
    return sum(v) / len(v)


if __name__ == "__main__":
    unittest.main(verbosity=2)
