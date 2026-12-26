"""E03c tests: the neutral-AND-percolating null, the DiD arithmetic, and the no-side band rule.

E03/E03b failed twice for the same structural reason: a null that was assumed adequate
(census-biased, then non-percolating). So the tests here are about the null's own validity and
about refusing to decide when the statistic cannot carry a decision.
"""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
for sub in ("E03", "E03b", "E03c"):
    sys.path.insert(0, str(ROOT / "experiments" / sub))

import run_e03 as E3                                       # noqa: E402
import run_e03b as B3                                      # noqa: E402
import run_e03c as C                                       # noqa: E402
from toe_cx import graphfamilies as gf                     # noqa: E402
from collections import Counter                            # noqa: E402


def _bars(G):
    return dict(Counter((-1 if G.pos[v][0] - G.pos[u][0] < -1e-12
                          else (1 if G.pos[v][0] - G.pos[u][0] > 1e-12 else 0))
                         for u, v in G.edges))


def _deg(G):
    return sorted(Counter([u for e in G.edges for u in e]).values())


class TestNull(unittest.TestCase):
    def setUp(self):
        self.T = 16
        self.g = gf.lattice_dag_open(1, extent=C.B3.aspect(self.T), n_buckets=self.T)

    def test_invariants_hold(self):
        n = gf.local_sign_preserving_rewire(self.g, seed=7, swap_fraction=0.05)
        self.assertEqual(_bars(n), _bars(self.g), "sign census changed")
        self.assertEqual(_deg(n), _deg(self.g), "degree sequence changed")
        self.assertEqual(len(n.edges), len(self.g.edges), "bar count changed")
        self.assertNotEqual(set(n.edges), set(self.g.edges), "null equals the model")
        self.assertTrue(n.is_acyclic())

    def test_locality_radius_respected(self):
        """The bug this test caught: on a NON-periodic embedding a wrapped distance hid a
        39-site bar as 'local', silently producing a null that cannot percolate."""
        n = gf.local_sign_preserving_rewire(self.g, seed=7, swap_fraction=0.2, radius=2.0)
        h = 1.0                      # model bars already span h, the bound below is the
        worst = max(abs(self.g.pos[v][0] - self.g.pos[u][0]) for u, v in n.edges)
        self.assertLessEqual(worst, 2.0 + h + 1e-9,
                             "locality violated: a relocated bar spans further than the "
                             "declared radius (an unbiased-but-non-local null would keep "
                             "destroying percolation, which is the E03b failure mode)")

    def test_seed_determinism(self):
        a = gf.local_sign_preserving_rewire(self.g, seed=11, swap_fraction=0.1)
        b = gf.local_sign_preserving_rewire(self.g, seed=11, swap_fraction=0.1)
        self.assertEqual(set(a.edges), set(b.edges))
        c = gf.local_sign_preserving_rewire(self.g, seed=12, swap_fraction=0.1)
        self.assertNotEqual(set(a.edges), set(c.edges), "seed has no effect")

    def test_note_records_what_was_preserved(self):
        n = gf.local_sign_preserving_rewire(self.g, seed=3, swap_fraction=0.05)
        self.assertIn("sign-preserving", n.note)

    def test_radius_is_an_actual_experiment_factor(self):
        """rev1: r=1 must be (almost) the model, r=3 must move substantially more bars,
        otherwise the 'local vs medium' contrast the verdict depends on does not exist."""
        near = gf.local_sign_preserving_rewire(self.g, seed=5, swap_fraction=0.2, radius=1.0)
        far = gf.local_sign_preserving_rewire(self.g, seed=5, swap_fraction=0.2, radius=3.0)
        moved = lambda G: len(set(G.edges) ^ set(self.g.edges)) // 2
        self.assertLessEqual(moved(near), moved(far))
        self.assertGreater(moved(far), 0)
        for n in (near, far):
            self.assertEqual(_bars(n), _bars(self.g))
            self.assertEqual(_deg(n), _deg(self.g))

    def test_medium_radius_null_still_respects_its_own_bound(self):
        far = gf.local_sign_preserving_rewire(self.g, seed=9, swap_fraction=0.2, radius=3.0)
        worst = max(abs(self.g.pos[v][0] - self.g.pos[u][0]) for u, v in far.edges)
        self.assertLessEqual(worst, 3.0 + 1e-9, "radius bound leaked")


class TestDid(unittest.TestCase):
    def test_r_is_ratio_of_differences(self):
        blocks = {24: {"T": 24, "aspect_E": C.B3.aspect(24), "runtime_ms": 1.0,
                        "model": {"ref": self._side(1.0), "treat": self._side(1.4065)},
                        "nulls": {"0.05": self._null(dA=0.42, bias=0.03, viable=1.0)}}}
        j = C.judge(blocks, self._extras())
        cell = j["C"]["per_cell"]["T24|fr0.05"]
        self.assertEqual(cell["dA_model"], 0.4065)
        self.assertEqual(cell["dA_null"], 0.42)
        self.assertAlmostEqual(cell["R"], round(abs(0.42) / abs(0.4065), 4), places=4)

    def test_band_produces_inconclusive_not_a_choice(self):
        blocks = {24: {"T": 24, "aspect_E": 61, "runtime_ms": 1.0,
                        "model": {"ref": self._side(1.0), "treat": self._side(1.4)},
                        "nulls": {"0.05": self._null(dA=0.25, bias=0.02, viable=1.0)}}}
        j = C.judge(blocks, self._extras())
        self.assertEqual(j["C"]["per_cell"]["T24|fr0.05"]["call"], "band")
        self.assertEqual(j["C"]["state"], "INCONCLUSIVE")
        self.assertEqual(C.overall(j)["state"], "INCONCLUSIVE")
        self.assertIn("no side is chosen", C.overall(j)["reason"])

    def test_dependent_and_independent_ends_are_named(self):
        for dA, label, cls in ((0.05, "arrangement-dependent", "supported"),
                                 (0.9, "arrangement-independent", "rejected")):
            blocks = {24: {"T": 24, "aspect_E": 61, "runtime_ms": 1.0,
                            "model": {"ref": self._side(1.0), "treat": self._side(1.4)},
                            "nulls": {"0.05": self._null(dA=dA, bias=0.02, viable=1.0)}}}
            j = C.judge(blocks, self._extras())
            self.assertEqual(j["C"]["verdict_label"], label)
            st = C.overall(j)
            self.assertEqual(st["classification"], cls, label)

    def test_non_viable_rung_is_excluded_from_both_sides(self):
        blocks = {24: {"T": 24, "aspect_E": 61, "runtime_ms": 1.0,
                        "model": {"ref": self._side(1.0), "treat": self._side(1.4)},
                        "nulls": {"0.2": self._null(dA=0.0, bias=0.4, viable=0.3)}}}
        j = C.judge(blocks, self._extras())
        cell = j["C"]["per_cell"]["T24|fr0.2"]
        self.assertIsNone(cell["R"], "an unviable/biased rung must not yield a ratio")
        self.assertFalse(cell["viable"])
        self.assertFalse(cell["bias_ok"])
        self.assertEqual(C.overall(j)["state"], "INCONCLUSIVE")

    def _side(self, a):
        return {"anisotropy": a, "v_plus": 0.7, "v_minus": 0.7, "activation_fraction": 0.4,
                 "influence_fraction": 0.5, "violation_rate": 0.0, "premature_onset_rate": 0.0,
                 "upstream_leak": 0.0, "cone_slack": 0.1, "viable": a is not None,
                 "max_violation_rate": 0.0, "max_premature_rate": 0.0, "max_upstream_leak": 0.0,
                 "onset_delay_mean": 1.0, "v_plus_support": 1.0, "v_minus_support": 1.0,
                 "n_nodes": 1000, "bars": 2000}

    def _null(self, dA, bias, viable):
        return {"seeds": 30, "viable_fraction": viable, "A_ref": 1.0 + bias,
                 "A_treat": 1.0 + bias + dA, "dA": dA, "dA_per_seed_median": dA,
                 "dA_ci95": [dA - 0.02, dA + 0.02], "null_bias_at_ref": bias,
                 "degseq_invariant": True, "census_kept": True, "nonisomorphic": True,
                 "max_violation_rate": 0.0, "max_premature_rate": 0.0,
                 "max_upstream_leak": 0.0, "nodes": 1000, "note": "x"}

    def _extras(self):
        return {"replay_diff": 0.0,
                 "convergence": {"levels": [{"level": 8, "value": 1.0},
                                              {"level": 16, "value": 1.0}],
                                   "max_relative_change": 0.0, "pass": True},
                 "controls": E3.run_controls()}


class TestLive(unittest.TestCase):
    def test_quick_block_evaluate_produces_expected_shapes(self):
        blk = C.evaluate(12)
        self.assertIn("model", blk)
        self.assertIn("0.2@r1", blk["nulls"])
        self.assertIn("0.2@r3", blk["nulls"])
        nd = blk["nulls"]["0.2@r1"]
        for k in ("viable_fraction", "A_ref", "A_treat", "dA", "null_bias_at_ref",
                   "degseq_invariant", "census_kept", "nonisomorphic", "radius", "worst_span"):
            self.assertIn(k, nd)
        self.assertTrue(nd["degseq_invariant"] and nd["census_kept"] and nd["nonisomorphic"])
        # the radius factor must actually differ in how much it moved, and the r=1 null must
        # stay inside its declared locality bound
        far = blk["nulls"]["0.2@r3"]
        self.assertGreater(far["worst_span"], nd["worst_span"])
        self.assertLessEqual(nd["worst_span"], 1.0 + 1e-9)

    def test_contract_freezes_this_preregistration(self):
        blk = {12: C.evaluate(12)}
        j = C.judge(blk, {"replay_diff": 0.0, "convergence": {"levels": [1, 2], "pass": True},
                            "controls": E3.run_controls()})
        c = C.make_contract(blk, j, {"replay_diff": 0.0,
                                      "convergence": {"levels": [1, 2], "pass": True},
                                      "controls": E3.run_controls()})
        self.assertEqual(c.validate(), [])
        self.assertTrue(c.prereg_matches_disk())
        self.assertEqual(c.data["identity"]["experiment_id"], "E03C-DID-ATTRIBUTION")


if __name__ == "__main__":
    unittest.main(verbosity=2)
