"""Benchmark fixtures with analytically known answers (benchmarks/ds_known_graphs.json).

If these fail, every d_s / d_B number produced by E01 is void - the estimator is wrong,
not the conjecture.
"""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import observables as ob            # noqa: E402

SPEC = json.loads((ROOT / "benchmarks" / "ds_known_graphs.json").read_text("utf-8"))


def build(spec: dict):
    kind = spec["kind"]
    if kind == "cycle":
        n = spec["n"]
        return [sorted({(i - 1) % n, (i + 1) % n}) for i in range(n)]
    if kind == "torus":
        L = spec["linear"]
        adj = []
        for i in range(L):
            for j in range(L):
                adj.append(sorted({((i + di) % L) * L + ((j + dj) % L)
                                   for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1))}))
        return adj
    if kind == "hypercube":
        d = spec["dim"]
        n = 1 << d
        return [sorted(i ^ (1 << b) for b in range(d)) for i in range(n)]
    if kind == "star":
        n = spec["n"]
        return [list(range(1, n))] + [[0] for _ in range(n - 1)]
    if kind == "binary_tree":
        lev = spec["levels"]
        n = (1 << lev) - 1
        adj = [[] for _ in range(n)]
        for i in range(n):
            for c in (2 * i + 1, 2 * i + 2):
                if c < n:
                    adj[i].append(c)
                    adj[c].append(i)
        return [sorted(a) for a in adj]
    if kind == "with_isolated":
        n = spec["n"]
        adj = [[(i + 1) % n, (i - 1) % n] for i in range(n - 1)]
        adj.append([])
        return [sorted(a) for a in adj]
    raise KeyError(kind)


def sources(adj, k=4):
    n = len(adj)
    return [0] + [i for i in range(1, n) if adj[i]][: k - 1]


class TestSpectralFixtures(unittest.TestCase):
    def test_known_graphs(self):
        ts = list(range(1, 33))
        for case in SPEC["cases"]:
            adj = build(case["graph"])
            src = sources(adj)
            lo, hi = case["window"]
            pe = ob.return_prob_from_eigs(adj, ts, src)
            pw = ob.return_prob_walk_stdlib(adj, ts, src)
            self.assertTrue(pe and pw, case["id"])
            d1 = ob.spectral_dimension(ts, pe, (lo, hi))
            d2 = ob.spectral_dimension(ts, pw, (lo, hi))
            self.assertIsNotNone(d1, case["id"])
            self.assertIsNotNone(d2, case["id"])
            want = case["expected"]["d_s"]
            self.assertTrue(want[0] <= d1 <= want[1], f'{case["id"]}: d_s={d1:.3f} not in {want}')
            self.assertLess(abs(d1 - d2), case["cross_agreement_tol"],
                            f'{case["id"]}: eigen {d1} vs walk {d2}')


class TestBallGrowthFixtures(unittest.TestCase):
    def test_ball_growth(self):
        for case in SPEC["ball_growth_cases"]:
            adj = build(case["graph"])
            lo, hi = case["window"]
            got = ob.ball_growth_dim(adj, sources(adj, 3), (lo, hi))
            want = case["expected"]["d_B"]
            self.assertIsNotNone(got, case["id"])
            self.assertTrue(want[0] <= got <= want[1], f'{case["id"]}: d_B={got:.3f} not in {want}')


class TestDegenerateHandling(unittest.TestCase):
    def test_isolated_node_is_not_silently_numeric(self):
        adj = build({"kind": "with_isolated", "n": 6})
        self.assertIsNone(ob.normalized_laplacian_eigs(adj))
        self.assertEqual(ob.return_prob_walk_stdlib(adj, [1, 2, 3], [5]), [])

    def test_window_out_of_support_returns_none(self):
        adj = build({"kind": "torus", "linear": 6})
        self.assertIsNone(ob.spectral_dimension([1, 2], [0.5, 0.4], (50, 60)))

    def test_short_series_returns_none(self):
        self.assertIsNone(ob.spectral_dimension(list(range(1, 5)), [0.5, 0.4, 0.3, 0.2], (3, 4)))


class TestFixtureHygiene(unittest.TestCase):
    def test_ranges_are_not_copied_from_our_own_output(self):
        """Analytic guards: the hypercube case must stay loose (anomalous dimension) and the
        star case must allow a non-integer value. Tightening these to match code output would
        turn the fixture into self-confirmation."""
        by = {c["id"]: c for c in SPEC["cases"]}
        self.assertGreater(by["hypercube_4"]["expected"]["d_s"][1]
                            - by["hypercube_4"]["expected"]["d_s"][0], 0.5)
        self.assertLess(by["star_64"]["expected"]["d_s"][0], 0.0)

    def test_every_case_declares_a_reason(self):
        for coll in ("cases", "ball_growth_cases", "negative_cases"):
            for c in SPEC.get(coll, []):
                self.assertIn("reason", c["expected"], c["id"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
