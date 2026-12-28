"""The E09 input probe must be observationally inert.

Shared-layer edits have broken things before in this repo's history (that's why check_no_drift.py
exists), and `check_no_drift` only inspects two E01 cells. This test is the direct claim: passing
`track_inputs` changes what is recorded in `state.tracked_inputs` and NOTHING else - same x vector,
same onset/act clocks, same observables, bitwise.
"""

import pathlib
import random
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03d"))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402

T, M = 12, 16


def run(track, linear=False):
    g = E3D.build(T, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T + 2)
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=M,
             rho=E3D.RHO_TREAT, rho_axis=0.0, variant="reference", t_end=T + 2,
             front_window=[0.45 * (T + 2), 0.9 * (T + 2)], front_steps=24,
             cone_slack_tol=2.0 / M, anisotropy=True, measure_axes=[0, 1],
             source=(src if src >= 0 else None), linear=linear)
    if track:
        # a handful of nodes on the axis line through the source - the E09 sample
        line = sorted((v for v in range(g.n)
                        if g.pos[v][1] == g.pos[src][1] and abs(g.pos[v][0] - g.pos[src][0]) <= 6),
                       key=lambda v: abs(v - src))[:14]
        p["track_inputs"] = line
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(T + 2):
        st = mod.step(st, 1.0)
    return mod, st, g, src


class TestProbeInertness(unittest.TestCase):
    def test_state_is_bitwise_identical_with_and_without_the_probe(self):
        _, a, g, src = run(track=False)
        _, b, _, _ = run(track=True)
        self.assertEqual(a.x, b.x)
        self.assertEqual(a.onset, b.onset)
        self.assertEqual(a.act, b.act)
        self.assertEqual(a.t, b.t)
        self.assertEqual(a.hist[-1], b.hist[-1])
        self.assertEqual(getattr(a, "tracked_inputs", {}), {},
                         "probe wrote data although it was not requested")
        self.assertTrue(getattr(b, "tracked_inputs", {}),
                        "probe produced nothing although it was requested")

    def test_recorded_inputs_are_within_the_model_range(self):
        # a = w * sum(f x_lag) with f in {1, rho} and 9 in-neighbours -> bounded above by w*9,
        # and positive for any node that actually got driven
        _, st, g, src = run(track=True)
        for v, series in st.tracked_inputs.items():
            self.assertTrue(series)
            self.assertGreaterEqual(min(series), 0.0)
            # a = w * sum(f x_lag) with 9 in-neighbours, |x| <= 1, f <= 1
            self.assertLessEqual(max(series), E3D.PARAMS["coupling_w"] * 9 + 1e-9)

    def test_probe_matches_the_linear_case_without_becoming_it(self):
        """The hook must not change the dynamics under either rate law: E05 ran with linear=True
        and produced the committed numbers, and E09 relies on both switches at once."""
        _, x1, _, _ = run(track=False, linear=True)
        _, x2, _, _ = run(track=True, linear=True)
        self.assertEqual(x1.x, x2.x)
        self.assertEqual(x1.onset, x2.onset)
        self.assertTrue(x2.tracked_inputs)

    def test_drive_decays_along_the_suppressed_axis(self):
        """Sanity on the measured quantity itself: the min incoming drive tracked per node should
        decay with distance (the front is not a flat field). A vacuous test would be
        `self.assertGreater(a, b if x else nan)`, so the assertion below must actually fire."""
        _, st, g, src = run(track=True)
        prof = {}
        for v, series in st.tracked_inputs.items():
            d = int(round(g.pos[v][0] - g.pos[src][0]))
            if d >= 1 and g.pos[v][1] == g.pos[src][1]:
                prof[d] = max(prof.get(d, 0.0), max(series))
        self.assertGreaterEqual(len(prof), 3, f"profile too sparse to test: {prof}")
        ordered = [prof[d] for d in sorted(prof)]
        self.assertTrue(all(x >= y - 1e-12 for x, y in zip(ordered, ordered[1:])),
                         f"peak drive does not decay with distance: {prof}")

    def test_series_length_matches_substep_count(self):
        """One sample per substep is the contract E09 integrates against; a silently shorter
        series would integrate the wrong clock and still produce a plausible number."""
        _, st, g, _ = run(track=True)
        expected = (T + 2) * M
        for v, series in st.tracked_inputs.items():
            self.assertEqual(len(series), expected,
                              f"node {v}: {len(series)} samples, expected {expected}")
            self.assertTrue(all(s >= 0.0 for s in series))


if __name__ == "__main__":
    unittest.main()
