"""E09f tests.

The point of this file is a hole the existing equivalence gate did not cover: E09e's check ran the
m=128 lattice start-to-finish inside one call, so it proved "the layer loop equals run_tracked" but
never once *resumed* from a checkpoint. The first resumed shard then died immediately - step() needs
self.p/self._src/self._ddist, which only initialize() sets. These tests force the resume to execute.
"""

import json
import pathlib
import pickle
import random
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d",
                           "E09e", "E09f")):
    sys.path.insert(0, str(_p))

import toe_cx.causal_model as CM
import run_e03 as E3
import run_e03d as E3D
import run_e09 as E09


import importlib.util as _ilu

_spec = _ilu.spec_from_file_location("run_e09f", ROOT / "experiments" / "E09f" / "run_e09f.py")
F = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(F)


def _params(g, src, m, ids):
    return dict(E3.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
                rho=E09.RHO, rho_axis=0.0, variant="reference", t_end=5, front_window=[0.3 * 5, 1.2 * 5],
                front_steps=24, cone_slack_tol=2.0 / m, anisotropy=True, measure_axes=[0, 1],
                source=src, linear=False, track_inputs=ids)


class TestResumeIsExact(unittest.TestCase):
    """Restarting mid-simulation must be indistinguishable from never stopping."""

    def setUp(self):
        self.g = E3D.build(3, seed=E3.SEED_BASE)
        self.src, _ = E3D.choose_source(self.g, 5)
        self.ids = list(range(4))
        self.p = _params(self.g, self.src, 32, self.ids)

    def _step_n(self, mod, st, n):
        for _ in range(n):
            st = mod.step(st, 1.0)
        return st

    def test_unpickled_state_continues_bit_identically(self):
        m1 = CM.LocalCausalDAG(self.g)
        a = m1.initialize(self.p, None, random.Random(E3.SEED_BASE))
        a = self._step_n(m1, a, 5)            # straight through

        m2 = CM.LocalCausalDAG(self.g)
        b = m2.initialize(self.p, None, random.Random(E3.SEED_BASE))
        b = self._step_n(m2, b, 2)
        blob = pickle.dumps(b)

        m3 = CM.LocalCausalDAG(self.g)
        c = pickle.loads(blob)
        m3.initialize(self.p, None, random.Random(E3.SEED_BASE))   # the resume fix
        c = self._step_n(m3, c, 3)

        for f in ("onset", "act"):
            self.assertEqual(getattr(a, f), getattr(c, f), f"{f} differs across the resume boundary")
        self.assertEqual([round(float(v), 12) for v in a.tracked_inputs[self.ids[0]]],
                         [round(float(v), 12) for v in c.tracked_inputs[self.ids[0]]],
                         "tracked drive series differs after resume")
        self.assertNotEqual(getattr(b, "t"), getattr(a, "t"), "fixture is degenerate")

    def test_a_resumed_step_without_reinitialize_is_the_known_failure(self):
        """Documents the bug instead of hiding it: the raw restored state cannot be stepped."""
        mod = CM.LocalCausalDAG(self.g)
        st = self._step_n(mod, mod.initialize(self.p, None, random.Random(E3.SEED_BASE)), 1)
        fresh = CM.LocalCausalDAG(self.g)
        with self.assertRaises(KeyError):
            fresh.step(pickle.loads(pickle.dumps(st)), 1.0)


class TestFrozenBars(unittest.TestCase):
    def test_bars_inherit_e09d_and_are_not_renamed_tuning(self):
        import run_e09d as D
        self.assertEqual(F.DECIDE, D.DECIDE)
        self.assertEqual(F.HALF, D.HALF)
        self.assertEqual(F.CONSISTENCY, 1e-6)

    def test_calibration_band_straddles_the_linear_guess_and_is_falsifiable(self):
        self.assertLess(F.CALIB_LO, 1.184103 / 2)
        self.assertLess(1.184103 / 2, F.CALIB_HI)
        self.assertLess(F.CALIB_HI - F.CALIB_LO, 0.5,
                        "a band that cannot be missed is not a prediction")

    def test_drift_budget_is_half_of_e09es_on_the_halving_argument(self):
        import run_e09e as E
        self.assertAlmostEqual(F.DRIFT_BUDGET, round(E.DRIFT_MAX / 2.0, 6), places=6)

    def test_protocol_refuses_to_judge_L(self):
        src = (ROOT / "experiments" / "E09f" / "run_e09f.py").read_text("utf-8")
        self.assertIn('"about_L": "not judged by this protocol (PREREG 3.4)"', src)


@unittest.skipUnless((ROOT / "data" / "derived" / "E09f_raw.json").exists(),
                     "E09f runs not finished")
class TestCalibrationResult(unittest.TestCase):
    def test_the_two_ladder_rungs_are_the_only_thing_that_changed(self):
        d = json.loads((ROOT / "evidence" / "ledgers" / "E09f_summary.json").read_text("utf-8"))
        self.assertEqual(d["params"]["m_run"], 512)
        self.assertEqual(d["params"]["m_frozen"], 256)
        self.assertLessEqual(max(d["consistency_vs_e09b_ledger"].values()), 1e-6)
        # the calibration claim itself, whichever way it falls
        df = d["fine_m512"]["delta_f"]
        self.assertIn(d["overall"]["classification"], ("supported", "rejected", "inconclusive"))
        if d["in_band"]:
            self.assertGreaterEqual(df, d["calibration_band"][0])
            self.assertLessEqual(df, d["calibration_band"][1])
        self.assertEqual(d["about_L"], "not judged by this protocol (PREREG 3.4)")
        if not d["guards"]["power_at_512"]:
            # the point of PREREG 3.4: whenever the power bar is unmet, the reason text must carry the
            # refusal rather than quietly leaning on the point estimate f ~ -0.006
            self.assertIn("NOT judged", d["overall"]["reason"])
            self.assertGreater(d["fine_m512"]["delta_f"], F.DECIDE,
                               "the refusal must be because the power bar is genuinely unmet, not "
                               "because of a stray constant")


if __name__ == "__main__":
    unittest.main()
