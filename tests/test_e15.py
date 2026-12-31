"""E15: the four frozen claims, the coverage rule, and the discriminant's two sides.

Written as unittest, not pytest, because CI runs `python -m unittest discover -s tests`
in a job that installs only the runtime extras (no pytest). The pytest-style version of
this file imported pytest at module scope, so on CI the module failed to import and the
whole sanity job went red -- and, worse, the E15 assertions had never run in CI at all.
`tests/test_tests_are_unittest_runnable.py` now refuses that shape outright.
"""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E15"))

import run_e15 as E  # noqa: E402

LEDGER = ROOT / "evidence" / "ledgers" / "E15_summary.json"

_RES = None


def setUpModule():
    """Run E15 once for the whole module (the pytest fixture's scope, kept)."""
    global _RES
    _RES = E.run()


def _res():
    if _RES is None:                                    # direct single-test invocation
        setUpModule()
    return _RES


class E15Claims(unittest.TestCase):

    def test_every_claim_passes(self):
        res = _res()
        self.assertEqual(res["state"], "PASS")
        self.assertTrue(all(v["pass"] for v in res["verdict"].values()), res["verdict"])

    def test_controls_are_green(self):
        res = _res()
        self.assertTrue(res["controls_ok"], [c for c in res["controls"] if not c["ok"]])

    def test_sum_rule_is_separable_from_min_and_max(self):
        p = _res()["pred"]["slow"]
        self.assertGreaterEqual(p["sum_over_min"], E.SUM_VS_MIN)
        self.assertGreater(abs(p["b_M1"] - p["b_min"]) / p["b_M1"], 0.5)
        self.assertGreater(abs(p["b_M1"] - p["b_max"]) / p["b_M1"], 0.40)   # 45.6%, measured

    def test_h1_observed_sits_on_the_sum_rule(self):
        v = _res()["verdict"]["H1"]
        self.assertLessEqual(v["err_sum"], E.REL_TAIL)
        self.assertGreater(v["err_min"], 1.0)       # the min rule is off by more than 100%

    def test_h2_reads_the_slaved_parent_not_its_own_coefficient(self):
        v = _res()["verdict"]["H2"]
        self.assertLessEqual(v["err_slave"], E.REL_TAIL)
        self.assertGreaterEqual(v["err_own"], E.FAR)

    def test_loop_breaks_the_forward_sweep(self):
        self.assertGreaterEqual(_res()["verdict"]["H3"]["worst_sweep_gap"], E.SWEEP_TEETH)

    def test_loop_collapses_the_tail_to_one_root(self):
        v = _res()["verdict"]["H4"]
        self.assertLessEqual(v["spread"], E.SPREAD_LOCAL)
        self.assertGreaterEqual(v["null_spread"], E.SPREAD_NULL)
        self.assertLessEqual(max(v["err_root"]), E.REL_TAIL)

    def test_coverage_rule_was_met_in_every_cell(self):
        for cid, c in _res()["cells"].items():
            self.assertTrue(c["coverage_ok"], (cid, c["coverage_worst"]))
            self.assertLessEqual(c["coverage_worst"], E.COVER)


class E15Prediction(unittest.TestCase):

    def test_predictions_do_not_touch_the_model(self):
        """predict() must be analytic: it is the only thing frozen in the PREREG."""
        p = E.predict()
        self.assertGreater(p["slow"]["b_M1"], p["slow"]["b_min"])
        self.assertGreater(p["loop"]["root"], 0.0)
        self.assertGreaterEqual(max(p["loop"]["dev_sweep"].values()), E.SWEEP_TEETH)

    def test_run_is_deterministic(self):
        a = E.run()
        b = E.run()
        self.assertEqual(json.dumps(a["verdict"], sort_keys=True),
                         json.dumps(b["verdict"], sort_keys=True))

    def test_ledger_matches_a_fresh_run(self):
        if not LEDGER.exists():
            self.skipTest("no ledger yet")
        res = _res()
        led = json.loads(LEDGER.read_text("utf-8"))
        self.assertEqual(led["state"], res["state"])
        self.assertEqual(led["controls_ok"], res["controls_ok"])
        for k, v in res["verdict"].items():
            self.assertEqual(led["verdict"][k]["pass"], v["pass"])


if __name__ == "__main__":
    unittest.main()
