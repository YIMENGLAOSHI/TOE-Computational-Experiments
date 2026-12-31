"""E21: orientation from magnitudes - FAIL as frozen (the rule ranks, it cannot close a loop),
and the post-hoc order test that says what the frozen rule was trying to ask.

unittest only (CI runs `unittest discover` without pytest).
"""
from __future__ import annotations

import ast
import hashlib
import inspect
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E21 import run_e21  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class ItIsOnlyReanalysis(unittest.TestCase):

    def test_run_e21_never_integrates_anything(self):
        tree = ast.parse(inspect.getsource(run_e21))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        for banned in ("integrate", "kick", "run_to_steady"):
            self.assertNotIn(banned, names, "E21 must not integrate: %s" % banned)


class TheFrozenRuleFailsAndThatIsRecorded(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E21_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_t3_is_the_reason(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["T3"]["pass"])
        self.assertFalse(self.s["claims"]["T4"]["pass"])

    def test_the_two_claims_that_stood(self):
        self.assertEqual(self.s["claims"]["T1"]["share_asymmetric"], 1.0)
        self.assertEqual(self.s["claims"]["T1"]["pairs"], 225)
        self.assertGreaterEqual(self.s["claims"]["T2"]["share_forward"], 0.85)
        self.assertEqual(self.s["claims"]["T5"]["dag_with_direction_cycle"], 0)

    def test_prereg_sha_and_source_untouched(self):
        pre = ROOT / "experiments" / "E21" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        self.assertTrue(self.s["controls"]["C5_ok_runtime"]["ok"])
        src = LED / "E19_raw.json"
        self.assertEqual(self.s["source_sha256"], hashlib.sha256(src.read_bytes()).hexdigest())

    def test_every_pair_is_stored_so_the_numbers_can_be_recomputed(self):
        pairs = self.s["pairs"]
        self.assertEqual(len(pairs), 225)
        rec = 0
        for p in pairs:
            if p["log_ratio"] is None:
                continue
            import math
            self.assertAlmostEqual(p["log_ratio"], math.log(p["delta_uv"] / p["delta_vu"]), places=12)
            rec += 1
        self.assertEqual(rec, 225)


class TheOrderIsRecoverable(unittest.TestCase):
    """Post-hoc section of reports/E21_receipts.md; not a preregistered claim."""

    def setUp(self):
        self.p = json.loads((LED / "E21_posthoc.json").read_text("utf-8"))

    def test_it_is_marked_not_preregistered(self):
        self.assertFalse(self.p["preregistered"])

    def test_order_is_recovered_for_every_graph_up_to_k_three(self):
        self.assertEqual(self.p["per_k"]["2"]["graphs_all_sources_ok"], 15)
        self.assertEqual(self.p["per_k"]["3"]["graphs_all_sources_ok"], 15)
        self.assertEqual(self.p["per_k"]["4"]["graphs_all_sources_ok"], 14)

    def test_the_four_truncated_graphs_recover_the_order_on_every_source(self):
        self.assertEqual(len(self.p["truncated_graphs"]), 4)
        self.assertEqual(self.p["truncated_all_sources_ok"], 4,
                         "E19's pair truncation is exactly where the order should survive")

    def test_k_six_is_the_weak_cell_and_that_is_the_usage_condition(self):
        self.assertEqual(self.p["per_k"]["6"]["graphs_all_sources_ok"], 12)
        self.assertEqual(self.p["per_k"]["6"]["source_cases_ok"], 82)


if __name__ == "__main__":
    unittest.main()
