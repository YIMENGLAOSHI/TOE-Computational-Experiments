"""E16/E16b: the discriminant stays a pure function, and the ledgers stay honest.

unittest, not pytest: CI runs `unittest discover` without pytest installed, and a
function-style pytest module contributes zero tests there (a gate that never runs).
"""
from __future__ import annotations

import hashlib
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E16.discriminant import dominance, merge_rule, cycle_from_readings, rel  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class DiscriminantIsAPureFunction(unittest.TestCase):

    def test_discriminant_is_pure_and_parameter_free(self):
        # own coefficient: reading close to b_own
        self.assertEqual(dominance(1.0, 0.2, 1.02), "own")
        # slaved: reading close to the slowest upstream
        self.assertEqual(dominance(5.0, 0.2, 0.21), "slaved")
        # two candidates closer than the margin cannot be told apart - that is the point of the margin
        self.assertEqual(dominance(1.00, 0.99, 1.0), "ambiguous")

    def test_merge_rule_refuses_to_pick_when_the_two_rules_coincide(self):
        # additive and selective-min agree to 3%: below the 5% margin, so the rule is undecidable
        self.assertEqual(merge_rule(0.50, 0.485, 0.70, 0.50), "undecidable")
        # they differ by 2x: additive is the only one that matches the reading
        self.assertEqual(merge_rule(0.58, 0.29, 0.32, 0.5836), "additive")

    def test_cycle_detector_needs_three_nodes_and_a_b_spread(self):
        self.assertTrue(cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 1.19), (3, 2.42, 1.192)]))
        # readings do not collapse
        self.assertFalse(cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 0.60), (3, 2.42, 0.30)]))
        # only two nodes
        self.assertFalse(cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 1.19)]))

    def test_rel_always_divides_by_the_reference(self):
        self.assertLess(abs(rel(1.1, 1.0) - 0.1), 1e-12)
        self.assertLess(abs(rel(1.0, 2.0) - 0.5), 1e-12)


class LedgersStayHonest(unittest.TestCase):

    def test_e16_prereg_is_frozen_and_the_ledger_says_fail(self):
        pre = ROOT / "experiments" / "E16" / "PREREGISTRATION.md"
        raw = LED / "E16_raw.json"
        self.assertTrue(pre.is_file() and raw.is_file())
        led = json.loads(raw.read_text(encoding="utf-8"))
        self.assertEqual(len(led["records"]), 74)
        for tag in ("DAG-00", "DEGEN-00", "LOOP1-00", "LOOP2-00"):
            self.assertTrue(any(r["tag"] == tag for r in led["records"]), tag)
        summ = json.loads((LED / "E16_summary.json").read_text(encoding="utf-8"))
        self.assertIn(summ["state"], ("PASS", "FAIL"))
        # the ledger must not be silently rewritten into a pass
        self.assertEqual(summ["state"], "FAIL")

    def test_e16b_prereg_sha_matches_the_frozen_file(self):
        pre = ROOT / "experiments" / "E16b" / "PREREGISTRATION.md"
        sha = hashlib.sha256(pre.read_bytes()).hexdigest()
        summ = json.loads((LED / "E16b_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summ["protocol"], "E16b")
        self.assertEqual(summ["prereg_sha256"], sha)
        self.assertEqual(set(summ["claims"]), {"F1", "F2", "F3", "F4", "F5", "F6"})

    def test_e16b_reports_both_the_passes_and_the_failures(self):
        summ = json.loads((LED / "E16b_summary.json").read_text(encoding="utf-8"))
        c = summ["claims"]
        # what held
        self.assertTrue(c["F1"]["pass"] and c["F2"]["pass"] and c["F4"]["pass"])
        # what did not - recorded, not hidden (three separate assertions: the original was
        # `not F3 and not F5 and not F6`, so a single `assertFalse(a and b and c)` would be weaker)
        for k in ("F3", "F5", "F6"):
            self.assertFalse(c[k]["pass"], k)
        self.assertEqual(summ["state"], "FAIL")
        # the loop-collapse negative is the sharp one: heterogeneous cycles do not collapse
        self.assertEqual(c["F3"]["LOOP2"], 0.0)
        # the detector's false-positive rate is the other sharp one
        self.assertGreater(c["F5"]["dag_false_positive"], 0.5)


if __name__ == "__main__":
    unittest.main()
