"""E19: the labels are the construction, the verdict is the ledger, and the law is binomial.

unittest-only, same reason as tests/test_e18_causal.py (CI runs unittest discover, no pytest).
"""
from __future__ import annotations

import hashlib
import json
import sys
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E19.generators import dag_n, cyc_nk, dag_cases, cyc_cases, SIZES, K_VALUES  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFamiliesAreWhatTheyClaim(unittest.TestCase):

    def test_dag_family_has_no_forward_violation_at_any_size(self):
        for n in SIZES:
            for seed in range(19000, 19060):
                (par, _w, _l, _s), nn = dag_n(seed, n)
                self.assertEqual(nn, n)
                for v, ps in par.items():
                    for u, _ in ps:
                        self.assertLess(u, v, "edge %d->%d violates the topological order" % (u, v))

    def test_planted_cycle_closes_exactly_k_nodes_and_never_through_the_source(self):
        for k in K_VALUES:
            for n in SIZES:
                for i in range(5):
                    (_net, nn, meta) = cyc_nk(29000 + 1000 * k + 10 * SIZES.index(n) + i, n, k)
                    head, tail = meta["back_edge"]
                    self.assertEqual(len(meta["cycle_path"]), k + 1)
                    self.assertEqual(meta["cycle_path"][-1], meta["cycle_path"][0])
                    self.assertEqual(head - tail + 1, k)
                    self.assertGreaterEqual(tail, 1, "a cycle through the pinned source is not a cycle")
                    self.assertEqual(nn, n)

    def test_counts_are_the_construction_not_the_prose(self):
        """The prereg prose says 80 and 40; the construction says 60 and 30. Both are pinned here."""
        self.assertEqual(len(list(dag_cases())), 180)
        self.assertEqual(len(list(cyc_cases())), 60)
        self.assertEqual(len([c for c in cyc_cases() if c[2]["k"] >= 4]), 30)


class TheLedgerIsHonest(unittest.TestCase):

    def setUp(self):
        self.summ = json.loads((LED / "E19_summary.json").read_text("utf-8"))
        self.raw = json.loads((LED / "E19_raw.json").read_text("utf-8"))

    def test_prereg_sha_matches_the_frozen_file(self):
        pre = ROOT / "experiments" / "E19" / "PREREGISTRATION.md"
        self.assertEqual(self.summ["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())

    def test_state_and_every_claim(self):
        self.assertEqual(self.summ["state"], "PASS")
        for name, c in self.summ["claims"].items():
            self.assertTrue(c["pass"], "%s did not pass but the state says PASS" % name)
        for name, c in self.summ["controls"].items():
            self.assertTrue(c["ok"], "%s did not hold but the state says PASS" % name)

    def test_the_two_sharp_numbers(self):
        c = self.summ["claims"]
        self.assertEqual(c["P1"]["max_fp"], 0.0)
        self.assertEqual(c["P2"]["tp_planted"], 1.0)
        self.assertEqual(c["P3"]["gap"], 0.0)
        self.assertEqual(c["P5"]["max_fp_theta_tenth"], 0.0)

    def test_families_are_180_and_60(self):
        self.assertEqual(self.summ["families"], {"DAG": 180, "CYC": 60})


class TheBinomialLaw(unittest.TestCase):

    def test_mutual_pairs_equal_binomial_k_2_for_k_at_most_4(self):
        raw = json.loads((LED / "E19_raw.json").read_text("utf-8"))
        for k in (2, 3, 4):
            got = [r["gate"]["n_mutual_pairs"] for r in raw["records"]
                   if r["planted"]["planted"] and r["planted"]["k"] == k]
            self.assertEqual(got, [k * (k - 1) // 2] * 15, "k=%d: %s" % (k, Counter(got)))

    def test_the_six_cycle_truncates_pairs_below_theta_and_this_is_the_known_limit(self):
        """4 of 15 six-node cycles lose pairs. If this ever silently becomes 15/15, re-read the receipt."""
        raw = json.loads((LED / "E19_raw.json").read_text("utf-8"))
        got = [r["gate"]["n_mutual_pairs"] for r in raw["records"]
               if r["planted"]["planted"] and r["planted"]["k"] == 6]
        self.assertEqual(sum(1 for g in got if g == 15), 11)
        self.assertEqual(sum(1 for g in got if g < 15), 4)
        # and the gate still says "cycle" on every one of them: the pairs degrade, the verdict does not
        self.assertTrue(all(r["gate"]["has_cycle"] for r in raw["records"]
                            if r["planted"]["planted"]))

    def test_witness_is_shorter_than_the_cycle_whenever_k_is_at_least_4(self):
        raw = json.loads((LED / "E19_raw.json").read_text("utf-8"))
        for r in raw["records"]:
            if r["planted"]["planted"] and r["planted"]["k"] >= 4:
                self.assertLess(len(r["gate"]["witness_cycle"]) - 1, r["planted"]["k"])


if __name__ == "__main__":
    unittest.main()
