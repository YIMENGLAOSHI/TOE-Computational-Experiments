"""E39: the boundary of "cycle <=> c-set edge or chain pair" - and it is a FAIL on record.

E38 verified the chain-pair picture pair-by-pair at k=2 on two TWIN graphs, but its preregistration
also wrote a general sentence: a pure fake loop of three or more invented edges cannot exist in a DAG,
hence (as read) cycles come only from a c-set edge or a shared-node chain pair. This round enumerated
every DAG on four nodes with every F of size 1..3 and sampled 300 DAGs on five nodes: the biconditional
has 12 + 19 counterexamples at |F| = 2 and 144 + 137 at |F| = 3, and pure fake three-loops do exist
(an edgeless base with F = 0->1, 1->2, 2->0 is one). The FAIL is the finding; the tests pin it so the
correction cannot quietly disappear.
"""
from __future__ import annotations

import ast
import hashlib
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E39 import run_e39  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFailedBiconditional(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E39_summary.json").read_text("utf-8"))
        self.c = self.s["claims"]

    def test_state_is_fail_and_every_claim_is_recorded(self):
        self.assertEqual(self.s["state"], "FAIL")
        for name in ("W1", "W2", "W3", "W4"):
            self.assertIn("pass", self.c[name])

    def test_two_edges_already_break_it(self):
        # shared-node chain pairs are not the only way two invented edges can close a cycle
        self.assertGreater(self.c["W1"]["counterexamples_m_le_2"], 0)
        bad = self.c["W1"]["n4_band2_bad"]
        self.assertTrue(bad)
        for rec in bad:
            self.assertTrue(rec["cycle"])
            self.assertFalse(rec["predicted"])
            # the counterexample is a two-edge chain with two *non-zero* links, no shared node
            self.assertEqual(rec["certificate"]["zero_links"], 0)
            (a, b), (c, d) = rec["F"]
            self.assertNotEqual(b, c)
            self.assertNotEqual(d, a)

    def test_pure_fake_three_loops_exist(self):
        # edgeless base, F = 0->1, 1->2, 2->0: a cycle with no c-set edge and no base path at all
        self.assertGreater(self.c["W2"]["pure_fake_loops"], 0)
        self.assertFalse(self.c["W2"]["pass"])

    def test_the_scope_that_did_hold(self):
        # |F| = 1 never has a counterexample: a single invented edge closes a cycle iff it is c-set
        self.assertEqual(self.c["W1"]["n4_band1"]["bad_total"], 0)
        self.assertEqual(self.c["W1"]["n5_band1_bad_total"], 0)

    def test_instrument_adds_nothing_at_k3(self):
        self.assertLessEqual(self.c["W3"]["diff"], self.c["W3"]["threshold"])
        self.assertEqual(self.c["W3"]["instrument_share"], self.c["W3"]["ideal_share"])

    def test_chain_only_extrapolation_over_predicts(self):
        self.assertGreaterEqual(self.c["W4"]["gap"], self.c["W4"]["margin"])

    def test_prereg_is_still_the_frozen_one(self):
        b = (ROOT / "experiments" / "E39" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), self.s["prereg_sha256"])
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e39.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)


class TheEnumerationItself(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E39_summary.json").read_text("utf-8"))

    def test_census(self):
        self.assertEqual(self.s["dags_n4"] > 0, True)
        self.assertGreater(self.s["combos_n4"], 50000)
        self.assertEqual(self.s["n5"]["graphs"], 300)

    def test_independent_recount_and_determinism(self):
        self.assertTrue(self.s["controls"]["C6_independent_recount"]["ok"])
        self.assertTrue(self.s["controls"]["C5_determinism"]["ok"])

    def test_empty_F_never_reports_a_cycle(self):
        self.assertTrue(self.s["controls"]["C2_empty_F"]["ok"])


class TheArithmetic(unittest.TestCase):

    def test_two_edges_on_an_edgeless_base(self):
        # no base edges at all: a reverse pair is the only two-edge cycle, and it counts as a chain pair
        # (x = y, zero-length link), while a disjoint pair without base paths does not
        M = run_e39.edges_of(3, 0)
        R = run_e39.reach_dfs(M)
        self.assertTrue(run_e39.has_chain_pair([(0, 1), (1, 0)], R))
        self.assertFalse(run_e39.has_chain_pair([(0, 1), (1, 2)], R))

    def test_disjoint_two_chain_is_visible_in_the_certificate(self):
        # base 0->3, 1->2 ; F = 2->0, 3->1 : cycle without any shared node
        M = {0: {3}, 1: {2}, 2: set(), 3: set()}
        R = run_e39.reach_dfs(M)
        cert = run_e39.chain_certificate([(2, 0), (3, 1)], R, 2)
        self.assertTrue(cert["ok"])
        self.assertEqual(cert["zero_links"], 0)

    def test_gate_stays_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        banned = {n for n in names if n and any(t in n.lower() for t in ("ring", "truth", "label", "twin"))}
        self.assertEqual(banned, set())


if __name__ == "__main__":
    unittest.main()
