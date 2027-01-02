"""E52: B's tenfold drop splits into triangle closures and chain closures - and the bet was wrong.

E51 left b_B = 1.163 unexplained: B multiplies by 0.098 per rung and nothing said why. A no-pair triple can
close in exactly two ways - the three pure edges are already a directed 3-cycle (triangle closure), or the
base graph has to string them into one (chain closure). This round splits B, measures both rates, and pits
the chain part against return-path availability R.

What came out (fresh seeds 621004/631004/641004/651004, same protocol as E51):

  W1 PASS  T3_tri + T3_chain == T3 on every rung, shares add within 1e-5, B still falls, and all 828 chain
           closures carry a real 3-chain certificate (unlabelled 0).
  W2 FAIL  b_chain/b_tri = 0.7519 against a frozen 1.5 bar: the triangles thin FASTER (1.2296 vs 0.9246),
           the opposite of the bet. The tenfold drop is not one half's doing - the denominator N grows 9.2x
           while both numerators stay put (T3 276 -> 262).
  W3 FAIL  b(R) = -0.211572: reachability share RISES with n (0.277667 -> 0.423929). Return paths get
           cheaper, so path scarcity cannot be the bottleneck; the gap to b(B_chain) is 1.136 against 0.30.

Two further facts worth keeping: B_chain ticks up at n=8 (0.000935 -> 0.000948) and f3 is non-monotone on
this draw (0.010292 -> 0.010951), i.e. the numerator is noisy and the monotone shape comes from the
denominator - the same lesson E51 drew, seen a second time from another angle.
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

from experiments.E52 import run_e52  # noqa: E402

LED = ROOT / "evidence" / "ledgers"
RUNGS = ("5", "6", "7", "8")


def led():
    return json.loads((LED / "E52_summary.json").read_text("utf-8"))


class TheSplitIsExhaustive(unittest.TestCase):

    def setUp(self):
        self.w1 = led()["claims"]["W1"]

    def test_w1_passes(self):
        self.assertTrue(self.w1["pass"])

    def test_counts_add_up_exactly(self):
        for n in RUNGS:
            r = self.w1["rungs"][n]
            self.assertEqual(r["T3_tri"] + r["T3_chain"], r["T3"], n)
        self.assertEqual(self.w1["unlabelled_total"], 0)

    def test_the_bar_sits_above_the_representation(self):
        # six-decimal fields: rounding is ~1e-6, so a 1e-5 bar is reachable - E51's W2 sat below it and paid
        self.assertEqual(self.w1["tol_share"], 1e-5)

    def test_B_still_falls(self):
        self.assertTrue(self.w1["B_falling"])
        seq = [led()["rungs"][n]["B"] for n in RUNGS]
        self.assertEqual(seq, sorted(seq, reverse=True))


class TheBetOnWhoThinsWasWrong(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_w2_fails(self):
        self.assertFalse(self.w2["pass"])

    def test_triangles_thin_faster_than_chains(self):
        self.assertLess(self.w2["ratio"], 1.0)
        self.assertAlmostEqual(self.w2["ratio"], 0.7519, places=4)
        self.assertGreater(self.w2["b_tri"], self.w2["b_chain"])

    def test_the_floor_is_cleared_so_the_ratio_is_what_fails(self):
        self.assertTrue(self.w2["chain_clears_floor"])
        self.assertFalse(self.w2["chain_dominates"])

    def test_the_receipt_names_the_bet_as_lost(self):
        txt = (ROOT / "reports" / "E52_receipts.md").read_text("utf-8")
        self.assertIn("押错了", txt)
        self.assertIn("0.7519", txt)


class ReachabilityIsNotTheBottleneck(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_fails(self):
        self.assertFalse(self.w3["pass"])

    def test_reachability_rises_with_the_lattice(self):
        self.assertLess(self.w3["b_R"], 0)
        seq = [led()["rungs"][n]["R"] for n in RUNGS]
        self.assertEqual(seq, sorted(seq))
        self.assertGreater(seq[-1], seq[0] * 1.5)

    def test_the_gap_is_far_past_the_bar(self):
        self.assertGreater(self.w3["gap"], 3 * self.w3["tol"])

    def test_the_receipt_says_paths_get_cheaper(self):
        txt = (ROOT / "reports" / "E52_receipts.md").read_text("utf-8")
        self.assertIn("路径稀缺", txt)


class TheDenominatorCarriesTheShape(unittest.TestCase):

    def test_no_pair_grows_about_ninefold(self):
        r = led()["rungs"]
        self.assertGreater(r["8"]["no_pair"] / r["5"]["no_pair"], 8.0)

    def test_the_numerators_barely_move(self):
        r = led()["rungs"]
        self.assertLess(r["8"]["T3_tri"] / r["5"]["T3_tri"], 1.0)
        self.assertLess(r["8"]["T3"] / r["5"]["T3"], 1.2)

    def test_the_chain_numerator_ticks_up_at_n8(self):
        r = led()["rungs"]
        self.assertGreater(r["8"]["T3_chain"], r["7"]["T3_chain"])

    def test_f3_is_non_monotone_on_this_draw(self):
        r = led()["rungs"]
        self.assertGreater(r["8"]["f3"], r["7"]["f3"])


class TheHygiene(unittest.TestCase):

    def test_the_verdict_is_fail(self):
        self.assertEqual(led()["state"], "FAIL")

    def test_all_controls_pass(self):
        ctrl = led()["controls"]
        for key in ("C1_census", "C2_empty_dose", "C3_prereg", "C4_gate_no_labels",
                    "C5_determinism", "C6_independent_predicate", "C7_cost"):
            self.assertTrue(ctrl[key]["ok"], key)

    def test_the_predicate_is_independent(self):
        c6 = led()["controls"]["C6_independent_predicate"]
        self.assertEqual(c6["checked"], 1000)
        self.assertEqual(c6["mismatches"], 0)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())

    def test_the_prereg_was_not_touched(self):
        b = (ROOT / "experiments" / "E52" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e52.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_the_seeds_are_new(self):
        used = {cfg["gen"] for cfg in run_e52.RUNGS.values()}
        self.assertEqual(used, {621004, 631004, 641004, 651004})

    def test_no_smoke_run_is_claimed(self):
        txt = (ROOT / "reports" / "E52_receipts.md").read_text("utf-8")
        self.assertIn("没有做通路测试", txt)

    def test_the_receipts_index_is_present(self):
        idx = json.loads((LED / "E52_receipt_index.json").read_text("utf-8"))
        self.assertEqual(idx["experiment"], "E52")

    def test_the_docs_point_at_the_receipt(self):
        for path in ("README.md", "reports/PROGRAM_STATUS.md", "papers/paper09/paper09.md"):
            self.assertIn("E52", (ROOT / path).read_text("utf-8"), path)


if __name__ == "__main__":
    unittest.main()
