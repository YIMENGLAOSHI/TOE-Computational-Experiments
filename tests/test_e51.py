"""E51: f3 splits into closure (P), independence (A) and conspiracy (B) - and B thins twice as fast.

E50 got exact rungs but stopped at "the decay lives in the denominator". This round opens the denominator
with three fully enumerated factors on a fresh draw: A = share of pure triples with no closing pair,
B = share of those that still close, P = share of triples that close. Then f3 = A*B/P is algebra.

The independent-pair picture A = (1-pi)^3 holds from n=6 on (0.0070 / 0.0019 / 0.0006) and misses at n=5 by
0.0244 - where it also misses upward, meaning "no pair closes" clusters instead of spreading independently.
At n=7/8 the sign tips the other way (-0.0019 / -0.0006), so the clustering only dominates on the smallest
lattice. E47's falsification of the same expression was right because it compared it to f3; put back on A, it
is a decent approximation, just not a law.

The ledger identity is exact but the frozen 1e-9 bar is unreachable on six-decimal fields, so W2 fails for a
representation reason and is recorded as such, not as a scientific failure.

W3 passes: b_B = 1.1632 against b_f3 = 0.5742, ratio 2.03. The conspiracy rate itself drops tenfold per rung
while A rises 1.43x and cancels part of it, which is why the net exponent looks like half.

The cross-draw table matters as much: two independent 150-graph draws agree to 0.0007 on n=5..7 but differ by
0.0033 at n=8, with the denominator stable to 0.2% (21 642 vs 21 593) and the numerator moving 26% (274 vs
202). E47's 0.0029 overshoot is the same size as this sampling noise, so the rung level has to be quoted with
its draw attached.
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

from experiments.E51 import run_e51  # noqa: E402

LED = ROOT / "evidence" / "ledgers"
RUNGS = ("5", "6", "7", "8")


def led():
    return json.loads((LED / "E51_summary.json").read_text("utf-8"))


class IndependenceFailsAtTheSmallestRung(unittest.TestCase):

    def setUp(self):
        self.w1 = led()["claims"]["W1"]

    def test_w1_fails(self):
        self.assertFalse(self.w1["pass"])

    def test_only_the_smallest_rung_breaks(self):
        ok = [self.w1["rungs"][n]["ok"] for n in RUNGS]
        self.assertEqual(ok, [False, True, True, True])

    def test_the_gap_shrinks_with_the_lattice(self):
        diffs = [self.w1["rungs"][n]["diff"] for n in RUNGS]
        self.assertEqual(diffs, sorted(diffs, reverse=True))
        self.assertLess(diffs[-1], 0.001)

    def test_the_sign_flips_after_the_n6_rung(self):
        # A above its independent prediction means "no pair closes" clusters; at n=7/8 it tips the other way
        hi = [self.w1["rungs"][n]["A"] - self.w1["rungs"][n]["indep"] for n in ("5", "6")]
        lo = [self.w1["rungs"][n]["A"] - self.w1["rungs"][n]["indep"] for n in ("7", "8")]
        self.assertTrue(all(d > 0 for d in hi), hi)
        self.assertTrue(all(d < 0 for d in lo), lo)
        self.assertGreater(abs(lo[0]), 0.001)


class TheLedgerIsExactButTheBarIsNot(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_w2_fails(self):
        self.assertFalse(self.w2["pass"])

    def test_the_residual_is_rounding_sized(self):
        for n in RUNGS:
            self.assertLess(self.w2["rungs"][n]["residual"], 1e-5)
        self.assertGreater(self.w2["rungs"]["8"]["residual"], self.w2["tol"])

    def test_the_three_factors_move_the_right_way(self):
        self.assertTrue(self.w2["A_rising"])
        self.assertTrue(self.w2["B_falling"])
        self.assertTrue(self.w2["P_falling"])

    def test_the_receipt_calls_it_an_implementation_error(self):
        txt = (ROOT / "reports" / "E51_receipts.md").read_text("utf-8")
        self.assertIn("实现层的表示错误", txt)
        self.assertIn("不可达", txt)


class TheConspiracyRateThinsTwiceAsFast(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_passes(self):
        self.assertTrue(self.w3["pass"])

    def test_the_ratio_clears_the_bar(self):
        self.assertGreaterEqual(self.w3["ratio"], self.w3["ratio_bar"])
        self.assertAlmostEqual(self.w3["b_B"], 1.163223, places=6)

    def test_the_books_add_up_in_the_exponent(self):
        self.assertLess(self.w3["identity_b"], 1e-4)
        total = self.w3["b_A"] + self.w3["b_B"] - self.w3["b_P"]
        self.assertAlmostEqual(total, self.w3["b_f3"], places=3)

    def test_A_moves_against_the_decay(self):
        self.assertLess(self.w3["b_A"], 0)


class TheDrawMatters(unittest.TestCase):

    def test_two_draws_agree_below_n8_and_split_at_n8(self):
        now = [led()["rungs"][n]["f3"] for n in RUNGS]
        e50 = [0.029754, 0.019697, 0.013546, 0.012661]
        for a, b in zip(now[:3], e50[:3]):
            self.assertLess(abs(a - b), 0.001)
        self.assertGreater(abs(now[3] - e50[3]), 0.003)

    def test_the_denominator_is_the_stable_half(self):
        s = led()
        self.assertLess(abs(s["rungs"]["8"]["TC"] - 21642) / 21642, 0.01)
        self.assertGreater(abs(s["rungs"]["8"]["T3"] - 274) / 274, 0.2)


class TheIdentityIsWrittenDown(unittest.TestCase):

    def test_the_receipt_states_the_m3_characterisation(self):
        txt = (ROOT / "reports" / "E51_receipts.md").read_text("utf-8")
        self.assertIn("纯 + 无闭合对 + 闭合", txt)

    def test_no_triple_without_a_closing_pair_is_left_unlabelled(self):
        # every closing triple with no closing pair reads m_min=3, so B counts exactly T3
        s = led()
        for n in RUNGS:
            self.assertLessEqual(s["rungs"][n]["T3"], s["rungs"][n]["no_pair"])

    def test_the_prereg_was_not_touched(self):
        b = (ROOT / "experiments" / "E51" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e51.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_the_seeds_are_new(self):
        used = {cfg["gen"] for cfg in run_e51.RUNGS.values()}
        self.assertEqual(used, {581004, 591004, 601004, 611004})


class TheHygiene(unittest.TestCase):

    def test_the_verdict_is_fail(self):
        self.assertEqual(led()["state"], "FAIL")

    def test_all_controls_pass(self):
        ctrl = led()["controls"]
        for key in ("C1_census", "C2_empty_dose", "C3_prereg", "C4_gate_no_labels",
                    "C5_determinism", "C6_independent_predicate", "C7_cost"):
            self.assertTrue(ctrl[key]["ok"], key)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())

    def test_the_receipt_records_the_smoke_run(self):
        txt = (ROOT / "reports" / "E51_receipts.md").read_text("utf-8")
        self.assertIn("_smoke_e51.py", txt)
        self.assertIn("一字未改", txt)

    def test_the_docs_point_at_the_receipt(self):
        for path in ("README.md", "reports/PROGRAM_STATUS.md", "papers/paper09/paper09.md"):
            self.assertIn("E51", (ROOT / path).read_text("utf-8"), path)


if __name__ == "__main__":
    unittest.main()
