"""E53: R's rise is not a pure-pool artefact - it is the bin forcing the base graph denser.

E52 measured R (reachable share of ordered node pairs) rising with n and read it as "paths get cheaper".
All four rungs sit in one pure-pool bin, so the rise could have been a side effect of pool size. This round
splits it: in-rung density effect, cross-rung effect with the pool band matched, and the mechanism shape.

What came out (fresh seeds 661004/671004/681004/691004):

  W1 PASS  tertiles by edge count give strictly increasing R on all four rungs - R is a density effect.
  W2 PASS  inside the matched band pure in [8,16] R still rises (0.285333 -> 0.461735, b = -0.240667), so
           the simplest "pool-size artefact" reading is dead - but the band comparison is only PARTLY
           matched (mean pure still 9.7467 -> 13.0, mean edges 4.5467 -> 17.1429), and the receipt says so.
  W3 FAIL  the frozen prediction was "density falls while R rises". Measured the other way: rho climbs
           0.227333 -> 0.280357 (b_rho = -0.104824). Keeping the pure pool inside [8,99] forces a denser
           base graph as n grows (682 -> 2 355 edges), and THAT is what makes paths cheaper.

So E52's "paths get cheaper" survives as a direction but changes its cause: it is the bin pinning the pool,
not lattice geometry. R cannot be quoted as a geometric indicator until density or pool size is pinned.

Also the third non-monotone f3 at n=8 (0.013354 -> 0.015319), following E50/E51/E52.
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

from experiments.E53 import run_e53  # noqa: E402

LED = ROOT / "evidence" / "ledgers"
RUNGS = ("5", "6", "7", "8")


def led():
    return json.loads((LED / "E53_summary.json").read_text("utf-8"))


class DensityExplainsRWithinARung(unittest.TestCase):

    def setUp(self):
        self.w1 = led()["claims"]["W1"]

    def test_w1_passes(self):
        self.assertTrue(self.w1["pass"])

    def test_every_rung_is_monotone_in_edge_count(self):
        for n in RUNGS:
            t = self.w1["rungs"][n]["tertiles"]
            self.assertEqual(len(t), 3)
            self.assertEqual(t, sorted(t), n)
            self.assertLess(t[0], t[-1], n)

    def test_the_gap_is_not_a_rounding_artefact(self):
        for n in RUNGS:
            t = self.w1["rungs"][n]["tertiles"]
            self.assertGreater(t[-1] - t[0], 0.03, n)


class TheMatchedBandKeepsTheRise(unittest.TestCase):

    def setUp(self):
        self.w2 = led()["claims"]["W2"]

    def test_w2_passes(self):
        self.assertTrue(self.w2["pass"])

    def test_the_band_is_rising_and_steep(self):
        seq = [self.w2["rungs"][n]["R_matched"] for n in RUNGS]
        self.assertEqual(seq, sorted(seq))
        self.assertLessEqual(self.w2["b_matched"], -0.15)

    def test_every_rung_has_enough_graphs_in_the_band(self):
        for n in RUNGS:
            self.assertGreaterEqual(self.w2["rungs"][n]["graphs_in_band"], 10, n)

    def test_the_band_is_only_partly_matched(self):
        # disclosed, not hidden: mean pure and mean edges both drift upward inside the band
        pure = [self.w2["rungs"][n]["pure_matched"] for n in RUNGS]
        edge = [self.w2["rungs"][n]["m_matched"] for n in RUNGS]
        self.assertEqual(pure, sorted(pure))
        self.assertEqual(edge, sorted(edge))
        self.assertGreater(pure[-1] / pure[0], 1.2)


class DensityRisesNotFalls(unittest.TestCase):

    def setUp(self):
        self.w3 = led()["claims"]["W3"]

    def test_w3_fails(self):
        self.assertFalse(self.w3["pass"])

    def test_rho_climbs(self):
        self.assertFalse(self.w3["rho_falling"])
        seq = [self.w3["rho"][n] for n in RUNGS]
        self.assertEqual(seq, sorted(seq))

    def test_the_sign_prediction_was_wrong(self):
        self.assertLess(self.w3["b_rho"], 0)
        self.assertLess(self.w3["b_R"], 0)

    def test_edges_grow_with_the_lattice(self):
        r = led()["rungs"]
        self.assertGreater(r["8"]["m"] / r["5"]["m"], 3.0)

    def test_the_receipt_names_the_sign_error(self):
        txt = (ROOT / "reports" / "E53_receipts.md").read_text("utf-8")
        self.assertIn("符号押反了", txt)
        self.assertIn("bin 逼出来的", txt)


class TheNumeratorIsStillNoisy(unittest.TestCase):

    def test_f3_is_non_monotone_again(self):
        r = led()["rungs"]
        self.assertGreater(r["8"]["f3"], r["7"]["f3"])

    def test_B_still_falls(self):
        r = led()["rungs"]
        seq = [r[n]["B"] for n in RUNGS]
        self.assertEqual(seq, sorted(seq, reverse=True))


class TheHygiene(unittest.TestCase):

    def test_the_verdict_is_fail(self):
        self.assertEqual(led()["state"], "FAIL")

    def test_all_controls_pass(self):
        ctrl = led()["controls"]
        for key in ("C1_census", "C2_empty_dose", "C3_prereg", "C4_gate_no_labels",
                    "C5_determinism", "C6_independent_predicate", "C7_cost"):
            self.assertTrue(ctrl[key]["ok"], key)

    def test_the_split_still_adds_up(self):
        r = led()["rungs"]
        for n in RUNGS:
            self.assertEqual(r[n]["T3_tri"] + r[n]["T3_chain"], r[n]["T3"], n)

    def test_gate_blind(self):
        src = (ROOT / "experiments" / "E22" / "decide.py").read_text("utf-8")
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.Name, ast.Attribute)):
                names.add(getattr(node, "id", None) or getattr(node, "attr", None))
        self.assertEqual({n for n in names if n and any(t in n.lower()
                                                        for t in ("ring", "truth", "label", "twin"))}, set())

    def test_the_prereg_was_not_touched(self):
        b = (ROOT / "experiments" / "E53" / "PREREGISTRATION.md").read_bytes()
        self.assertEqual(hashlib.sha256(b).hexdigest(), run_e53.FROZEN_SHA)
        self.assertNotIn(b"\r\n", b)

    def test_the_seeds_are_new(self):
        used = {cfg["gen"] for cfg in run_e53.RUNGS.values()}
        self.assertEqual(used, {661004, 671004, 681004, 691004})

    def test_no_smoke_run_is_claimed(self):
        txt = (ROOT / "reports" / "E53_receipts.md").read_text("utf-8")
        self.assertIn("没做通路测试", txt)

    def test_the_receipts_index_is_present(self):
        idx = json.loads((LED / "E53_receipt_index.json").read_text("utf-8"))
        self.assertEqual(idx["experiment"], "E53")

    def test_the_docs_point_at_the_receipt(self):
        for path in ("README.md", "reports/PROGRAM_STATUS.md", "papers/paper09/paper09.md"):
            self.assertIn("E53", (ROOT / path).read_text("utf-8"), path)


if __name__ == "__main__":
    unittest.main()
