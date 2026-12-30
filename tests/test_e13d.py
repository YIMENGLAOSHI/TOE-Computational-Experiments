"""E13d: the closed form on its own domain (d >= 2), tested on four (rho, lam) cells never run before.

40 of the 41 judged shells land on 1 - lam/(w*S) to 2.9e-8, and the 41st is the front's unarrived tip at
C4's minus side (4.7e-7, admitted because a value smaller than the settle bar cannot move by more than the
bar). The verdict is therefore FAIL and the diagnosis has to stay attached to it. These tests read
evidence/ledgers/E13d_summary.json.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13d"):
    sys.path.insert(0, str(_p))

import run_e13d as R                                         # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13d_summary.json"


class E13dTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))
        cls.c1 = cls.s["claims"]["C1_domain_ceiling"]

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_the_domain_is_frozen_at_two_and_the_bar_at_the_tolerance(self):
        self.assertEqual(self.s["domain"]["min_d"], 2)
        self.assertEqual(self.c1["domain_min_d"], 2)
        self.assertEqual(self.s["settle"], self.s["tolerance"])
        self.assertEqual(self.s["settle"], 1e-6)

    def test_the_run_is_not_vacuous(self):
        self.assertEqual(self.c1["total_judged"], 41)
        self.assertTrue(self.c1["nonvacuous"])
        self.assertEqual(self.c1["blind_plus_judged"], {"C4": 5, "C5": 4, "C6": 5, "C7": 4})
        self.assertGreaterEqual(self.c1["blind_minus_pooled"], 3)

    def test_no_judged_shell_is_the_first_layer(self):
        for k, r in self.c1["rows"].items():
            self.assertNotIn(1, r["judged"], k)

    def test_exactly_one_judged_shell_misses_and_it_is_the_unarrived_tip(self):
        gaps = {}
        for cid, c in self.s["cells"].items():
            for sd in ("+", "-"):
                for d, r in c["sides"][sd].items():
                    if r["admitted"] and r["in_domain"]:
                        gaps[f"{cid}{sd}{d}"] = abs(r["peak_F"] - c["predicted"])
        self.assertEqual(len(gaps), 41)
        outside = {k: v for k, v in gaps.items() if v > 1e-6}
        self.assertEqual(sorted(outside), ["C4-11"], outside)
        # the shell is admitted because its whole value is smaller than the bar it is judged by
        tip = self.s["cells"]["C4"]["sides"]["-"]["11"]["peak_F"]
        self.assertLess(tip, self.s["settle"])
        rest = sorted(v for k, v in gaps.items() if k != "C4-11")
        self.assertLess(rest[-1], 3e-7)
        self.assertLess(rest[-2], 5e-8)

    def test_the_four_blind_cells_carry_the_extrapolation(self):
        # rho = 0.15, 0.60 and lam = 0.02, 0.15 are values this protocol had never run; every judged shell
        # in them is inside the tolerance and the plus side is the one that has volume everywhere
        for cid in ("C4", "C5", "C6", "C7"):
            c = self.s["cells"][cid]
            self.assertEqual(c["role"], "blind")
            self.assertGreaterEqual(len(self.c1["rows"][f"{cid}+"]["judged"]), 2)
            self.assertLess(self.c1["rows"][f"{cid}+"]["worst_gap"], 1e-6)

    def test_the_reference_cells_are_labelled_and_reproduce_E13(self):
        for cid in ("C1", "C2"):
            self.assertEqual(self.s["cells"][cid]["role"], "reference")
        repro = next(c for c in self.s["controls"] if c["name"] == "E13_peak_F_is_reproduced_at_1e_12")
        self.assertTrue(repro["ok"])

    def test_out_of_domain_readings_are_reported_and_never_judged(self):
        d1 = self.s["out_of_domain_d1"]
        self.assertTrue(d1)
        for k, v in d1.items():
            self.assertFalse(v["judged"], k)
        # the narrowing is conservative where the front has a suppressed column of weight > 0: at the four
        # blind cells d=1 sits on x* to 1e-9, while rho=0 keeps the 4.3e-5 miss E13c recorded
        for cid in ("C4", "C5", "C6", "C7"):
            for sd in ("+", "-"):
                v = d1[f"{cid}{sd}"]
                if v["peak_F"] > 0.0:
                    self.assertLess(abs(v["gap_to_x_star"]), 1e-6, f"{cid}{sd}")
        self.assertGreater(abs(d1["C2+"]["gap_to_x_star"]), 1e-6)

    def test_the_rho0_minus_side_is_still_exactly_zero(self):
        self.assertEqual(self.s["states"]["S1_zero"], "PASS")

    def test_the_m256_rung_at_lambda015_passes(self):
        self.assertEqual(self.s["states"]["S2_grid"], "PASS")
        self.assertGreaterEqual(self.s["claims"]["S2_grid"]["n"], 3)

    def test_verdict_stays_the_fail_it_earned_with_its_diagnosis(self):
        self.assertEqual(self.s["judgement"]["state"], "FAIL")
        self.assertEqual(self.s["judgement"]["classification"], "rejected")
        self.assertEqual(self.s["judgement"]["failure_type"], "conjecture_wrong")
        self.assertIn("C4-", self.s["verdict_text"])
        self.assertIn("admission rule", self.s["diagnosis"])
        self.assertIn("not a ceiling that moved", self.s["diagnosis"])

    def test_controls_pass_and_are_strings(self):
        self.assertEqual(len(self.s["controls"]), 5)
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_the_control_that_could_not_pass_was_amended_on_the_record(self):
        text = R.PREREG.read_text("utf-8")
        self.assertIn("Amendment A1", text)
        self.assertIn("C7 and C7p", text)

    def test_receipt_exists_and_carries_the_diagnosis(self):
        q = sorted((_ROOT / "evidence" / "receipts").glob("*_E13d-ceiling-domain.json"))
        self.assertTrue(q)
        v = json.loads(q[0].read_text("utf-8"))["verdict"]
        self.assertEqual(v["state"], "FAIL")
        self.assertTrue(any("admission rule" in r for r in v["reasons"]))


if __name__ == "__main__":
    unittest.main()
