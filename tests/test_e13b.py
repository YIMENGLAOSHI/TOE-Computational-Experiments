"""E13b: the 1e-9 admission bar judges almost nothing, and the receipt has to say INCONCLUSIVE rather
than PASS. These tests read evidence/ledgers/E13b_summary.json; the simulation is not re-run."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13b"):
    sys.path.insert(0, str(_p))

import run_e13b as R                                         # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13b_summary.json"


class E13bTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_the_bar_is_the_frozen_one(self):
        self.assertEqual(self.s["settle"], 1e-9)
        self.assertEqual(self.s["T_end"], 14)

    def test_verdict_is_inconclusive_not_pass(self):
        self.assertEqual(self.s["judgement"]["state"], "INCONCLUSIVE")
        self.assertEqual(self.s["judgement"]["classification"], "inconclusive")
        self.assertIsNone(self.s["judgement"]["failure_type"])
        for k in ("C1_ceiling", "S1_zero", "S2_grid"):
            self.assertEqual(self.s["states"][k], "INCONCLUSIVE")
        self.assertIn("not enough to claim anything", self.s["verdict_text"])

    def test_the_run_judged_very_little(self):
        c1 = self.s["claims"]["C1_ceiling"]
        self.assertEqual(c1["total_admitted"], 8)
        self.assertFalse(c1["nonvacuous"])
        self.assertLess(c1["c1_admitted_per_side"]["-"], 3)

    def test_every_shell_it_did_judge_matched(self):
        c1 = self.s["claims"]["C1_ceiling"]
        self.assertTrue(c1["all_admitted_match"])
        for k, r in c1["rows"].items():
            if not r["admitted"]:
                continue
            self.assertEqual(r["bad"], [], k)
            self.assertLess(r["worst_gap"], 1e-6, k)

    def test_rho_zero_minus_side_is_still_exactly_zero(self):
        for d, v in self.s["claims"]["S1_zero"]["rows"].items():
            self.assertEqual(v, 0.0, d)

    def test_controls_pass(self):
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_receipt_exists(self):
        self.assertTrue(sorted((_ROOT / "evidence" / "receipts").glob("*_E13b-ceiling-admission.json")))


if __name__ == "__main__":
    unittest.main()
