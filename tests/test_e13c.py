"""E13c: with the admission bar derived from the claim (SETTLE = TOL), 29 shells are judged and 28 of them
land on the closed form to 2e-8. The 29th is C2's first shell, and it misses by 4.3e-5 - so the verdict is
FAIL and the exception has to stay visible. These tests read evidence/ledgers/E13c_summary.json."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13c"):
    sys.path.insert(0, str(_p))

import run_e13c as R                                         # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13c_summary.json"


class E13cTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_the_bar_is_derived_from_the_claim(self):
        self.assertEqual(self.s["settle"], self.s["tolerance"])
        self.assertEqual(self.s["settle"], 1e-6)

    def test_the_run_is_not_vacuous(self):
        c1 = self.s["claims"]["C1_ceiling"]
        self.assertEqual(c1["total_admitted"], 29)
        self.assertTrue(c1["nonvacuous"])
        self.assertGreaterEqual(c1["c1_admitted_per_side"]["+"], 3)
        self.assertGreaterEqual(c1["c1_admitted_per_side"]["-"], 3)

    def test_only_one_of_29_misses_the_claim_tolerance(self):
        c1 = self.s["claims"]["C1_ceiling"]
        gaps = {}
        for cid, c in self.s["cells"].items():
            for sd in ("+", "-"):
                for d, r in c["sides"][sd].items():
                    if r["admitted"]:
                        gaps[f"{cid}{sd}{d}"] = abs(r["peak_F"] - c["predicted"])
        self.assertEqual(len(gaps), 29)
        # one shell misses the 1e-6 claim (C2+1); the next largest gap anywhere is 2.0e-7, on C2+2,
        # which sits a couple of grid steps outside the others but well inside the tolerance
        outside = {k: v for k, v in gaps.items() if v > 1e-6}
        self.assertEqual(sorted(outside), ["C2+1"], outside)
        rest = sorted(v for k, v in gaps.items() if k != "C2+1")
        self.assertLess(rest[-1], 3e-7)
        self.assertLess(rest[-2], 2e-8)

    def test_the_exception_is_the_shell_next_to_the_source(self):
        g = abs(self.s["cells"]["C2"]["sides"]["+"]["1"]["peak_F"]
                - self.s["cells"]["C2"]["predicted"])
        self.assertGreater(g, 1e-6)
        self.assertLess(g, 1e-4)

    def test_the_two_other_claims_pass(self):
        self.assertEqual(self.s["states"]["S1_zero"], "PASS")
        self.assertEqual(self.s["states"]["S2_grid"], "PASS")

    def test_verdict_stays_the_fail_it_earned(self):
        self.assertEqual(self.s["judgement"]["state"], "FAIL")
        self.assertEqual(self.s["judgement"]["classification"], "rejected")
        self.assertEqual(self.s["judgement"]["failure_type"], "conjecture_wrong")
        self.assertIn("C2+", self.s["verdict_text"])

    def test_controls_pass(self):
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_receipt_exists(self):
        self.assertTrue(sorted((_ROOT / "evidence" / "receipts").glob("*_E13c-ceiling-admission.json")))


if __name__ == "__main__":
    unittest.main()
