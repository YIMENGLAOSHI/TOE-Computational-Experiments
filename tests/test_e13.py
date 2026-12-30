"""E13: the ceiling must equal 1 - lam/(w*S) where a shell has settled, and the run must keep the
verdict it actually earned. The protocol as frozen (shells 1..6, both sides) FAILED, and these tests
pin down both halves of that: the closed form is right where it could be tested, and the receipt is
not quietly upgraded to PASS.

Everything here reads evidence/ledgers/E13_summary.json; the simulation is not re-run.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13"):
    sys.path.insert(0, str(_p))

import run_e13 as R                                          # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13_summary.json"


class E13Tests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_predicted_values_are_the_closed_form_not_a_table(self):
        for cid, rho, lam, _m in R.CELLS:
            self.assertAlmostEqual(self.s["cells"][cid]["predicted"], 1.0 - lam / (0.9 * (6.0 + 3.0 * rho)),
                                    places=12)

    def test_frozen_predictions_are_the_three_printed_constants(self):
        want = {"C1": 0.992119779354, "C2": 0.990740740741, "C3": 0.984239558708, "C1p": 0.992119779354}
        for cid, v in want.items():
            self.assertAlmostEqual(self.s["cells"][cid]["predicted"], v, places=12)

    def test_plus_side_matches_wherever_a_shell_has_settled(self):
        # d=1 on C2 is the shell next to the source and has not finished its first bucket; d>=2 has.
        for cid, c in self.s["cells"].items():
            for d in range(2, 7):
                peak = c["sides"]["+"][str(d)]["peak"]
                self.assertLess(abs(peak - c["predicted"]), 1e-6,
                                f"{cid} + shell {d}: {peak!r} vs {c['predicted']!r}")

    def test_the_minus_side_at_rho_zero_has_no_drive_at_all(self):
        # not a tolerance issue: with rho = 0 the entire drive of the - direction passes through the
        # suppressed column, so every shell on that side stays exactly at zero
        for d in range(1, 7):
            self.assertEqual(self.s["cells"]["C2"]["sides"]["-"][str(d)]["peak"], 0.0)

    def test_minus_side_gap_grows_toward_the_window_edge(self):
        # the failure is an admission problem, not a formula problem: on the - side the gap is
        # monotone in d and the worst shell is the last one in the window
        rows = self.s["cells"]["C1"]["sides"]["-"]
        gaps = [abs(rows[str(d)]["peak"] - self.s["cells"]["C1"]["predicted"]) for d in range(1, 7)]
        self.assertEqual(gaps, sorted(gaps))
        self.assertGreater(gaps[-1], 1e-6)

    def test_verdict_stays_the_fail_it_earned(self):
        self.assertEqual(self.s["judgement"]["state"], "FAIL")
        self.assertEqual(self.s["judgement"]["classification"], "rejected")
        self.assertEqual(self.s["judgement"]["failure_type"], "conjecture_wrong")
        for k in ("C1_ceiling", "S1_grid", "S2_transfer"):
            self.assertEqual(self.s["states"][k], "FAIL")
        self.assertIn("not 1 - lam/(w*S)", self.s["verdict_text"])

    def test_controls_pass_and_report_strings(self):
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_one_digit_typo_is_rejected(self):
        typo = R.ceiling(0.55, 0.05)
        measured = self.s["cells"]["C1"]["sides"]["+"]["3"]["peak"]
        self.assertGreater(abs(typo - measured), 1e-6)

    def test_receipt_and_contract_are_on_disk(self):
        receipts = sorted((_ROOT / "evidence" / "receipts").glob("*_E13-front-ceiling.json"))
        self.assertTrue(receipts, "no E13 receipt")
        for q in receipts:
            self.assertTrue(q.with_name(q.name + ".contract.json").exists(), q)


if __name__ == "__main__":
    unittest.main()
