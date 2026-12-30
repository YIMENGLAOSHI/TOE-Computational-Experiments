"""E13e: admit only where the front has arrived (measured by the repo's own onset bar) and require the
verdict to survive a sweep over the margin. 53 judged shells, all on 1 - lam/(w*S); the two new cells
(rho = 0.05, rho = 0.90) land to 2e-9 and 8e-10. The claim is conditional and the tests keep that visible.
These read evidence/ledgers/E13e_summary.json."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13e"):
    sys.path.insert(0, str(_p))

import run_e13e as R                                         # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13e_summary.json"


class E13eTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))
        cls.c1 = cls.s["claims"]["C1_arrived_ceiling"]

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_the_three_admission_conditions_are_frozen(self):
        self.assertEqual(self.s["domain"]["min_d"], 2)
        self.assertEqual(self.s["domain"]["arrival_k"], 4)
        self.assertEqual(self.s["domain"]["k_set"], [2, 3, 4, 5, 6])
        self.assertEqual(self.s["onset"], 1e-6)
        self.assertEqual(self.s["settle"], self.s["tolerance"])
        self.assertEqual(self.s["settle"], 1e-6)

    def test_the_run_is_not_vacuous(self):
        self.assertEqual(self.c1["total_judged"], 53)
        self.assertTrue(self.c1["nonvacuous"])
        self.assertEqual(self.c1["blind_plus_judged"],
                          {"C4": 5, "C5": 4, "C6": 5, "C7": 4, "C8": 5, "C9": 4})
        self.assertGreaterEqual(self.c1["blind_minus_pooled"], 4)

    def test_every_judged_shell_matches_the_closed_form(self):
        gaps = {}
        for cid, c in self.s["cells"].items():
            for sd in ("+", "-"):
                for d, r in c["sides"][sd].items():
                    if r["admitted"]:
                        gaps[f"{cid}{sd}{d}"] = abs(r["peak_F"] - c["predicted"])
        self.assertEqual(len(gaps), 53)
        self.assertEqual([k for k, v in gaps.items() if v > 1e-6], [])
        self.assertLess(max(gaps.values()), 3e-7)
        self.assertLess(sorted(gaps.values())[-2], 1e-7)

    def test_the_two_new_cells_are_the_blind_weight_and_they_land(self):
        for cid in ("C8", "C9"):
            self.assertEqual(self.s["cells"][cid]["role"], "blind")
            for sd in ("+", "-"):
                row = self.c1["rows"][f"{cid}{sd}"]
                for d in row["judged"]:
                    gap = abs(self.s["cells"][cid]["sides"][sd][str(d)]["peak_F"]
                              - self.s["cells"][cid]["predicted"])
                    self.assertLess(gap, 1e-8, f"{cid}{sd} d={d}")

    def test_the_seen_cells_are_labelled_seen_not_blind(self):
        for cid in ("C4", "C5", "C6", "C7"):
            self.assertEqual(self.s["cells"][cid]["role"], "seen")

    def test_no_judged_shell_violates_arrival_or_domain(self):
        for cid, c in self.s["cells"].items():
            for sd in ("+", "-"):
                for d, r in c["sides"][sd].items():
                    if not r["admitted"]:
                        continue
                    self.assertGreaterEqual(int(d), 2, f"{cid}{sd}{d}")
                    self.assertIsNotNone(r["arrival"], f"{cid}{sd}{d}")
                    self.assertLessEqual(r["arrival"], self.s["T_end"] - self.s["domain"]["arrival_k"],
                                          f"{cid}{sd}{d}")

    def test_arrival_is_what_removes_last_rounds_exception(self):
        tip = self.s["cells"]["C4"]["sides"]["-"]["11"]
        self.assertTrue(tip["stationary"])
        self.assertIsNone(tip["arrival"])
        self.assertFalse(tip["admitted"])
        self.assertEqual(self.c1["rows"]["C4-"]["judged"], [])
        bite = next(c for c in self.s["controls"]
                    if c["name"] == "arrival_excludes_a_shell_stationarity_would_admit")
        self.assertTrue(bite["ok"])

    def test_the_verdict_does_not_depend_on_the_margin(self):
        self.assertTrue(self.c1["k_invariant"])
        self.assertTrue(all(self.c1["k_all_match"].values()), self.c1["k_all_match"])
        self.assertEqual(set(self.c1["k_judged_total"].values()), {53})

    def test_the_two_side_claims_pass(self):
        self.assertEqual(self.s["states"]["S1_zero"], "PASS")
        self.assertEqual(self.s["states"]["S2_grid"], "PASS")

    def test_verdict_is_the_conditional_support_it_earned(self):
        self.assertEqual(self.s["judgement"]["state"], "PASS")
        self.assertEqual(self.s["judgement"]["classification"], "supported")
        self.assertIsNone(self.s["judgement"]["failure_type"])
        self.assertIn("arrived", self.s["verdict_text"])
        self.assertIn("conditional", self.s["verdict_text"])
        self.assertIn("disclosed in PREREG 0", self.s["diagnosis"])
        # the receipt has to carry the price of the restrictions, not just the agreement
        self.assertIn("price of the conditional claim", self.s["diagnosis"])

    def test_the_prereg_discloses_that_the_narrowing_is_post_hoc(self):
        text = R.PREREG.read_text("utf-8")
        self.assertIn("post hoc", text)
        self.assertIn("unconditional statement was falsified", text)
        for cid in ("C8", "C9"):
            self.assertIn(cid, text)

    def test_controls_pass_and_are_strings(self):
        self.assertEqual(len(self.s["controls"]), 6)
        for c in self.s["controls"]:
            self.assertTrue(c["ok"], c)
            self.assertIsInstance(c["observed"], str)

    def test_receipt_exists_and_says_supported(self):
        q = sorted((_ROOT / "evidence" / "receipts").glob("*_E13e-ceiling-arrived.json"))
        self.assertTrue(q)
        v = json.loads(q[0].read_text("utf-8"))["verdict"]
        self.assertEqual(v["state"], "PASS")
        self.assertEqual(v["claim_classification"], "supported")
        self.assertTrue(any("arrived" in r for r in v["reasons"]))


if __name__ == "__main__":
    unittest.main()
