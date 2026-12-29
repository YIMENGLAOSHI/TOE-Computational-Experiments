"""E10a's guards: the reconciliation may not drift, and its verdict may not be read two ways.

The protocol is pure analysis over two committed artifacts, so the failure mode it needs guarding
against is not numerical - it is *interpretive*: a reader seeing kappa=0 could conclude "time
quantisation was measured and excluded", when in fact the arrivals already sit on the integrator
grid and the test had no leverage at all. That sentence is in the ledger, and these tests keep it
there.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E10a"))

import run_e10a as E10A                                      # noqa: E402


class TestE10aLedger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = ROOT / "evidence" / "ledgers" / "E10a_summary.json"
        cls.have = p.exists()
        cls.d = json.loads(p.read_text("utf-8")) if cls.have else {}

    def test_prereg_is_frozen_and_named_in_the_ledger(self):
        if not self.have:
            self.skipTest("E10a ledger not present")
        pre = ROOT / "experiments" / "E10a" / "PREREGISTRATION.md"
        self.assertTrue(pre.exists())
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.d["preregistration_sha256"], sha256_file(pre))

    def test_lattice_is_discrete_and_the_reading_sits_inside_a_gap(self):
        if not self.have:
            self.skipTest("E10a ledger not present")
        s1 = self.d["claims"]["S1"]
        self.assertTrue(s1["strictly_inside"], s1)
        self.assertGreaterEqual(s1["gap"], E10A.LATTICE_STEP_MIN)
        self.assertTrue(s1["pass"])

    def test_ladder_is_reproducible_within_a_rung_pair(self):
        """Two instruments can only be called one quantity if one of them is steady in its own m."""
        if not self.have:
            self.skipTest("E10a ledger not present")
        shared = self.d["lattice_shared_pair"]
        self.assertTrue(shared["identical"], shared)
        self.assertEqual(shared["wander"], 0.0)

    def test_zero_kappa_is_declared_as_no_leverage(self):
        """The sentence that stops '0' from being read as 'quantisation excluded by measurement'."""
        if not self.have:
            self.skipTest("E10a ledger not present")
        s3 = self.d["claims"]["S3"]
        self.assertTrue(s3["pass"])
        self.assertTrue(s3["leverage"].startswith("none"), s3["leverage"])
        self.assertTrue(all(v["already_on_grid"] for v in self.d["snapped"].values()))

    def test_verdict_agrees_with_the_three_claims(self):
        if not self.have:
            self.skipTest("E10a ledger not present")
        st = [m["verdict"] for m in self.d["metrics"]]
        expect = "FAIL" if "FAIL" in st else ("INCONCLUSIVE" if "INCONCLUSIVE" in st else "PASS")
        self.assertEqual(self.d["judgement"]["state"], expect)
        self.assertEqual(self.d["judgement"]["classification"],
                         "supported" if expect == "PASS" else
                         ("inconclusive" if expect == "INCONCLUSIVE" else "rejected"))

    def test_link_check_reproduces_the_committed_e08_numbers(self):
        if not self.have:
            self.skipTest("E10a ledger not present")
        for k, v in self.d["link_check"].items():
            self.assertLessEqual(v["abs_diff"], 1e-9,
                                 f"{k}: refit {v['refit']} vs committed {v['committed']}")


class TestE10aRecompute(unittest.TestCase):
    def test_refit_matches_the_committed_readings_bit_for_bit(self):
        """Re-runs the frozen fit on the committed arrivals: no new numbers, no new band."""
        summary = E10A.run()
        self.assertNotIn("quarantined", summary)
        for k, v in summary["link_check"].items():
            self.assertLessEqual(v["abs_diff"], 1e-9, k)
        self.assertEqual(summary["lattice_shared_pair"]["wander"], 0.0)

    def test_band_and_rung_pair_are_the_frozen_ones(self):
        self.assertEqual(E10A.BAND, (12, 24))
        self.assertEqual(E10A.RUNGS, (256, 512))


if __name__ == "__main__":
    unittest.main()
