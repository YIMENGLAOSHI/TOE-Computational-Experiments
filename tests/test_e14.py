"""E14/E14b: the driven tail is the local coefficient b_d, not the coupled root kappa.

E14 froze a window prediction on a one-dimensional chain, judged FAIL (an instrument control encoded
the hypothesis under test, so a theory error was filed as an instrument error), and left a reading
that mattered more than its verdict: C_hi's deep layers read 6.383 against a local coefficient 6.345
and a coupled root 3.901. E14b froze the local-rate hypothesis with a coverage rule for T and six
controls, none of which depends on the claim, and passed.

These tests read the two ledgers, the receipt and §4ae; they re-run only the cheap default-off probe.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "ci", _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E14", _ROOT / "experiments" / "E14b"):
    sys.path.insert(0, str(_p))

import run_e14b as R                                          # noqa: E402
import check_support_numbers as CSN                           # noqa: E402
from toe_cx.hashing import sha256_file                        # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E14b_summary.json"
LEDGER_E14 = _ROOT / "evidence" / "ledgers" / "E14_summary.json"
DOC = _ROOT / "reports" / "PROGRAM_STATUS.md"
PREREG = _ROOT / "experiments" / "E14b" / "PREREGISTRATION.md"
RECEIPTS = _ROOT / "evidence" / "receipts"


class TestPreregIsFrozen(unittest.TestCase):
    def test_the_contract_hash_is_the_prereg_on_disk(self):
        led = json.loads(LEDGER.read_text("utf-8"))
        self.assertEqual(led["preregistration_sha256"], sha256_file(PREREG))

    def test_the_hypothesis_was_computed_before_the_run(self):
        """b_d is a steady recursion, not a fit: recomputing it must reproduce the ledger."""
        led = json.loads(LEDGER.read_text("utf-8"))
        for cid, w, lam in R.CELLS:
            xs = R.steady_profile(w, lam, R.N_LAYERS)
            stored = led["b"][cid]["x_star"]
            self.assertEqual(len(stored), len(xs))
            for a, b in zip(xs, stored):
                self.assertAlmostEqual(a, b, places=12)
            for d in range(1, R.N_LAYERS):
                self.assertAlmostEqual(led["b"][cid]["b"][str(d)], w * xs[d - 1] + lam, places=12)
                self.assertAlmostEqual(led["b"][cid]["b"][str(d)], lam / (1.0 - xs[d]), places=12)


class TestCoverage(unittest.TestCase):
    def test_every_judged_layer_ends_on_its_asymptote(self):
        led = json.loads(LEDGER.read_text("utf-8"))
        for cid, c in led["cells"].items():
            self.assertTrue(c["coverage_ok"], cid)
            self.assertLessEqual(c["coverage_worst"], R.COVER, cid)

    def test_a_run_that_judges_nothing_is_not_covered(self):
        """The vacuous pass found in the probe run: no judged rows must read as 'not covered'."""
        empty = {"rows": {d: {"judged": False} for d in range(1, R.N_LAYERS)}}
        ok, worst = R.coverage(empty, [1.0] * R.N_LAYERS)
        self.assertFalse(ok)
        self.assertEqual(worst, float("inf"))

    def test_T_was_measured_not_inherited(self):
        led = json.loads(LEDGER.read_text("utf-8"))
        self.assertEqual(led["T_used"]["C_lo"], 36)
        self.assertEqual(led["T_used"]["C_hi"], 16)


class TestClaims(unittest.TestCase):
    def setUp(self):
        self.led = json.loads(LEDGER.read_text("utf-8"))

    def test_the_three_claims_pass_and_are_judged_independently(self):
        self.assertEqual(self.led["states"], {"H1": "PASS", "H2": "PASS", "H3": "PASS"})

    def test_no_layer_is_outside_the_twelve_layers_read(self):
        for cid, c in self.led["cells"].items():
            judged = [d for d, r in c["rows"].items() if r["judged"]]
            self.assertEqual(len(judged), 12, cid)

    def test_each_layer_sits_closer_to_b_than_to_kappa(self):
        for cid, c in self.led["cells"].items():
            for d, r in c["rows"].items():
                b = self.led["b"][cid]["b"][d]
                self.assertLess(abs(r["kappa"] - b), abs(r["kappa"] - c["kappa_pred"]),
                                "%s d=%s" % (cid, d))
                self.assertLessEqual(abs(r["kappa"] - b) / b, R.REL, "%s d=%s" % (cid, d))
                self.assertGreaterEqual(r["kappa"] / c["kappa_pred"], R.KAPPA_FLOOR,
                                        "%s d=%s" % (cid, d))

    def test_the_verdict_is_supported(self):
        self.assertEqual(self.led["judgement"]["state"], "PASS")
        self.assertEqual(self.led["judgement"]["classification"], "supported")

    def test_six_controls_pass_and_none_depends_on_the_claim(self):
        names = [c["name"] for c in self.led["controls"]]
        self.assertEqual(len(names), 6)
        self.assertTrue(all(c["ok"] for c in self.led["controls"]))
        for n in names:
            self.assertNotIn("asymptote", n)


class TestReceipt(unittest.TestCase):
    def test_the_receipt_exists_and_is_a_pass(self):
        paths = sorted(RECEIPTS.glob("*E14b-local-rate.json"))
        self.assertEqual(len(paths), 1)
        rec = json.loads(paths[0].read_text("utf-8"))
        self.assertEqual(rec["verdict"]["state"], "PASS")
        self.assertIsNone(rec["verdict"]["failure_type"])

    def test_e14_kept_its_fail_and_its_failure_type(self):
        paths = sorted(RECEIPTS.glob("*E14-chain-gradient-control.json"))
        self.assertEqual(len(paths), 1)
        rec = json.loads(paths[0].read_text("utf-8"))
        self.assertEqual(rec["verdict"]["state"], "FAIL")
        self.assertEqual(rec["verdict"]["failure_type"], "tool_wrong")
        self.assertTrue(any("the_deep_end_sits_on_the_asymptote" in r
                            for r in rec["verdict"]["reasons"]), rec["verdict"]["reasons"])


class TestDocument(unittest.TestCase):
    def test_section_4ae_explains_the_local_rate_and_scans_clean(self):
        text = DOC.read_text("utf-8")
        self.assertIn(CSN.SECTION_AE, text)
        self.assertEqual(CSN.check_local_rate_rows(text), [])

    def test_the_document_says_kappa_was_the_wrong_target(self):
        text = DOC.read_text("utf-8")
        s = text.index(CSN.SECTION_AE)
        e = text.index("\n## ", s + 10)
        body = text[s:e]
        self.assertIn("b_d", body)
        self.assertIn("kappa", body.replace("$\\kappa$", "kappa"))
        self.assertIn("2\\%", body)


class TestProbeDefaultOff(unittest.TestCase):
    def test_a_run_without_the_probe_is_bit_identical(self):
        on = R.E14.run_cell("probe_on", 0.9, 0.10, 4)
        off = R.E14.run_cell("probe_off", 0.9, 0.10, 4, probe=False)
        self.assertEqual(on["x_final"], off["x_final"])


if __name__ == "__main__":
    unittest.main()
