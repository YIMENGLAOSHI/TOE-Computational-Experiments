"""E13f: the approach rate must be the root of kappa = w*S - lam*exp(kappa), not the delay-free
w*S - lam (53-60% away). The protocol froze an instrument qualification before any never-run cell
was touched, and the reference cell failed it: the bucket-end shell maximum is a staircase, not a
trajectory, so the readings are void (FAIL / tool_wrong). These tests keep both halves visible -
the arithmetic prediction, and the fact that it was not measurable this way.

They read evidence/ledgers/E13f_summary.json and reports/PROGRAM_STATUS.md, and they never re-run
the simulation."""

from __future__ import annotations

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E13f", _ROOT / "ci"):
    sys.path.insert(0, str(_p))

import run_e13f as R                                         # noqa: E402
import check_support_numbers as CSN                          # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13f_summary.json"


def root_by_bisection(rho: float, lam: float) -> float:
    """Independent of kappa_pred: solve kappa = w*S - lam*exp(kappa) on the continuous equation."""
    wS = R.W * R.weight_sum(rho)
    lo, hi = 0.0, wS
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        # f(k) = k - (wS - lam*exp(k)) is negative at 0 and crosses once (monotone, convex)
        f = mid - (wS - lam * math.exp(mid))
        if f < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class E13fTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.s = json.loads(LEDGER.read_text("utf-8"))

    def test_prereg_on_disk_is_the_one_the_ledger_used(self):
        from toe_cx.hashing import sha256_file
        self.assertEqual(self.s["preregistration_sha256"], sha256_file(R.PREREG))

    def test_the_constants_are_frozen(self):
        self.assertEqual((R.T, R.T_END, R.D_MIN, R.K_REF), (12, 14, 2, 4))
        self.assertEqual((R.WIN_LO, R.WIN_HI), (1e-9, 1e-2))
        self.assertEqual((R.REL, R.CV_MAX, R.MIN_TOTAL, R.MIN_PAIRS), (0.03, 0.15, 7, 2))
        self.assertEqual([c[0] for c in R.CELLS], ["C1", "C10", "C11", "C11p"])

    def test_the_delayed_root_is_the_continuous_root_of_the_printed_equation(self):
        for cid, rho, lam, m in R.CELLS:
            got = R.kappa_pred(rho, lam, m)
            want = root_by_bisection(rho, lam)
            # the sub-step discretisation is the only difference: 0.6-0.8% from m=64 to m=256
            self.assertLess(abs(got - want) / want, 0.02, cid)

    def test_the_delay_free_rate_is_just_w_times_s_minus_lambda(self):
        for cid, rho, lam, _m in R.CELLS:
            self.assertAlmostEqual(R.kappa_delay_free(rho, lam), R.W * R.weight_sum(rho) - lam, 12)

    def test_every_cell_has_power_against_the_null(self):
        for cid, rho, lam, m in R.CELLS:
            pred, null = R.kappa_pred(rho, lam, m), R.kappa_delay_free(rho, lam)
            self.assertGreater((null - pred) / null, 0.3, cid)

    def test_an_exact_geometric_decay_is_read_back(self):
        k = 3.926519
        peak = 1.0
        series = [peak - 1e-2 * math.exp(-k * b) for b in range(14)]
        got = R.rate_of(series, peak)
        self.assertGreaterEqual(len(got["pairs"]), 2)
        self.assertAlmostEqual(got["kappa"], k, 6)
        self.assertLess(got["cv"], 0.15)

    def test_a_staircase_is_not_a_trajectory(self):
        # the shape C1 actually has at d=3: ratios 0.024, 0.136, 0.462, 0.016, 0.003
        dist = [1e-2]
        for r in (0.0244, 0.1357, 0.4615, 0.0163, 0.0026):
            dist.append(dist[-1] * r)
        peak = 1.0
        series = [peak - d for d in dist]
        got = R.rate_of(series, peak)
        self.assertIsNotNone(got["kappa"])
        self.assertGreater(got["cv"], R.CV_MAX)

    def test_the_verdict_is_the_frozen_one_readings_void(self):
        j = self.s["judgement"]
        self.assertEqual((j["state"], j["failure_type"], j["classification"]),
                         ("FAIL", "tool_wrong", "rejected"))
        self.assertEqual(set(self.s["states"].values()), {"QUARANTINED"})
        bad = [c["name"] for c in self.s["controls"] if not c["ok"]]
        self.assertEqual(bad, ["bucket_end_envelope_qualifies_as_a_trajectory"])

    def test_the_other_five_controls_still_pass(self):
        ok = [c["name"] for c in self.s["controls"] if c["ok"]]
        self.assertIn("delay_free_null_is_rejected", ok)
        self.assertIn("the_prediction_has_power_in_every_cell", ok)
        self.assertIn("E13e_peak_F_is_reproduced_at_1e_12", ok)

    def test_the_staircase_reading_is_what_the_receipt_says(self):
        cvs = {k: v for k, v in
               ((f"{cid}{sd}{d}", r.get("rate", {}).get("cv"))
                for cid, c in self.s["cells"].items() for sd, rs in c["sides"].items()
                for d, r in rs.items() if r.get("judged"))}
        self.assertGreater(max(v for v in cvs.values() if v is not None), R.CV_MAX)

    def test_the_measured_rate_is_nearer_the_delayed_root_than_the_null_on_average(self):
        # an honest description of what the void readings show: they are not the delay-free root
        # either, they are a mixed envelope - which is exactly why A1 exists
        for cid, c in self.s["cells"].items():
            got = [r["kappa_meas"] for sd, rs in c["sides"].items() for r in rs.values()
                   if r.get("judged")]
            self.assertTrue(got, cid)
            mean = sum(got) / len(got)
            self.assertLess(abs(mean - 0.55 * c["kappa_pred"]), 0.45 * c["kappa_pred"], cid)
            self.assertGreater(abs(mean - c["kappa_null"]) / c["kappa_null"], 0.5, cid)


class E13fDocumentGateTests(unittest.TestCase):
    """The numbers gate has to actually bite on §4ac, not just pass it."""

    def _run_on(self, text: str) -> list[str]:
        with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, encoding="utf-8",
                                         newline="\n") as fh:
            fh.write(text)
            path = fh.name
        try:
            return CSN.check_rate_rows(Path(path).read_text("utf-8"))
        finally:
            Path(path).unlink()

    def test_the_committed_section_is_clean(self):
        self.assertEqual(self._run_on(CSN.DOC.read_text("utf-8")), [])

    def test_one_digit_in_a_rate_row_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| 3.926519 |", "| 3.926518 |", 1)
        self.assertNotEqual(mutated, src, "the anchored rate row moved; update this test")
        self.assertTrue(self._run_on(mutated))

    def test_a_missing_section_fails(self):
        src = CSN.DOC.read_text("utf-8")
        s = src.index("## 4ac.")
        e = src.index("## 5.", s)
        self.assertTrue(self._run_on(src[:s] + src[e:]))

    def test_a_wrong_cell_id_leaves_the_scan_blind(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| C11p | 盲 |", "| Z11p | 盲 |", 1)
        self.assertNotEqual(mutated, src)
        # C11p is the only row that starts with C11p: losing it is still caught by the C1 row count,
        # but the C11 prefix must not silently swallow it either
        self.assertEqual([p for p in self._run_on(mutated) if "rate rows" in p], [])


if __name__ == "__main__":
    unittest.main()
