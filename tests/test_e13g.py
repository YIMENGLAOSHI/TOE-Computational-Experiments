"""E13g: the rate E13f could not measure - one named node, every sub-step.

E13f froze an instrument qualification, it bit, and the readings were void. Its A1 named the fix and
this protocol is that fix. The result is a second refusal, but a measured one: the tail rate is not
one number, it grades with depth and side from 0.7 to 7.7, and the delayed root 3.926519 is a stratum
the gradient passes through rather than its value.

These tests read evidence/ledgers/E13g_summary.json and reports/PROGRAM_STATUS.md; they never re-run
the simulation except for the default-off probe, which uses a small graph on purpose."""

from __future__ import annotations

import json
import math
import random
import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "ci", _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03d",
           _ROOT / "experiments" / "E13f", _ROOT / "experiments" / "E13g"):
    sys.path.insert(0, str(_p))

import run_e13g as R                                         # noqa: E402
import check_support_numbers as CSN                          # noqa: E402
import run_e03 as E3                                         # noqa: E402
import run_e03d as E3D                                       # noqa: E402

LEDGER = _ROOT / "evidence" / "ledgers" / "E13g_summary.json"
DOC = _ROOT / "reports" / "PROGRAM_STATUS.md"


def _ledger() -> dict:
    return json.loads(LEDGER.read_text("utf-8"))


def _root_by_bisection(rho: float, lam: float, m: int) -> float:
    """Independent of kappa_pred: solve kappa = w*S - lam*exp(kappa) in the continuous equation."""
    wS = R.E13F.W * R.E13F.weight_sum(rho)
    lo, hi = 0.0, wS
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - (wS - lam * math.exp(mid)) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class TestFrozenConstants(unittest.TestCase):
    def test_geometry_and_bars_are_the_preregistered_ones(self):
        self.assertEqual(R.T_END, 14)
        self.assertEqual(R.LAYERS, (4, 5, 6, 7))
        self.assertEqual(R.DISTANCES, (2, 3))
        self.assertEqual((R.W_LO, R.W_HI), (1e-4, 1e-2))
        self.assertEqual(R.BANDS, ((1e-2, 1e-3), (1e-3, 1e-4), (1e-4, 1e-5)))
        self.assertEqual(R.REL, 0.02)
        self.assertEqual(R.SINGLE, 0.05)
        self.assertEqual(R.MIN_STEPS, 20)
        self.assertEqual((R.MIN_TOTAL, R.MIN_BLIND), (8, 2))
        self.assertEqual([c[0] for c in R.CELLS], ["C1", "C12", "C13", "C12p"])

    def test_three_of_four_cells_have_never_run_before(self):
        # C1 is the E13f reference; the other three introduce lam=0.10 or rho=0.20, neither used before
        self.assertEqual(R.REFERENCE, ("C1",))
        self.assertEqual(set(R.NEW), {"C12", "C13", "C12p"})
        lams = {c[2] for c in R.CELLS}
        rhos = {c[1] for c in R.CELLS}
        self.assertIn(0.10, lams)
        self.assertIn(0.20, rhos)

    def test_kappa_pred_is_the_sub_step_root_and_tends_to_the_continuous_one(self):
        """kappa_pred iterates the recursion at the cell's own m, so it sits above the continuous
        root by the discretisation gap (E13f records 0.6-0.8%); at m=256 it must get closer."""
        for cid, rho, lam, m in R.CELLS:
            got = R.E13F.kappa_pred(rho, lam, m)
            want = _root_by_bisection(rho, lam, m)
            self.assertGreater(got, want, cid)
            self.assertLess(got, R.E13F.kappa_delay_free(rho, lam), cid)
            self.assertLess(got / want - 1.0, 0.02, cid)
            if m == 256:
                self.assertLess(abs(got / want - 1.0),
                                abs(R.E13F.kappa_pred(rho, lam, 64) / want - 1.0), cid)


class TestTheProbeIsDefaultOff(unittest.TestCase):
    """The claim the probe must not touch: with track_values absent, every committed number stands."""

    @classmethod
    def setUpClass(cls):
        cls.graph = E3D.build(6, seed=E3.SEED_BASE)
        src, _ = E3D.choose_source(cls.graph, 8)
        cls.src = src
        cls.base = dict(E3D.PARAMS, family="lattice_open_d2", n=cls.graph.n, seed=E3.SEED_BASE,
                        m_substeps=8, rho=0.35, rho_axis=0.0, variant="reference", t_end=8,
                        source=src, anisotropy=True, measure_axes=[0, 1], lambda_leak=0.05)

    def _run(self, extra: dict):
        from toe_cx.causal_model import LocalCausalDAG
        p = dict(self.base, **extra)
        mod = LocalCausalDAG(self.graph)
        st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
        for _ in range(3):
            st = mod.step(st, 1.0)
        return st

    def test_absent_probe_keeps_state_bitwise_and_records_nothing(self):
        plain = self._run({})
        tracked = self._run({"track_values": []})
        self.assertEqual(plain.tracked_values, {})
        self.assertEqual(tracked.tracked_values, {})
        self.assertEqual(list(plain.x), list(tracked.x))

    def test_present_probe_records_every_substep_of_the_named_node_only(self):
        probe = [int(self.src) + 1]
        st = self._run({"track_values": probe})
        self.assertEqual(set(st.tracked_values), set(probe))
        # 3 buckets x 8 sub-steps, and nothing for any other node
        self.assertEqual(len(st.tracked_values[probe[0]]), 3 * 8)


class TestTheVerdictIsInTheLedger(unittest.TestCase):
    def test_judgement_is_fail_because_the_frozen_bars_were_missed(self):
        d = _ledger()
        self.assertEqual(d["judgement"]["state"], "FAIL")
        self.assertEqual(d["judgement"]["classification"], "rejected")
        self.assertEqual(d["judgement"]["failure_type"], "conjecture_wrong")
        c1 = d["claims"]["C1_root"]
        self.assertEqual(c1["total_judged"], 64)
        self.assertGreater(len(c1["missed"]), 0)
        self.assertFalse(c1["pass"])
        self.assertFalse(d["claims"]["S1_single_rate"]["pass"])
        self.assertTrue(d["claims"]["S2_blind_counts"]["pass"])

    def test_every_control_passed_so_the_readings_are_not_void(self):
        d = _ledger()
        self.assertEqual(len(d["controls"]), 5)
        for c in d["controls"]:
            self.assertTrue(c["ok"], c["name"])
            self.assertIsInstance(c["observed"], str)

    def test_the_ledger_quotes_the_pre_registration_on_disk(self):
        from toe_cx.hashing import sha256_file
        d = _ledger()
        self.assertEqual(d["preregistration_sha256"], sha256_file(R.PREREG))

    def test_every_judged_node_has_a_window(self):
        d = _ledger()
        for cid, c in d["cells"].items():
            for key, r in c["rows"].items():
                if not r["judged"]:
                    continue
                self.assertGreaterEqual(r["main"]["steps"], R.MIN_STEPS, f"{cid}/{key}")
                self.assertTrue(all(b is not None for b in r["bands"]), f"{cid}/{key}")


class TestTheRateIsAGradientNotANumber(unittest.TestCase):
    def test_the_readings_span_an_order_of_magnitude(self):
        d = _ledger()
        ks = [r["main"]["kappa"] for c in d["cells"].values() for r in c["rows"].values()
              if r["judged"]]
        self.assertLess(min(ks), 1.0)
        self.assertGreater(max(ks), 6.5)

    def test_depth_and_side_both_move_the_reading(self):
        d = _ledger()

        def band(side: str, layer: int) -> list[float]:
            return [r["main"]["kappa"] for c in d["cells"].values() for k, r in c["rows"].items()
                    if r["judged"] and k[2] == side and k[1] == str(layer)]

        plus4, plus7 = band("+", 4), band("+", 7)
        minus4 = band("-", 4)
        self.assertGreater(sum(plus7) / len(plus7), sum(plus4) / len(plus4))
        self.assertLess(sum(minus4) / len(minus4), sum(plus4) / len(plus4))

    def test_the_prediction_matches_only_a_stratum_of_the_gradient(self):
        d = _ledger()
        hits = sum(1 for c in d["cells"].values() for r in c["rows"].values()
                   if r["judged"] and abs(r["main"]["kappa"] - c["kappa_pred"]) <= 0.2 * c["kappa_pred"])
        self.assertGreater(hits, 0)       # the gradient does pass through it
        self.assertLess(hits, 32)         # but it is not the value of the tail


class TestTheDocumentGateBites(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = DOC.read_text("utf-8")

    def test_the_section_is_clean(self):
        self.assertEqual(CSN.check_tail_rows(self.text), [])

    def test_one_wrong_digit_in_a_reading_is_caught(self):
        bad = self.text.replace("| 5.7805 |", "| 5.7806 |", 1)
        self.assertNotEqual(bad, self.text)
        self.assertTrue(CSN.check_tail_rows(bad))

    def test_a_missing_section_is_caught(self):
        self.assertTrue(CSN.check_tail_rows(self.text.replace("## 4ad.", "## 4zz.")))

    def test_a_row_carrying_another_cells_prediction_is_caught(self):
        bad = self.text.replace("| C12 | 盲 |", "| C1 | 盲 |", 1)
        self.assertNotEqual(bad, self.text)
        self.assertTrue(CSN.check_tail_rows(bad))


if __name__ == "__main__":
    unittest.main()
