"""E28: existence costs 2-5 kicks, independent of ring size. Pins the distribution and the PASS verdict."""
from __future__ import annotations

import ast
import hashlib
import inspect
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E22 import decide as dec  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheVerdictIsPass(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E28_summary.json").read_text("utf-8"))

    def test_state_and_every_claim(self):
        self.assertEqual(self.s["state"], "PASS")
        for k in ("R1", "R2", "R3", "R4", "R5", "R6"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_prereg_sha_and_source_sha(self):
        pre = ROOT / "experiments" / "E28" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        src = LED / "E27_raw.json"
        self.assertEqual(self.s["source_sha256"], hashlib.sha256(src.read_bytes()).hexdigest())

    def test_controls(self):
        for c in ("C1_ledger", "C2_induced_consistency", "C3_prereg", "C4_gate_no_labels",
                  "C5_recompute", "C6_audit_movers", "C7_cost"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class TheDistributionIsSmallAndFlat(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E28_summary.json").read_text("utf-8"))
        self.seg = [r for r in self.s["rows"] if r["kind"] == "SEG"]
        self.cha = [r for r in self.s["rows"] if r["kind"] == "CHAIN"]

    def test_every_cyclic_graph_is_detected_in_every_order(self):
        for r in self.seg:
            self.assertEqual(r["detected"], 200, r["tag"])
            self.assertEqual(r["undetected"], 0, r["tag"])

    def test_never_above_five_and_never_below_two(self):
        for r in self.seg:
            self.assertGreaterEqual(r["min_m"], 2, r["tag"])
            self.assertLessEqual(r["max_m"], 5, r["tag"])

    def test_median_is_three_everywhere(self):
        for r in self.seg:
            self.assertEqual(r["median_m"], 3, r["tag"])

    def test_two_is_reachable_on_every_graph(self):
        # >=27% of orders needed only two kicks, including on the k_min=4 graphs
        for r in self.seg:
            self.assertGreater(r["hist"].get("2", 0), 0, r["tag"])

    def test_twins_never_detect(self):
        for r in self.cha:
            self.assertEqual(r["detected"], 0, r["tag"])

    def test_gate_stays_label_blind(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("lengths", "segment", "k_min", "order"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
