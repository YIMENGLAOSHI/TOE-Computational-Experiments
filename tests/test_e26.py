"""E26: two cycles sharing one hub. The readout breaks exactly the way the protocol said it would.

Frozen prediction: the mutual block merges both cycles (size k1+k2-1) and no block of size k1 or k2 appears.
12/12 graphs did exactly that, existence never noticed - so the boundary of the length readout is written.
unittest only (CI runs `unittest discover` without pytest).
"""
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
from experiments.E26 import generators  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFigureEightIsWhatItClaims(unittest.TestCase):

    def test_two_cycles_share_exactly_the_hub(self):
        net, n, meta = generators.figure_eight(3, 5, 98200, closed=True)
        self.assertEqual(n, 8)
        hub = meta["hub"]
        self.assertEqual(meta["cycle_a"][0], hub)
        self.assertEqual(meta["cycle_b"][0], hub)
        self.assertEqual(len(set(meta["cycle_a"]) & set(meta["cycle_b"])), 1)
        self.assertEqual(meta["union_size"], 7)
        # each cycle returns to the hub
        for cyc in (meta["cycle_a"], meta["cycle_b"]):
            self.assertIn(cyc[-1], [u for u, _ in net[0][hub]])

    def test_source_is_pure_and_open_twin_drops_both_returns(self):
        net, n, meta = generators.figure_eight(4, 6, 98400, closed=True)
        self.assertEqual(net[0][0], [])
        net2, _n2, meta2 = generators.figure_eight(4, 6, 98400, closed=False)
        for cyc in (meta2["cycle_a"], meta2["cycle_b"]):
            self.assertNotIn(cyc[-1], [u for u, _ in net2[0][meta2["hub"]]])
        self.assertFalse(dec.decide({str(u): [v for v, _ in net2[0][u]] for u in range(_n2)}, _n2)["has_cycle"])


class TheFrozenVerdictIsPass(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E26_summary.json").read_text("utf-8"))

    def test_state_pass_and_every_claim(self):
        self.assertEqual(self.s["state"], "PASS")
        for k in ("F1", "F2", "F3", "F4", "F5"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_the_block_is_the_union_everywhere(self):
        f2 = self.s["claims"]["F2"]
        self.assertEqual(f2["merged"], 12)
        for d in f2["detail"]:
            self.assertEqual(d["block_sizes"], [d["union_size"]], d["tag"])

    def test_no_block_of_single_cycle_size(self):
        self.assertEqual(self.s["claims"]["F3"]["no_single_cycle_block"], 12)

    def test_existence_is_untouched_by_the_merge(self):
        self.assertEqual(self.s["claims"]["F1"]["detected"], 12)
        self.assertEqual(self.s["claims"]["F5"]["witness_nonempty"], 12)

    def test_prereg_sha_and_controls(self):
        pre = ROOT / "experiments" / "E26" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)


class TheLedgerSaysWhatItLooksLike(unittest.TestCase):

    def test_every_record_has_one_block_of_union_size(self):
        recs = json.loads((LED / "E26_raw.json").read_text("utf-8"))["records"]
        self.assertEqual(len(recs), 12)
        for r in recs:
            self.assertEqual(len(r["blocks"]), 1, r["tag"])
            self.assertEqual(r["blocks"][0]["size"], r["union_size"], r["tag"])
            full = r["union_size"] * (r["union_size"] - 1) // 2
            self.assertLessEqual(r["blocks"][0]["n_pairs"], full, r["tag"])
            # two of the four (4,6) graphs keep only 27 of 36 pairs - recorded, not hidden
            if r["tag"] == "FIG-46-1":
                self.assertEqual(r["blocks"][0]["n_pairs"], full)
            if r["tag"] == "FIG-46-0":
                self.assertEqual(r["blocks"][0]["n_pairs"], 27)

    def test_gate_stays_label_blind(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        for banned in ("hub", "cycle_a", "cycle_b", "union"):
            self.assertNotIn(banned, names, banned)


if __name__ == "__main__":
    unittest.main()
