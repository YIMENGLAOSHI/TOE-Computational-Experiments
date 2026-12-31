"""E23: per-segment cycle length read out exactly (40/40), and my own negative prediction falsified.

Frozen verdict FAIL, but not because the readout failed: W1/W2/W3/W5 all pass. W4 was a negative
prediction I wrote ("the whole mutual graph must NOT partition into complete blocks, <=6/12") and the
data says 12/12 do. That kills the attribution I gave for E22's holes, which is recorded as a retraction.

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
from experiments.E23 import generators, run_e23  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFamilyIsWhatItClaimsToBe(unittest.TestCase):

    def test_segments_are_unequal_cycles_chained_by_one_edge(self):
        (par, _w, _lam, src), n, meta = generators.segments_chain((3, 4, 5), 73100, closed=True)
        self.assertEqual(n, 13)
        self.assertEqual(src, {0: generators.SRC_VALUE})
        self.assertEqual([len(s) for s in meta["segments"]], [3, 4, 5])
        for seg in meta["segments"]:
            k = len(seg)
            for j, v in enumerate(seg):
                self.assertIn(v, [u for u, _ in par[seg[(j + 1) % k]]])
        # segment hops are single forward edges, and the source has no in-edges at all
        self.assertEqual(par[0], [])
        for a, b in zip(meta["segments"], meta["segments"][1:]):
            hops = [u for u, _ in par[b[0]] if u in a]
            self.assertEqual(hops, [a[-1]])

    def test_open_twin_breaks_every_wrap_edge(self):
        (par, _w, _lam, _src), n, meta = generators.segments_chain((3, 4, 5), 83100, closed=False)
        self.assertEqual(n, 13)
        for seg in meta["segments"]:
            self.assertNotIn(seg[-1], [u for u, _ in par[seg[0]]])
        self.assertFalse(dec.decide({str(u): [v for v, _ in par[u]] for u in range(n)}, n)["has_cycle"])

    def test_length_sets_are_all_unequal_within_a_graph(self):
        for lengths in generators.LENGTH_SETS:
            self.assertEqual(len(set(lengths)), len(lengths), lengths)


class TheDeciderIsStillLabelBlind(unittest.TestCase):

    def test_decide_source_mentions_no_construction_terms(self):
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        for banned in ("segments", "lengths", "meta", "planted", "true_cycles"):
            self.assertNotIn(banned, names, banned)


class TheFrozenVerdictIsFailAndThatIsRecorded(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E23_summary.json").read_text("utf-8"))

    def test_the_readout_passed_and_w4_is_the_failure(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["W4"]["pass"])
        for k in ("W1", "W2", "W3", "W5"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_every_segment_was_read_exactly(self):
        w3 = self.s["claims"]["W3"]
        self.assertEqual(w3["per_segment"], 40)
        self.assertEqual(w3["segments_total"], 40)
        self.assertEqual(w3["all_segments_right"], 12)
        for d in w3["detail"]:
            self.assertEqual([a for a, _ in d["read"]], d["lengths"])
            self.assertTrue(all(a == b for a, b in d["read"]), d)

    def test_w4_reports_twelve_not_six(self):
        self.assertEqual(self.s["claims"]["W4"]["strict_partition_graphs"], 12)
        self.assertEqual(self.s["claims"]["W4"]["claim"], "<=6")

    def test_controls_and_prereg_sha(self):
        pre = ROOT / "experiments" / "E23" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C4_gate_no_labels",
                  "C5_determinism", "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_ledger_recomputes_from_stored_deltas(self):
        recs = json.loads((LED / "E23_raw.json").read_text("utf-8"))["records"]
        theta = self.s["theta"]
        for r in recs[:3]:
            M = {int(u): {int(v) for v, x in vs.items() if x >= theta}
                 for u, vs in r["deltas"].items()}
            self.assertEqual(M, {int(u): set(vs) for u, vs in r["M"].items()}, r["tag"])

    def test_blocks_are_matched_to_segments_by_containment_only(self):
        recs = json.loads((LED / "E23_raw.json").read_text("utf-8"))["records"]
        seg_recs = [r for r in recs if r["tag"].startswith("SEG")]
        self.assertEqual(len(seg_recs), 12)
        for r in seg_recs:
            self.assertEqual(len(r["per_segment"]), len(r["lengths"]))
            self.assertEqual(r["stray_blocks"], [], r["tag"])
            for s in r["per_segment"]:
                self.assertTrue(set(s["nodes"]) <= set(s["segment"]))


class TheRetractionIsRecorded(unittest.TestCase):

    def test_receipts_states_the_withdrawn_attribution(self):
        body = (ROOT / "reports" / "E23_receipts.md").read_text("utf-8")
        self.assertIn("撤回", body)
        self.assertIn("40/40", body)
        self.assertIn("E24", body)

    def test_run_e23_does_not_touch_earlier_ledgers(self):
        tree = ast.parse(inspect.getsource(run_e23))
        src = inspect.getsource(run_e23)
        for banned in ("E22_summary.json", "E22_raw.json", "E19_raw.json", "E21"):
            self.assertNotIn(banned, src, banned)


if __name__ == "__main__":
    unittest.main()
