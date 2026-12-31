"""E22: the same gate, out of sample, on a family it has never seen (torus grid, L-1 disjoint L-cycles).

Frozen answer: FAIL - because V2 asked for a complete block *partition*, which the loop response does
not give everywhere. What survives out of sample is existence (V1), the pinned-source asymmetry (V2b),
the cyclic order (V3), and no false positives on the acyclic twin (V4). The post-hoc file records that
the cycle length is still readable if one reads it as a block size rather than as a partition.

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
from experiments.E22 import generators  # noqa: E402

LED = ROOT / "evidence" / "ledgers"


class TheFamilyIsWhatItClaimsToBe(unittest.TestCase):

    def test_rows_wrap_and_columns_do_not(self):
        (par, _w, _lam, src), n, meta = generators.grid_ring(5, 59100 + 500, closed=True)
        self.assertEqual(n, 25)
        self.assertEqual(src, {0: generators.SRC_VALUE})
        # node 0 is the pure source (E19 convention): it has no incoming edges at all, so row 0's
        # wrap edge does not exist and row 0 is a chain, not a cycle
        self.assertEqual(par[0], [])
        for i in range(1, 5):
            row = range(i * 5, i * 5 + 5)
            for j, v in enumerate(row):
                nxt = row[(j + 1) % 5]
                self.assertIn(v, [u for u, _ in par[nxt]], "row edge missing %d->%d" % (v, nxt))
        for j in range(1, 5):
            self.assertIn(j - 1, [u for u, _ in par[j]], "row 0 chain edge missing")
        # no upward column edge: a node in row i never takes anything from row i+1
        for i in range(4):
            for j in range(5):
                self.assertNotIn((i + 1) * 5 + j, [u for u, _ in par[i * 5 + j]])

    def test_source_has_no_incoming_edges_and_open_twin_has_no_wrap(self):
        (par, _w, _lam, _src), n, _meta = generators.grid_ring(4, 69200, closed=False)
        self.assertEqual(par[0], [])
        self.assertNotIn(3, [u for u, _ in par[4]])       # 3 -> 4 would be a wrap edge
        self.assertEqual(len([u for u, _ in par[4]]), 1)  # only 0 -> 4 remains

    def test_every_ring_graph_holds_L_minus_one_planted_cycles(self):
        for tag, (net, n), meta in generators.cases("RING"):
            par = net[0]
            for row in meta["row_cycles"]:
                for j, v in enumerate(row):
                    self.assertIn(v, [u for u, _ in par[row[(j + 1) % len(row)]]], tag)


class TheGateNeverSeesALabel(unittest.TestCase):

    def test_decide_takes_the_matrix_and_a_count_only(self):
        sig = inspect.signature(dec.decide)
        self.assertEqual(list(sig.parameters), ["M", "n"])
        tree = ast.parse(inspect.getsource(dec))
        names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
        for banned in ("planted", "true_cycles", "sccs", "meta", "cyc_nk"):
            self.assertNotIn(banned, names, "decide must not read labels: %s" % banned)

    def test_the_packaged_procedure_on_hand_made_matrices(self):
        triangle = {"0": [1, 2], "1": [0, 2], "2": [0, 1]}
        d = dec.decide(triangle, 3)
        self.assertTrue(d["has_cycle"])
        self.assertEqual([(b["size"], b["n_pairs"]) for b in d["blocks"]], [(3, 3)])
        self.assertEqual(dec.cycle_size(d["blocks"][0]), 3.0)
        chain = {"0": [1], "1": [2]}
        self.assertFalse(dec.decide(chain, 3)["has_cycle"])
        square = {"0": [1], "1": [2], "2": [3], "3": [0]}
        d = dec.decide(square, 4)
        self.assertEqual(len(d["witness"]), 4 + 1)      # 4-cycle closed back to the start
        # an asymmetric pair is not a loop: one direction only
        self.assertFalse(dec.decide({"0": [1], "1": []}, 2)["has_cycle"])


class TheFrozenVerdictIsFailAndThatIsRecorded(unittest.TestCase):

    def setUp(self):
        self.s = json.loads((LED / "E22_summary.json").read_text("utf-8"))

    def test_state_is_fail_and_v2_is_the_reason(self):
        self.assertEqual(self.s["state"], "FAIL")
        self.assertFalse(self.s["claims"]["V2"]["pass"])
        for k in ("V1", "V2b", "V3", "V4"):
            self.assertTrue(self.s["claims"][k]["pass"], k)

    def test_the_surviving_numbers(self):
        self.assertEqual(self.s["claims"]["V1"]["detected"], 1.0)
        self.assertEqual(self.s["claims"]["V2b"]["row0_zero_pairs"], 12)
        self.assertGreaterEqual(self.s["claims"]["V3"]["order_ok"], 10)
        self.assertEqual(self.s["claims"]["V4"]["open_acyclic"], 12)
        self.assertEqual(self.s["families"], {"RING": 12, "OPEN": 12})

    def test_prereg_sha_and_controls(self):
        pre = ROOT / "experiments" / "E22" / "PREREGISTRATION.md"
        self.assertEqual(self.s["prereg_sha256"], hashlib.sha256(pre.read_bytes()).hexdigest())
        for c in ("C1_coverage", "C2_null_kick", "C3_prereg", "C5_determinism",
                  "C6_ledger_selfconsistent"):
            self.assertTrue(self.s["controls"][c]["ok"], c)

    def test_the_ledger_can_be_recomputed_from_the_stored_deltas(self):
        recs = json.loads((LED / "E22_raw.json").read_text("utf-8"))["records"]
        theta = self.s["theta"]
        for r in recs[:3]:
            M = {int(u): {int(v) for v, x in vs.items() if x >= theta}
                 for u, vs in r["deltas"].items()}
            self.assertEqual(M, {int(u): set(vs) for u, vs in r["M"].items()}, r["tag"])
            self.assertEqual(dec.decide({str(u): sorted(v) for u, v in M.items()}, r["n"])["has_cycle"],
                             r["decide"]["has_cycle"])


class ThePostHocIsMarkedAsSuch(unittest.TestCase):

    def test_posthoc_is_flagged_and_reports_all_three_readouts(self):
        p = json.loads((LED / "E22_posthoc.json").read_text("utf-8"))
        self.assertFalse(p["preregistered"])
        s = p["summary"]
        self.assertEqual(s["strict_blocks_correct"], 3)
        self.assertEqual(s["modal_block_correct"], 12)
        self.assertEqual(s["largest_block_correct"], 12)
        self.assertEqual(s["rows_total"], 48)
        self.assertEqual(s["rows_complete"], 35)

    def test_the_single_cycle_family_is_the_difference(self):
        # E19 had one cycle per graph and 60/60 complete pair sets; here the holes appear only once
        # several disjoint cycles share the same downstream network.
        e19 = json.loads((LED / "E19_summary.json").read_text("utf-8"))
        self.assertEqual(e19["claims"]["P2"]["tp_planted"], 1.0)
        self.assertEqual(e19["claims"]["P2"]["n"], 60)


if __name__ == "__main__":
    unittest.main()
