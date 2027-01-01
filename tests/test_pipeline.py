"""End-to-end pipeline test: contract -> cells -> controls -> verdicts -> receipts -> gate.

Runs a reduced matrix into a temp directory so the CI job proves the whole chain, including
that a receipt refuses to be written when the pre-registration file is tampered with.
"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E01"))

import run_e01                                        # noqa: E402
from toe_cx.evidence import EvidenceAdapter           # noqa: E402


class TestPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        (cls.tmp / "evidence" / "receipts").mkdir(parents=True)
        (cls.tmp / "data").mkdir(parents=True)
        cls.contract = run_e01.make_contract()
        cells = {}
        for fam in ("lattice_dag_d1", "sprinkling_d1", "sprinkling_d1|empty",
                    "sprinkling_d1|degree_preserving"):
            cells[(fam, 64)] = run_e01.eval_cell(fam, 64)
        cls.cells = cells
        cls.controls = run_e01.run_controls(n=64)
        cls.judg = run_e01.judge(cells, cls.controls)
        cls.res = run_e01.write_artifacts(cls.contract, cells, cls.judg, cls.controls, cls.tmp)

    def test_contract_is_valid_and_frozen(self):
        self.assertEqual(self.contract.validate(), [])
        self.assertTrue(self.contract.prereg_matches_disk())

    def test_every_cell_wrote_a_receipt(self):
        wrote = list((self.tmp / "evidence" / "receipts").glob("*.json"))
        receipts = [p for p in wrote if not p.name.endswith(".contract.json")]
        self.assertEqual(len(receipts), len(self.cells))

    def test_receipts_validate_against_schema(self):
        from toe_cx.contract import RECEIPT_SCHEMA
        from toe_cx.schema_validator import validate
        for p in (self.tmp / "evidence" / "receipts").glob("*.json"):
            if p.name.endswith(".contract.json"):
                continue
            self.assertEqual(validate(json.loads(p.read_text("utf-8")), RECEIPT_SCHEMA), [],
                             p.name)

    def test_cone_metrics_are_zero_in_reference_cells(self):
        for (fam, n), c in self.cells.items():
            if "empty" in fam:
                continue
            self.assertEqual(c["max_violation_rate"], 0.0, fam)
            self.assertEqual(c["max_premature_rate"], 0.0, fam)

    def test_negative_control_fired_and_is_recorded(self):
        self.assertTrue(self.controls["inplace_broken"]["fired"])
        self.assertTrue(self.controls["empty_graph"]["pass"])
        rec = json.loads(next(p for p in (self.tmp / "evidence" / "receipts").glob("*.json")
                              if not p.name.endswith(".contract.json")).read_text("utf-8"))
        names = {c["name"]: c["ok"] for c in rec["controls"]["negative_controls"]}
        self.assertTrue(names["inplace_broken_fires_cone_test"])
        self.assertTrue(names["empty_graph_no_propagation"])

    def test_grade_ceiling_is_numeric_level(self):
        ev = EvidenceAdapter(self.contract)
        self.assertEqual(ev.grade_ceiling()[0], "E4_local_numeric")

    def test_rewritten_receipt_supersedes_instead_of_clobbering(self):
        """Ledger discipline (plan 4.4): a changed re-emission must never destroy history.
        The prior version moves to superseded/ and the new one records its sequence number."""
        d = self.tmp / "evidence" / "receipts"
        path = next(p for p in d.glob("*.json") if not p.name.endswith(".contract.json"))
        prior = json.loads(path.read_text("utf-8"))
        tampered = json.loads(json.dumps(prior))
        tampered["metrics"][0]["value"] = -999.0
        EvidenceAdapter(self.contract, falsified_dir=self.tmp / "FALSIFIED_CLAIMS",
                         negative_ledger=self.tmp / "evidence" / "ledgers" / "neg.jsonl"
                         ).write_receipt(tampered, out_dir=d)
        new = json.loads(path.read_text("utf-8"))
        sup = list((d / "superseded").glob("*.json"))
        self.assertTrue(sup, "no archived version written")
        self.assertEqual(json.loads(sup[0].read_text("utf-8"))["metrics"][0]["value"],
                          prior["metrics"][0]["value"], "archived version was altered")
        self.assertGreaterEqual(new.get("supersedes_seq", 0), 1)
        self.assertEqual(new["metrics"][0]["value"], -999.0)


    def test_prereg_tampering_blocks_new_receipts(self):
        """Thresholds may not move after the run: a changed pre-registration must make the
        adapter refuse the receipt, not merely warn."""
        pre = ROOT / "experiments" / "E01" / "PREREGISTRATION.md"
        # Bytes, not text: `Path.write_text` translates "\n" to os.linesep, so the restore below
        # would hand back a CRLF copy on Windows and leave the frozen pre-registration altered
        # after the test ends (its sha then stops matching the contract, and every later receipt
        # is refused). A test must not damage the artefact it is testing.
        original = pre.read_bytes()
        rec = json.loads(next(p for p in (self.tmp / "evidence" / "receipts").glob("*.json")
                              if not p.name.endswith(".contract.json")).read_text("utf-8"))
        try:
            pre.write_bytes(original + b"\n<!-- edited after results were seen -->\n")
            ev = EvidenceAdapter(self.contract, falsified_dir=self.tmp / "FALSIFIED_CLAIMS",
                                  negative_ledger=self.tmp / "evidence" / "ledgers" / "neg.jsonl")
            with self.assertRaises(Exception):
                ev.write_receipt(rec, out_dir=self.tmp / "evidence" / "receipts")
        finally:
            pre.write_bytes(original)


    def test_gatekeeper_consumes_the_receipts(self):
        out = subprocess.run([sys.executable, "-m", "toe_cx.gatekeeper", "--root", str(ROOT),
                              "--dir", str(self.tmp / "evidence" / "receipts")],
                             capture_output=True, text=True, cwd=ROOT)
        rep = json.loads(out.stdout)
        self.assertIn(rep["verdict"], ("GREEN", "RED"))
        d1 = next(d for d in rep["dimensions"] if d["dimension"] == "completeness")
        self.assertTrue(d1["pass"], d1["detail"])

    def test_report_mentions_the_falsified_channels(self):
        rp = self.tmp / "reports" / "E01_report.md"
        if rp.exists():
            txt = rp.read_text("utf-8")
            self.assertIn("诚实边界", txt)


if __name__ == "__main__":
    unittest.main(verbosity=2)
