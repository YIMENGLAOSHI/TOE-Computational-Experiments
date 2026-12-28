"""Provenance record must follow from git history, not from my memory."""

import json
import pathlib
import subprocess
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def load():
    return json.loads((ROOT / "evidence" / "provenance.json").read_text("utf-8"))


class TestProvenance(unittest.TestCase):
    def test_record_exists_and_covers_every_live_receipt(self):
        d = load()
        live = [f for f in (ROOT / "evidence" / "receipts").glob("*.json")
                 if not f.name.endswith(".contract.json")]
        self.assertEqual(d["n_records"] >= len(live), True,
                          f"{d['n_records']} records for {len(live)} live receipts (plus archived)")
        self.assertEqual(d["receipts_without_history"], [],
                          "receipts not traceable to a commit must be surfaced, not skipped")

    def test_every_record_pins_a_tree_and_two_fingerprints(self):
        d = load()
        for rel, v in d["records"].items():
            self.assertRegex(v["tree_at_introduction"], r"^[0-9a-f]{40}$")
            self.assertRegex(v["code_fingerprint_at_introduction"], r"^[0-9a-f]{16}$")
            self.assertRegex(v["code_fingerprint_at_head"], r"^[0-9a-f]{16}$")
            self.assertTrue(v["introduced_by_commit"], rel)

    def test_check_mode_is_clean(self):
        r = subprocess.run([sys.executable, "ci/provenance.py", "--check"], cwd=ROOT,
                            capture_output=True, text=True, timeout=900)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_provenance_does_not_modify_evidence(self):
        """The whole point: provenance is derived, never written into the receipts themselves."""
        d = load()
        self.assertIn("no receipt is rewritten", d["method"])
        changed = subprocess.run(["git", "status", "--porcelain", "--", "evidence/receipts"],
                                  cwd=ROOT, capture_output=True, text=True).stdout.strip()
        # only untracked/renamed entries are possible here; no tracked receipt may be modified
        for line in changed.splitlines():
            self.assertTrue(line.startswith("??") or line.startswith("A") or line.startswith("R"),
                             f"proof: provenance touched a committed receipt: {line}")


if __name__ == "__main__":
    unittest.main()
