"""The empty-file gate: a tracked document that is 0 bytes fails the build.

Commit 5425440 truncated eight tracked files to 0 bytes - including README.md, PROGRAM_STATUS.md and the
paper - and every existing gate passed, because each of them compares numbers quoted in documents and an
empty document quotes nothing wrong. This test pins the gate that would have caught it, and pins the two
properties that make such a gate trustworthy: it sees an empty file placed on disk, and it does not fire on
`__init__.py`, which is empty on purpose throughout the repo.
"""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ci import check_no_empty_files as gate  # noqa: E402


class TheGateSeesATruncatedDocument(unittest.TestCase):

    def test_a_zero_byte_markdown_is_an_offender(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "README.md"
            p.write_bytes(b"")
            self.assertEqual(len(gate.scan([p])), 1)

    def test_a_zero_byte_json_ledger_is_an_offender(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "E47_summary.json"
            p.write_bytes(b"")
            self.assertIn("E47_summary.json", gate.scan([p])[0])

    def test_a_zero_byte_runner_is_an_offender(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "run_e47.py"
            p.write_bytes(b"")
            self.assertEqual(len(gate.scan([p])), 1)

    def test_init_is_exempt(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "__init__.py"
            p.write_bytes(b"")
            self.assertEqual(gate.scan([p]), [])

    def test_a_one_byte_file_is_not_an_offender(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "note.md"
            p.write_bytes(b"\n")
            self.assertEqual(gate.scan([p]), [])

    def test_untracked_suffixes_are_ignored(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "fig.png"
            p.write_bytes(b"")
            self.assertEqual(gate.scan([p]), [])


class TheRepoItselfIsClean(unittest.TestCase):

    def test_no_tracked_text_file_is_empty(self):
        empty = gate.scan(gate.tracked_files())
        self.assertEqual(empty, [], "truncated artefacts: %s" % empty)

    def test_the_gate_passes_on_this_tree(self):
        self.assertEqual(gate.main(), 0)


if __name__ == "__main__":
    unittest.main()
