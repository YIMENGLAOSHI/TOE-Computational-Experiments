"""The support-front numbers gate must pass on the committed document and fail on a typo."""

from __future__ import annotations

import io
import sys
import tempfile
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "ci"):
    sys.path.insert(0, str(_p))

import check_support_numbers as CSN                          # noqa: E402


class SupportNumbersTests(unittest.TestCase):

    def test_the_committed_document_passes(self):
        self.assertEqual(CSN.main([]), 0)

    def test_a_one_digit_typo_in_a_table_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| 64 | $(10,9)$ | $1146/978$ | 1.171779 | 1.171779 |",
                               "| 64 | $(10,9)$ | $1146/978$ | 1.171780 | 1.171779 |")
        self.assertNotEqual(mutated, src, "the anchored table row moved; update this test")
        with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, encoding="utf-8",
                                          newline="\n") as fh:
            fh.write(mutated)
            path = fh.name
        try:
            self.assertEqual(CSN.main(["--doc", path]), 1)
        finally:
            Path(path).unlink()

    def test_a_wrong_jump_weight_fraction_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("$1164/954$", "$1164/955$")
        self.assertNotEqual(mutated, src)
        with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, encoding="utf-8",
                                          newline="\n") as fh:
            fh.write(mutated)
            path = fh.name
        try:
            self.assertEqual(CSN.main(["--doc", path]), 1)
        finally:
            Path(path).unlink()


    def test_a_one_digit_typo_in_the_ceiling_table_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| C1 (0.35, 0.05, 64) | 0.992120 |",
                               "| C1 (0.35, 0.05, 64) | 0.992121 |")
        self.assertNotEqual(mutated, src, "the anchored §4y row moved; update this test")
        self.assertNotEqual(CSN.check_ceiling_rows(mutated), [])

    def test_a_one_digit_typo_in_the_admission_table_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| C1 | $-$ | 1..3 | 0.992120 |", "| C1 | $-$ | 1..3 | 0.992121 |")
        self.assertNotEqual(mutated, src, "the anchored §4z row moved; update this test")
        self.assertNotEqual(CSN.check_ceiling_rows(mutated), [])

    def test_a_one_digit_typo_in_the_domain_table_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| C4 | 盲 | $(0.15,0.05,64)$ | 0.991387 |",
                               "| C4 | 盲 | $(0.15,0.05,64)$ | 0.991388 |")
        self.assertNotEqual(mutated, src, "the anchored §4aa row moved; update this test")
        self.assertNotEqual(CSN.check_ceiling_rows(mutated), [])

    def test_the_domain_section_must_be_present(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace(CSN.SECTION_AA, "## 4aa (renamed)")
        self.assertNotEqual(mutated, src, "the §4aa heading moved; update this test")
        self.assertTrue(any("4aa" in p for p in CSN.check_ceiling_rows(mutated)))

    def test_a_one_digit_typo_in_the_arrived_table_fails(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace("| C9 | 盲 | $(0.90,0.05,64)$ | 0.993614 |",
                               "| C9 | 盲 | $(0.90,0.05,64)$ | 0.993615 |")
        self.assertNotEqual(mutated, src, "the anchored §4ab row moved; update this test")
        self.assertNotEqual(CSN.check_ceiling_rows(mutated), [])

    def test_the_arrived_section_must_be_present(self):
        src = CSN.DOC.read_text("utf-8")
        mutated = src.replace(CSN.SECTION_AB, "## 4ab (renamed)")
        self.assertNotEqual(mutated, src, "the §4ab heading moved; update this test")
        self.assertTrue(any("4ab" in p for p in CSN.check_ceiling_rows(mutated)))

    def test_the_ceiling_scan_is_not_blind(self):
        self.assertEqual(CSN.check_ceiling_rows(CSN.DOC.read_text("utf-8")), [])
        self.assertNotEqual(CSN.check_ceiling_rows("## 4y. no table here\n\n## 5. next\n"), [])


if __name__ == "__main__":
    unittest.main()
