"""E10d - sup_R must be a ratio of integer jump weights, not a fitted artefact.

The closed form is an identity, so these tests can hold it against the raw OLS on the same arrays
without any simulation: the two rungs E08 stored are enough to pin the algebra, and the four
measured rungs are checked by run_e10d itself when they are present.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[0]
for _p in (_ROOT, _ROOT / "experiments" / "E03e", _ROOT / "experiments" / "E10c",
           _ROOT / "experiments" / "E10d"):
    sys.path.insert(0, str(_p))

import run_e10d as E10D                                       # noqa: E402


class E10dTests(unittest.TestCase):

    def test_identity_matches_the_raw_ols_on_the_stored_rungs(self):
        for m in (256, 512):
            v = E10D.rung_view(m)
            self.assertLessEqual(v["identity_gap"], 1e-12)
            self.assertEqual(v["counts"], [11, 9])

    def test_closed_form_reproduces_the_committed_reading(self):
        for m in (256, 512):
            v = E10D.rung_view(m)
            self.assertAlmostEqual(v["closed_form"], 1.220126, places=6)
            self.assertEqual((v["W_plus"], v["W_minus"]), (1164, 954))
            self.assertAlmostEqual(v["W_plus"] / v["W_minus"], 1.220126, places=6)

    def test_the_ratio_is_not_just_the_radius_count_ratio(self):
        """11/9 = 1.222222 is *not* the reading; the boundary term is the whole point."""
        v = E10D.rung_view(256)
        self.assertNotAlmostEqual(v["closed_form"], 11 / 9, places=4)
        self.assertGreater(11 / 9 - v["closed_form"], 0.001)

    def test_a_wrong_weight_breaks_the_identity(self):
        v = E10D.rung_view(256)
        self.assertGreater(E10D._wrong_weight_gap(v), 1e-6)

    def test_a_two_radius_jump_counts_twice_at_the_same_index(self):
        r = [12, 12, 14, 14]                      # +2 in one gap, then flat
        self.assertEqual(E10D.jumps(r), [2, 2])
        self.assertEqual(E10D.weight([2, 2]), 2 * 2 * (25 - 2))

    def test_prereg_says_this_one_is_not_zero_simulation(self):
        text = (E10D.PREREG).read_text("utf-8")
        self.assertIn("不是零仿真协议", text)
        self.assertIn("E10d_arrivals", text)

    def test_prereg_freezes_the_failure_attribution_order(self):
        text = (E10D.PREREG).read_text("utf-8")
        for token in ("definition_wrong", "instrument_wrong", "conjecture_wrong"):
            self.assertIn(token, text)

    def test_stored_files_are_never_overwritten_by_download_or_rerun(self):
        """ensure_arrivals must prefer an existing file; m=256/512 must resolve to E08's."""
        for m in (256, 512):
            self.assertEqual(E10D.arrivals_path(m).name, f"E08p_arrivals_m{m}_ax0.json")

    def test_jump_counts_grow_with_m_so_phase_alone_is_wrong(self):
        """S3 is falsified on purpose: the pre-registered 'phase only' story does not survive."""
        if not (E10D.DERIVED / "E10d_arrivals_m16_ax0.json").exists():
            self.skipTest("E10d's own m=16 measurement is not present")
        self.assertEqual(E10D.rung_view(16)["counts"], [10, 8])
        self.assertEqual(E10D.rung_view(64)["counts"], [10, 9])
        self.assertEqual(E10D.rung_view(128)["counts"], [11, 9])
        self.assertEqual(E10D.rung_view(256)["counts"], [11, 9])
        # within the same counts, phase alone separates 1.190183 from 1.220126
        self.assertEqual(E10D.rung_view(128)["W_plus"], E10D.rung_view(256)["W_plus"])
        self.assertNotEqual(E10D.rung_view(128)["W_minus"], E10D.rung_view(256)["W_minus"])

    def test_rounded_v_path_reproduces_every_published_reading(self):
        """The 1e-6 gaps are how the reading was assembled, not a physical disagreement."""
        for m in (16, 32, 64, 128, 256, 512):
            if not E10D.arrivals_path(m).exists():
                self.skipTest(f"m={m} arrivals missing")
            self.assertEqual(E10D.rounded_v_path(m), E10D.observed(m))

    def test_prereg_records_all_four_errata(self):
        text = (E10D.PREREG).read_text("utf-8")
        for tag in ("勘误一", "勘误二", "勘误三", "勘误四"):
            self.assertIn(tag, text)
        self.assertIn("rev1 已作废的窗口", text.replace("**", ""))

    def test_failure_label_follows_the_frozen_vocabulary(self):
        """instrument_wrong is not in the schema list; erratum 2 maps it to tool_wrong."""
        import json as _json
        src = (_ROOT / "experiments" / "E10d" / "run_e10d.py").read_text("utf-8")
        self.assertNotIn('failure_type = "instrument_wrong"', src)
        self.assertIn("erratum 2", src)


if __name__ == "__main__":
    unittest.main()
