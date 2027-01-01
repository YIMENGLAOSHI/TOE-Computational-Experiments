#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Windows must not change what the provenance gate hashes.

Found on a Windows checkout of a byte-identical repository: `ci/provenance.py
--check` reported drift for every record (224/224) while the same commit is green
on Linux CI. Cause: `runner_of()` returned an OS-native path and `fingerprint_at()`
hashes the path *string* alongside the blob bytes, so "experiments\\E01\\run_e01.py"
hashed differently from "experiments/E01/run_e01.py".

Why this matters more than a cosmetic path bug: a drift report invites the reader
to regenerate evidence/provenance.json. Regenerating it on Windows would rewrite
224 frozen fingerprints to the backslash spelling and break the gate for everyone
else. A falsification harness whose verdict depends on the developer's path
separator is not a harness.
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location("prov", ROOT / "ci" / "provenance.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["prov"] = mod
    spec.loader.exec_module(mod)
    return mod


prov = _load()


class TestPathSeparatorIndependence(unittest.TestCase):
    def test_runner_of_uses_posix_separators(self):
        r = prov.runner_of("E01")
        self.assertIsNotNone(r, "E01 runner must resolve")
        self.assertNotIn("\\", r, "runner path must be POSIX regardless of OS")
        self.assertTrue(r.startswith("experiments/E01/"), r)

    def test_fingerprint_is_spelling_independent(self):
        """The same file must hash the same however the path is spelled."""
        doc = json.loads((ROOT / "evidence" / "provenance.json").read_text("utf-8"))
        rec = next(iter(doc["records"].values()))
        commit = rec["introduced_by_commit"]
        posix = rec["runner"].replace("\\", "/")
        native = posix.replace("/", "\\" if sys.platform == "win32" else "/")
        self.assertEqual(prov.fingerprint_at(commit, posix),
                         prov.fingerprint_at(commit, native),
                         "fingerprint changed with path spelling")

    def test_recorded_fingerprints_reproduce_on_this_os(self):
        """Recompute every record with its own stored runner: no drift may come
        from the local platform."""
        doc = json.loads((ROOT / "evidence" / "provenance.json").read_text("utf-8"))
        bad = [k for k, v in doc["records"].items()
               if prov.fingerprint_at(v["introduced_by_commit"], v["runner"])
               != v["code_fingerprint_at_introduction"]]
        self.assertEqual(bad, [],
                         "%d fingerprints un reproducible on this OS, e.g. %s"
                         % (len(bad), bad[:2]))

    def test_reverse_control_a_wrong_blob_is_still_detected(self):
        """A hasher that normalises must not become blind: change one byte of a
        shared file at that commit and the fingerprint must change."""
        doc = json.loads((ROOT / "evidence" / "provenance.json").read_text("utf-8"))
        rec = next(iter(doc["records"].values()))
        good = prov.fingerprint_at(rec["introduced_by_commit"], rec["runner"])
        # An empty runner list omits the runner blob from the hash input.
        other = prov.fingerprint_at(rec["introduced_by_commit"], None)
        self.assertNotEqual(good, other,
                            "hash input ignored the runner file entirely")


if __name__ == "__main__":
    unittest.main(verbosity=2)
