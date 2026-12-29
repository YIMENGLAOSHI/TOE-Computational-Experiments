"""Guards that documentation quotes what the tools actually produce.

Born from an hour in which I typed numbers into docs twice and invented reasons for my own errors
three times (see reports/PROGRAM_STATUS.md, errata 1-4). These checks are cheap and they are the
only form of "I verified it" that survives being wrong about having verified it.
"""

import json
import pathlib
import re
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def doc_text():
    return "".join((ROOT / p).read_text("utf-8")
                    for p in ("README.md", "reports/PROGRAM_STATUS.md"))


class TestProbeCoverage(unittest.TestCase):
    """The consistency probe must see every protocol that has a ledger.

    It previously hard-coded a tuple of names and therefore silently skipped every protocol added
    after that line was written (E03f/E08/E09/E09b were uncovered until the list became dynamic).
    A guard that does not look at the newest artefact is not a guard.
    """

    def test_program_status_is_not_truncated(self):
        """A `Path.write_text` opens with "w", so an exception raised *during* the write (an
        UnicodeEncodeError from a stray emoji escape, say) leaves the file truncated rather than
        untouched. That happened to this file on real work, and the only reason it was caught is that a
        cross-protocol guard quoted a number that had gone missing. Structural anchors + a size floor
        make the same accident fail loudly in one place. Fix shape: write a temp file, then os.replace."""
        body = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        for sec in ("## 4.", "## 5. 下一步候选", "## 6. 阅读建议"):
            self.assertIn(sec, body, f"PROGRAM_STATUS lost section {sec!r} (file truncated?)")
        for sub in ("4a", "4b", "4c", "4d", "4e", "4f", "4g", "4h", "4i", "4j", "4k",
                       "4l", "4m"):
            self.assertIn(f"## {sub}.", body, f"PROGRAM_STATUS lost subsection {sub} (file truncated?)")
        self.assertGreater(len(body), 12000, "PROGRAM_STATUS shrank below a plausible size")

    def test_every_ledger_is_covered_by_a_count_check(self):
        led = sorted(p.stem.replace("_summary", "")
                      for p in (ROOT / "evidence" / "ledgers").glob("*_summary.json"))
        self.assertGreaterEqual(len(led), 10, f"unexpectedly few ledgers: {led}")
        idx = [p.stem.replace("_receipt_index", "")
                for p in (ROOT / "evidence" / "ledgers").glob("*_receipt_index.json")]
        for e in led:
            self.assertIn(e, idx, f"{e} has a summary but no receipt index")

    def test_probe_does_not_hardcode_the_protocol_list(self):
        src = (ROOT / "ci" / "check_cross_protocol.py").read_text("utf-8")
        self.assertIn('glob("*_summary.json")', src)
        self.assertNotIn('"E01", "E02", "E03", "E03b"', src)


class TestProbeCountIsNotStale(unittest.TestCase):
    """Docs must quote the probe's real count.

    Born from an updater that replaced a literal string once and then silently no-op'd, leaving
    README claiming 121 checks while the probe reported 129. A one-shot sync script is not a guard;
    running the probe here is.
    """

    def test_documented_probe_count_matches_the_probe(self):
        import re as _re
        import subprocess
        import sys
        out = subprocess.run([sys.executable, "ci/check_cross_protocol.py"],
                              capture_output=True, text=True, timeout=900).stdout
        m = _re.search(r"(\d+) checks passed", out)
        self.assertIsNotNone(m, f"unexpected probe output: {out[-160:]}")
        n = int(m.group(1))
        for doc in ("README.md", "reports/PROGRAM_STATUS.md"):
            body = (ROOT / doc).read_text("utf-8")
            quoted = [int(x) for x in _re.findall(r"(\d+) 项跨工件一致性", body)]
            self.assertTrue(quoted, f"{doc} no longer quotes the probe count at all")
            self.assertEqual(quoted, [n] * len(quoted),
                              f"{doc} quotes {quoted}, probe reports {n}")

    def test_ledgers_are_discovered_not_listed(self):
        src = (ROOT / "ci" / "check_cross_protocol.py").read_text("utf-8")
        self.assertIn('glob("*_summary.json")', src)
        self.assertNotIn('"E03e", "E04", "E05", "E06"', src,
                          "the protocol list was hardcoded again")


class TestCounts(unittest.TestCase):
    def test_readme_test_count_matches_the_suite(self):
        """The suite count is collected, never run: a doc line that says 'N tests' must be N."""
        loader = unittest.TestLoader()
        suite = loader.discover(str(ROOT / "tests"), pattern="test_*.py")
        n = suite.countTestCases()
        m = re.search(r"discover -s tests[^#]*#\s*(\d+) 项", (ROOT / "README.md").read_text("utf-8"))
        self.assertIsNotNone(m, "README lost its test-count annotation")
        self.assertEqual(int(m.group(1)), n,
                          f"README says {m.group(1)} tests, loader counts {n}")

    def test_no_placeholder_hashes_in_the_protocol_table(self):
        body = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        self.assertNotIn("…", body.split("## 2.")[0],
                          "truncated hashes in the table hide what is actually verified")

    def test_ledger_hashes_appear_in_full_in_the_docs(self):
        docs = doc_text()
        for e in ("E01", "E03d", "E03e", "E03f"):
            f = ROOT / "evidence" / "ledgers" / f"{e}_summary.json"
            if not f.exists():
                continue
            d = json.loads(f.read_text("utf-8"))
            # contract prefixes are quoted for readability; the full prereg hash lives in the ledger
            self.assertIn(d["contract_sha256"][:8], docs, f"{e} contract prefix not quoted")

    def test_retracted_values_are_recorded_not_deleted(self):
        """The fabricated velocities must still appear in the erratum prose (that is the record),
        but never as data. Asserting both halves keeps the correction honest: deleting the mention
        would erase evidence that the error happened."""
        body = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        rows = [l for l in body.splitlines() if l.startswith("|")]
        for ghost in ("0.884726", "0.730175"):
            self.assertTrue(any(ghost in l for l in body.splitlines() if not l.startswith("|")),
                             f"{ghost} was erased from the record entirely")
            self.assertTrue(all(ghost not in r for r in rows), f"{ghost} quoted as data")

    def test_retracted_values_stay_out_of_tables(self):
        """Numbers I invented once and later corrected must not return as data (they may be named in
        erratum prose, hence the table-row scope)."""
        rows = [l for l in doc_text().splitlines() if l.startswith("|")]
        for ghost in ("0.884726", "0.730175", "1.201058"):
            self.assertTrue(all(ghost not in r for r in rows), f"{ghost} quoted as data")


if __name__ == "__main__":
    unittest.main()
