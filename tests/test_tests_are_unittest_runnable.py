"""A gate over the gates: every file in tests/ must import under CI's bare interpreter.

Why this exists. `tests/test_e15.py` was written pytest-style (`import pytest` at module
scope, `@pytest.fixture`, bare `assert`). CI runs `python -m unittest discover -s tests`
in a job that installs only `.[fast,ref]` -- no pytest. So on CI that module did not
merely fail: it reported `unittest.loader._FailedTest.test_e15`, turned the whole sanity
job red, and the E15 assertions had never executed there at all. From the outside the
repo looked like it had an E15 gate; it had a file.

The invariant, stated narrowly enough to be true: no test module may import pytest.
Anything pytest-only is un-runnable by the job that is supposed to run it.
"""
from __future__ import annotations

import ast
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TESTS = ROOT / "tests"
CI = ROOT / ".github" / "workflows" / "ci.yml"


def _pytest_imports(path: Path) -> list[str]:
    tree = ast.parse(path.read_text("utf-8"), filename=str(path))
    hits = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] == "pytest":
                    hits.append(f"import {a.name} (line {node.lineno})")
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] == "pytest":
                hits.append(f"from {node.module} import ... (line {node.lineno})")
    return hits


class TestFilesAreUnittestRunnable(unittest.TestCase):

    def test_no_test_module_imports_pytest(self):
        offenders = {}
        for path in sorted(TESTS.glob("test_*.py")):
            hits = _pytest_imports(path)
            if hits:
                offenders[path.name] = hits
        self.assertEqual(offenders, {},
                         "CI runs `unittest discover` without pytest installed; these files "
                         "would fail to import there: %s" % offenders)

    def test_ci_still_runs_unittest_discovery(self):
        body = CI.read_text("utf-8")
        self.assertIn("python -m unittest discover -s tests", body,
                      "the unit-test step changed; re-check that it can import every file in tests/")
        self.assertNotIn("pytest", body,
                         "CI would need pytest installed for that to work; the rest of tests/ is unittest")

    def test_every_test_file_declares_a_testcase(self):
        """A file that imports cleanly but contributes zero tests is still a dead gate."""
        def _is_testcase(base):
            if isinstance(base, ast.Name):
                return base.id == "TestCase"
            if isinstance(base, ast.Attribute):
                return base.attr == "TestCase"
            return False

        empty = []
        for path in sorted(TESTS.glob("test_*.py")):
            tree = ast.parse(path.read_text("utf-8"), filename=str(path))
            if not any(isinstance(n, ast.ClassDef) and any(_is_testcase(b) for b in n.bases)
                       for n in tree.body):
                empty.append(path.name)
        self.assertEqual(empty, [], "unittest collects nothing from these files: %s" % empty)


if __name__ == "__main__":
    unittest.main()
