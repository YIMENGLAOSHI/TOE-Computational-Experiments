#!/usr/bin/env python3
"""Guard: E06 is registered but deliberately not executed.

Why a script instead of an inline heredoc in the workflow: the guard has to survive three quoting
layers (YAML block scalar -> shell -> python) when inlined, which makes it untestable locally. As a
repo file it can be run and broken like any other code.

Two machine-checkable assertions, no prose parsing:
  1. experiments/E06/PREREGISTRATION.md carries the marker "EXECUTION_STATUS: not-executed".
  2. no receipt or ledger for E06 exists.

The reason this protocol is unexecuted is recorded in its pre-registration (sections 0d/0e): the
displacement surrogate imposes a cone the committed model does not have, so grading with it would
manufacture a refutation out of my own construction. If a corrected surrogate is ever built, change
the marker to "executed" and this check starts demanding receipts (E06's R' precondition is what any
future run must pass first).
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = "EXECUTION_STATUS: not-executed"


def main() -> int:
    problems = []
    pre = ROOT / "experiments" / "E06" / "PREREGISTRATION.md"
    if not pre.exists():
        print("E06 pre-registration is missing entirely")
        return 1
    text = pre.read_text("utf-8")
    if EXPECTED not in text:
        problems.append(f"marker {EXPECTED!r} absent from E06/PREREGISTRATION.md")

    receipts = sorted(x.name for x in (ROOT / "evidence" / "receipts").glob("*_E06-*.json"))
    if receipts:
        problems.append(f"E06 has receipts while marked unexecuted: {receipts[:4]}")
    ledger = ROOT / "evidence" / "ledgers" / "E06_summary.json"
    if ledger.exists():
        problems.append("E06_summary.json exists although the protocol was never run")

    # The surrogate defect must stay visible somewhere: either the test log carries it as an
    # expectedFailure, or the pre-registration explains it. Not both being true means the defect
    # was quietly deleted rather than resolved.
    tests = ROOT / "tests" / "test_e06.py"
    visible = tests.exists() and "expectedFailure" in tests.read_text("utf-8")
    documented = "0d" in text and "0e" in text
    if not (visible or documented):
        problems.append("E06's surrogate defect is neither documented nor test-visible")

    if problems:
        for p in problems:
            print("FAIL:", p, file=sys.stderr)
        return 1
    print("E06: registered, unexecuted, defect documented (surrogate imposes a cone the model lacks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
