#!/usr/bin/env python3
"""Empty-file gate.

Why this exists: commit 5425440 ("E47") was pushed with run_e47.py, tests/test_e47.py, the three E47
ledgers, reports/E47_receipts.md AND - by silent overwrite - README.md, reports/PROGRAM_STATUS.md and
papers/paper09/paper09.md all truncated to 0 bytes. Every other gate passed anyway, because a gate that
reads documents is happy to read an empty one: no stale quote, no disagreeing number, nothing to complain
about. The suite could not tell "the document says the right thing" from "there is no document".

So: a tracked text file that is empty is a failure, full stop. The only exemption is `__init__.py`, which
is legitimately empty in this repo.

This is not a scientific test. It asserts nothing about the world, only that the artefacts exist.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUFFIXES = (".md", ".py", ".json", ".txt", ".yml", ".yaml", ".toml", ".cfg")
EXEMPT = {"__init__.py"}


def tracked_files():
    """Tracked files from git; falls back to a walk when git is unavailable."""
    try:
        out = subprocess.run(["git", "ls-files", "-z"], cwd=str(ROOT), check=True,
                             capture_output=True)
        names = [n for n in out.stdout.decode("utf-8").split("\0") if n]
        if names:
            return [ROOT / n for n in names]
    except (OSError, subprocess.CalledProcessError):
        pass
    return [p for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts]


def scan(paths):
    empty = []
    for p in paths:
        if p.suffix not in SUFFIXES or p.name in EXEMPT:
            continue
        if not p.exists():
            continue
        if p.stat().st_size == 0:
            try:
                name = str(p.relative_to(ROOT))
            except ValueError:
                name = p.name
            empty.append(name.replace("\\", "/"))
    return sorted(empty)


def main() -> int:
    empty = scan(tracked_files())
    if empty:
        print("EMPTY TRACKED FILES (%d)" % len(empty))
        for e in empty[:20]:
            print("  -", e)
        if len(empty) > 20:
            print("  ... and %d more" % (len(empty) - 20))
        print("verdict: FAIL - a tracked text file is 0 bytes (truncated write, or added empty)")
        return 1
    print("verdict: PASS - no tracked text file is empty")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
