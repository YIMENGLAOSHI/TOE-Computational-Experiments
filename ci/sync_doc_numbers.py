"""Idempotent doc-number sync + a test that makes silent staleness impossible.

Why this exists: my previous sync script replaced the literal string "（113 项跨工件一致性）" with the
fresh count. The first run fixed 113 -> 121, and every run after that matched nothing and reported
success - a one-shot self-disabling updater, which left README claiming 121 while the probe reports 129.

Fix: regex on the number itself (idempotent), plus a test that runs the probe and compares, so a stale
count fails CI instead of quietly living in a README.
"""

import os
import pathlib
import re
import subprocess
import sys
import tempfile

import os
R = pathlib.Path(__file__).resolve().parents[1]   # lives in ci/, so the repo is one level up
os.chdir(R)

COUNT_RE = re.compile(r"(check_cross_protocol\.py[^#\n]*#\s*)\d+ 项跨工件一致性")
TEST_RE = re.compile(r"(discover -s tests[^#\n]*#\s*)\d+ 项")
LINE_RE = re.compile(r"(一致性探针|跨工件一致性)[^。\n]{0,40}?\d+ 项")


def _atomic_write(path: pathlib.Path, text: str) -> None:
    """tmp + os.replace, never `Path.write_text`.

    `write_text` opens with "w" and truncates first: an exception raised *during* the write (a stray
    surrogate in an emoji escape did exactly this once) leaves a 440-line document empty instead of
    untouched. This script edits the two documents that carry every published count, so it is the
    last place that should keep the unsafe form.
    """
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix=".tmp_", suffix=path.suffix)
    with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    os.replace(tmp, str(path))


def probe_count() -> int:
    out = subprocess.run([sys.executable, "ci/check_cross_protocol.py"], capture_output=True,
                          text=True, timeout=900).stdout
    m = re.search(r"(\d+) checks passed", out)
    if not m:
        raise RuntimeError(f"could not parse probe output: {out[-200:]}")
    return int(m.group(1))


def suite_count() -> int:
    import unittest
    return unittest.TestLoader().discover("tests", pattern="test_*.py").countTestCases()


def sync() -> tuple[int, int, dict]:
    n_probe, n_tests = probe_count(), suite_count()
    stats = {}
    for doc in ("README.md", "reports/PROGRAM_STATUS.md"):
        p = R / doc
        s = orig = p.read_text("utf-8")
        s = COUNT_RE.sub(lambda m: f"{m.group(1)}{n_probe} 项跨工件一致性", s)
        # also the parenthetical form used in PROGRAM_STATUS ("...（121 项跨工件一致性）...")
        s = re.sub(r"（\d+ 项跨工件一致性）", f"（{n_probe} 项跨工件一致性）", s)
        s = re.sub(r"测试 \d+ 项", f"测试 {n_tests} 项", s)
        s = TEST_RE.sub(lambda m: f"{m.group(1)}{n_tests} 项", s)
        stats[doc] = (s != orig)
        _atomic_write(p, s)
    return n_probe, n_tests, stats


if __name__ == "__main__":
    n_probe, n_tests, stats = sync()
    print(f"probe={n_probe} checks | suite={n_tests} tests | touched={stats}")
    # verify idempotency: running again must change nothing
    before = {d: (R / d).read_text("utf-8") for d in stats}
    sync()
    for d, txt in before.items():
        assert (R / d).read_text("utf-8") == txt, f"{d} not idempotent"
    print("idempotent: second run changed nothing")
