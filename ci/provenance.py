#!/usr/bin/env python3
"""Provenance: which code produced each receipt, recovered from git history (receipts untouched).

Why this exists: E09c's re-emission showed that Contract.sha256(stable=True) deliberately drops
wall-clock stamps, so two different analyses of one frozen protocol share the same contract prefix.
A receipt by itself therefore does not say which code ran.

Deliberately NOT done: re-emitting old receipts with a fingerprint added. That would rewrite frozen
evidence and claim a history the artifacts cannot support. Instead this tool reads history:

  * `git log --diff-filter=A` gives the commit that introduced each receipt file;
  * the tree of that commit pins the code state by a hash nobody here chooses;
  * the fingerprint is sha256 over (that protocol's runner + shared model files) AS OF THAT COMMIT,
    via `git show`, so it describes the code that ran rather than the code on disk today;
  * "protocol" comes from the receipt's own cell_id (which starts with the protocol id), not from
    filename heuristics.

Output: evidence/provenance.json. --check compares the committed file against a fresh build and fails
on drift, so the record cannot rot silently.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "evidence" / "provenance.json"
SHARED = ["toe_cx/causal_model.py", "toe_cx/evidence.py", "toe_cx/hashing.py",
          "toe_cx/contract.py"]
PROTOCOL_RE = re.compile(r"^(E\d{1,2}[a-z]?)")


def git(*args: str) -> str:
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} -> {r.stderr.strip()[:180]}")
    return r.stdout.strip()


def blob_at(commit: str, rel: str) -> bytes | None:
    r = subprocess.run(["git", "show", f"{commit}:{rel}"], cwd=ROOT, capture_output=True)
    return r.stdout if r.returncode == 0 else None


def protocol_of(cell_id: str) -> str | None:
    m = PROTOCOL_RE.match(cell_id or "")
    return m.group(1) if m else None


def runner_of(protocol: str | None) -> str | None:
    if not protocol:
        return None
    d = ROOT / "experiments" / protocol
    cands = sorted(d.glob("run_*.py")) if d.is_dir() else []
    # .as_posix(), not str(): the fingerprint hashes the path string itself, so on
    # Windows str() would yield "experiments\E01\run_e01.py", change every hash, and
    # make --check report drift for all 224 records on a byte-identical repository.
    # A honesty gate must not depend on the developer's path separator.
    return cands[0].relative_to(ROOT).as_posix() if cands else None


# ---------------------------------------------------------------- history in ONE pass
# The first version ran `git log --follow` per receipt file. With ~350 files that is minutes of
# rename detection per file and timed out at 600s. One traversal of the whole history, tracking
# renames by hand, answers the same question in a single subprocess call.
def origins() -> dict[str, str]:
    """path -> commit that first added it (renames resolve to their predecessor's origin)."""
    out = git("log", "--reverse", "--name-status", "--format=commit %H", "-M")
    origin: dict[str, str] = {}
    commit = ""
    for line in out.splitlines():
        if line.startswith("commit "):
            commit = line.split()[1]
            continue
        parts = line.split("\t")
        kind = parts[0][0] if parts[0] else ""
        if kind == "A" and len(parts) >= 2:
            origin.setdefault(parts[1], commit)
        elif kind == "R" and len(parts) >= 3:
            # the destination inherits the source's introducing commit
            origin.setdefault(parts[2], origin.get(parts[1], commit))
        elif kind == "M" and len(parts) >= 2:
            origin.setdefault(parts[1], commit)
    return origin


def last_touch() -> dict[str, str]:
    out = git("log", "--name-status", "--format=commit %H", "-M")
    seen: dict[str, str] = {}
    commit = ""
    for line in out.splitlines():
        if line.startswith("commit "):
            commit = line.split()[1]
            continue
        parts = line.split("\t")
        if len(parts) >= 2:
            for path in parts[1:]:
                seen.setdefault(path, commit)
    return seen


_BLOB: dict[tuple[str, str], bytes | None] = {}


def blob_at(commit: str, rel: str) -> bytes | None:
    key = (commit, rel)
    if key not in _BLOB:
        _BLOB[key] = None
        r = subprocess.run(["git", "show", f"{commit}:{rel}"], cwd=ROOT, capture_output=True)
        if r.returncode == 0:
            _BLOB[key] = r.stdout
    return _BLOB[key]


_FP: dict[tuple[str, str | None], str] = {}


def fingerprint_at(commit: str, runner: str | None) -> str:
    key = (commit, runner)
    if key in _FP:
        return _FP[key]
    h = hashlib.sha256()
    for rel in ([runner] if runner else []) + SHARED:
        rel = rel.replace("\\", "/")      # hash one spelling on every OS
        data = blob_at(commit, rel)
        h.update((rel + "\0").encode())
        h.update(data if data is not None else b"<absent>")
    _FP[key] = h.hexdigest()[:16]
    return _FP[key]


def record(path: Path, rel: str, superseded: bool, orig: dict[str, str],
            touch: dict[str, str]) -> dict | None:
    doc = json.loads(path.read_text("utf-8"))
    added = orig.get(rel) or touch.get(rel, "")
    if not added:
        return None
    proto = protocol_of(doc.get("cell_id", ""))
    runner = runner_of(proto)
    return {"cell_id": doc.get("cell_id"), "protocol": proto, "runner": runner,
            "contract_prefix": path.name.split("_", 1)[0],
            "verdict_state": doc.get("verdict", {}).get("state"),
            "introduced_by_commit": added, "last_touched_by_commit": touch.get(rel, added),
            "tree_at_introduction": git("rev-parse", f"{added}^{{tree}}"),
            "code_fingerprint_at_introduction": fingerprint_at(added, runner),
            "code_fingerprint_at_head": fingerprint_at("HEAD", runner),
            "superseded": superseded}


def build() -> dict:
    orig, touch = origins(), last_touch()
    records: dict[str, dict] = {}
    unrecorded: list[str] = []
    for base, superseded in ((ROOT / "evidence" / "receipts", False),
                              (ROOT / "evidence" / "receipts" / "superseded", True)):
        for f in sorted(base.glob("*/*.json" if superseded else "*.json")):
            if f.name.endswith(".contract.json") or f.name == "MANIFEST.json":
                continue
            rel = f.relative_to(ROOT).as_posix()
            r = record(f, rel, superseded, orig, touch)
            if r is None:
                unrecorded.append(rel)
            else:
                records[rel] = r
    per: dict[str, int] = {}
    for v in records.values():
        per[v["protocol"] or "?"] = per.get(v["protocol"] or "?", 0) + 1
    return {"method": ("derived from one git history traversal; renames inherit their origin; "
                       "no receipt is rewritten by this tool"),
            "shared_files_hashed": SHARED, "head_commit": git("rev-parse", "HEAD"),
            "n_records": len(records), "per_protocol": dict(sorted(per.items())),
            "receipts_without_history": unrecorded,
            "n_code_changed_since_emission": sum(
                1 for v in records.values()
                if v["code_fingerprint_at_introduction"] != v["code_fingerprint_at_head"]),
            "records": records}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                     help="fail if the committed record no longer matches git history")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    out = build()
    if a.check:
        if not OUT.exists():
            print("evidence/provenance.json missing", file=sys.stderr)
            return 1
        prev = json.loads(OUT.read_text("utf-8"))
        drift = [k for k, v in out["records"].items()
                  if prev["records"].get(k, {}).get("code_fingerprint_at_introduction")
                  != v["code_fingerprint_at_introduction"]]
        gone = set(prev["records"]) - set(out["records"])
        new = set(out["records"]) - set(prev["records"])
        print(f"provenance check: records={out['n_records']} drift={len(drift)} "
               f"removed={len(gone)} unrecorded_new={len(new)}")
        for k in (drift + sorted(gone) + sorted(new))[:8]:
            print("   PROBLEM", k, file=sys.stderr)
        if new:
            print("   -> receipts exist that the committed record does not cover; run "
                   "`python ci/provenance.py` and commit the result", file=sys.stderr)
        # unrecorded_new fails on purpose: silently skipping new receipts is how this whole
        # problem (numbers with no recorded code state) came about in the first place
        return 1 if (drift or gone or new) else 0
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    if not a.quiet:
        print(f"wrote {OUT.relative_to(ROOT)}: {out['n_records']} records; "
               f"per protocol: {out['per_protocol']}")
        print(f"without git history: {len(out['receipts_without_history'])}; "
               f"code changed since emission: {out['n_code_changed_since_emission']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
