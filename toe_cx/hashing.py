"""Content addressing. Every artifact reference in a receipt is a SHA-256 of
canonical JSON or of raw bytes, so a receipt can be re-checked offline."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

CHUNK = 1 << 20


def canonical_json(obj: Any) -> str:
    """Deterministic JSON: sorted keys, no incidental whitespace, no NaN/Infinity."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False, default=_default)


def _default(o: Any) -> Any:
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, (set, frozenset)):
        return sorted(map(str, o))
    if hasattr(o, "tolist"):          # numpy scalar/array
        return o.tolist()
    if hasattr(o, "__float__"):
        f = float(o)
        if math.isnan(f) or math.isinf(f):
            raise ValueError(f"non-finite value in canonical json: {o!r}")
        return f
    raise TypeError(f"not serialisable for hashing: {type(o).__name__}")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_json(obj: Any) -> str:
    return sha256_text(canonical_json(obj))


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


#: Outputs must not feed back into the identity of the code that produced them, otherwise
#: every re-run mints a new commit fingerprint and no receipt is ever comparable again.
SKIP_DIRS = (".git", "__pycache__", ".pytest_cache", "evidence", "reports", "data",
             "superseded", "node_modules", ".venv", "build", "dist", "FALSIFIED_CLAIMS")


def sha256_tree(root: str | Path, skip: tuple[str, ...] = SKIP_DIRS) -> str:
    """Hash of a directory's file names + contents. Used for the 'untracked:<sha>' identity
    when an experiment runs from a working copy without a commit."""
    root = Path(root)
    acc = hashlib.sha256()
    for p in sorted(root.rglob("*")):
        if not p.is_file() or any(part in skip for part in p.parts):
            continue
        acc.update(str(p.relative_to(root)).encode("utf-8"))
        acc.update(b"\0")
        acc.update(bytes.fromhex(sha256_file(p)))
    return acc.hexdigest()
