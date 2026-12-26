#!/usr/bin/env python3
"""Backward-compatibility probe: recompute a cheap E01 cell fresh and compare it to the
aggregate baked into data/derived/E01_cells.json.

Model-layer edits (E03 added directional weights to the same cascade) must not move the
already-published numbers. If they do, either the edit changed shared physics or the cached
receipts are stale - both are reasons to stop and re-derive, not to keep going.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E01"))

import run_e01                                              # noqa: E402

CHECKS = [("lattice_dag_d1", 64), ("sprinkling_d1", 128)]
TOL = {"v_eff": 1e-9, "violation_rate": 0.0, "influence_fraction": 1e-9,
        "log_gain_slope": 1e-9}


def main() -> int:
    cached_file = ROOT / "data" / "derived" / "E01_cells.json"
    if not cached_file.exists():
        print("no cached E01 cells to compare against - skipping")
        return 0
    cached = json.loads(cached_file.read_text("utf-8"))
    bad = []
    for fam, n in CHECKS:
        k = f"{fam}:N={n}"
        if k not in cached:
            continue
        fresh = run_e01.eval_cell(fam, n)
        for metric, tol in TOL.items():
            a, b = cached[k].get(metric), fresh.get(metric)
            if a is None or b is None:
                continue
            if abs(a - b) > max(tol, 1e-12):
                bad.append({"cell": k, "metric": metric, "cached": a, "fresh": b})
        print(f"  {k:26s} v_eff cached={cached[k].get('v_eff')} fresh={fresh.get('v_eff')}")
    if bad:
        print(json.dumps({"drift": bad}, indent=1))
        return 1
    print("no drift: shared model layer is backward compatible")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
