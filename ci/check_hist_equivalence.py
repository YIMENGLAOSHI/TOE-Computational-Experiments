#!/usr/bin/env python3
"""The gate for P0: does the ring-buffered history reproduce the frozen runs bit for bit?

`toe_cx.hist_ring.HistRing` replaces the Python list-of-lists history in `LocalCausalDAG.step`. The
only reason it is allowed to exist is memory (a list row at n=75,625 costs ~1.4 MB and the m=1024 rung
that would decide L needs >3 GB), and the only condition for allowing it is that **no number moves**.
This script is that condition, on the two rungs that already have committed caches to compare against:

  * ``--m 128``: re-run the linear model through the resumable path and compare with E09b's cached
    ``linear128`` package (the same comparison `experiments/E09e/run_e09e.py --mode equiv` makes, but
    with a fresh run rather than the value cached from the pre-ring code path);
  * ``--m 512``: same, against E09f's cached ``linear512`` package - the rung added by this gate,
    because m=128 alone could hide an error that only appears once the queue actually wraps.

Comparison is field-by-field on ``onset``/``act``/``drive_min`` and the run's metadata, with
``max_time_diff`` required to be exactly 0.0. "Close enough" is not a passing grade here: every verdict
in this repository was produced by these numbers, and an epsilon is a different experiment.

Work is checkpointed per layer (`data/derived/E09e_ckpt_ring<m>.pkl`) and this script can be re-invoked
until the rung completes; partial state lives in `data/derived/hist_ring_equiv.json`.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_HERE = ROOT / "ci"
sys.path.insert(0, str(ROOT))
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d", "E09e")):
    sys.path.insert(0, str(_p))

import run_e09 as E09                                          # noqa: E402
import run_e09b as E09B                                        # noqa: E402
import run_e09e as E09E                                        # noqa: E402
from toe_cx.contract import utcnow                             # noqa: E402

DERIVED = ROOT / "data" / "derived"
PARTIAL = DERIVED / "hist_ring_equiv.json"
LEDGER = ROOT / "evidence" / "ledgers" / "hist_ring_equivalence.json"

#: field-by-field, because each one fails on its own: the times are the physics, the metadata is the
#: identity of the run that produced them (a "match" with a different node set is not a match).
FIELDS = ("onset", "act", "drive_min", "nodes", "src", "graph_n", "bars", "extent", "t_end", "m",
          "linear")


def reference(m: int) -> dict | None:
    if m == 128:
        raw = DERIVED / "E09b_raw.json"
        return (json.loads(raw.read_text("utf-8")) or {}).get("linear128") if raw.exists() else None
    if m == 512:
        raw = DERIVED / "E09f_raw.json"
        return (json.loads(raw.read_text("utf-8")) or {}).get("linear512") if raw.exists() else None
    raise SystemExit(f"no committed cache to compare m={m} against")


def compare(mine: dict, ref: dict, ids: list) -> dict:
    mismatched = [k for k in FIELDS if mine.get(k) != ref.get(k)]
    worst, worst_node = 0.0, None
    for k in ("onset", "act"):
        for v in ids:
            a, b = mine.get(k, {}).get(str(v)), ref.get(k, {}).get(str(v))
            if a is not None and b is not None:
                d = abs(float(a) - float(b))
                if d > worst:
                    worst, worst_node = d, f"{k}:{v}"
    return {"ok": not mismatched and worst == 0.0,
            "field_mismatches": mismatched,
            "max_time_diff": worst,
            "worst_field": worst_node}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--m", type=int, choices=(128, 512), required=True)
    ap.add_argument("--seconds", type=float, default=240.0,
                    help="wall budget for this invocation; re-run to resume from the checkpoint")
    a = ap.parse_args(argv)

    ref = reference(a.m)
    if ref is None:
        print(f"no cached reference for m={a.m}: the gate cannot be satisfied and must not pass")
        return 2
    nodes = E09E.band_nodes()
    ids = sorted(nodes.values())
    tag = f"ring{a.m}"

    part = json.loads(PARTIAL.read_text("utf-8")) if PARTIAL.exists() else {}
    mine = part.get(tag)
    if mine is None:
        mine = E09E.run_resumable(True, ids, T=E09E.T, m=a.m, tag=tag, budget_s=a.seconds)
        if mine is None:
            print(f"m={a.m}: incomplete, resume by re-running this command")
            return 3
        part[tag] = mine
        PARTIAL.write_text(json.dumps(part, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                           "utf-8")

    res = compare(mine, ref, ids)
    led = json.loads(LEDGER.read_text("utf-8")) if LEDGER.exists() else {}
    led["schema"] = "hist_ring_equivalence/1"
    led[f"m{a.m}"] = {**res, "T": E09E.T, "m": a.m, "tag": tag, "seconds_sim": mine.get("seconds"),
                      "reference": ("E09b_raw.linear128" if a.m == 128 else "E09f_raw.linear512"),
                      "generated_at_utc": utcnow()}
    led["ok"] = all(v.get("ok") for k, v in led.items() if k.startswith("m") and isinstance(v, dict))
    LEDGER.write_text(json.dumps(led, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print(f"m={a.m}: ok={res['ok']} mismatches={res['field_mismatches']} "
          f"max_time_diff={res['max_time_diff']!r} worst={res['worst_field']}")
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
