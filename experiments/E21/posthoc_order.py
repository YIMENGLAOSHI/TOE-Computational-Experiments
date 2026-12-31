"""E21 post-hoc - NOT preregistered. The frozen rule (E21 PREREGISTRATION.md 2) ranks, it cannot close a
loop, so T3/T4-order failed by construction. This file measures the question the frozen rule was trying
to ask: does the magnitude ranking from a cycle node reproduce the cyclic order?

Kept separate on purpose: nothing here may be cited as a preregistered result.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

E19_RAW = _ROOT / "evidence" / "ledgers" / "E19_raw.json"
OUT = _ROOT / "evidence" / "ledgers" / "E21_posthoc.json"


def order_from_source(deltas, path, src):
    """Rank the other cycle nodes by |Delta(src -> .)| descending and compare with the cycle order."""
    k = len(path) - 1
    i = path[:-1].index(src)
    expect = [path[(i + j) % k] for j in range(1, k)]
    got = sorted(expect, key=lambda v: -deltas[str(src)][str(v)])
    return {"source": src, "expected": expect, "ranked": got, "ok": got == expect}


def run():
    raw = json.loads(E19_RAW.read_text("utf-8"))
    cyc = [r for r in raw["records"] if r["planted"]["planted"]]
    per_k, detail = {}, []
    for k in (2, 3, 4, 6):
        graphs = [r for r in cyc if r["planted"]["k"] == k]
        cases = n_ok = graphs_all = 0
        for r in graphs:
            path = r["planted"]["cycle_path"]
            outs = [order_from_source(r["deltas"], path, a) for a in path[:-1]]
            cases += len(outs)
            n_ok += sum(1 for o in outs if o["ok"])
            graphs_all += 1 if all(o["ok"] for o in outs) else 0
            detail.append({"tag": r["tag"], "k": k, "all_sources_ok": all(o["ok"] for o in outs),
                           "cases": outs})
        per_k[k] = {"graphs": len(graphs), "graphs_all_sources_ok": graphs_all,
                    "source_cases": cases, "source_cases_ok": n_ok}
    trunc = [r for r in cyc if r["planted"]["k"] == 6 and r["gate"]["n_mutual_pairs"] < 15]
    trunc_ok = sum(1 for d in detail if d["tag"] in {r["tag"] for r in trunc} and d["all_sources_ok"])
    res = {"protocol": "E21-posthoc", "preregistered": False,
           "source": "evidence/ledgers/E19_raw.json", "per_k": per_k,
           "truncated_graphs": [r["tag"] for r in trunc],
           "truncated_all_sources_ok": trunc_ok,
           "detail": detail,
           "note": "not a preregistered claim; T3 in reports/E21_receipts.md failed as frozen."}
    OUT.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "detail"}, indent=1))
    return res


if __name__ == "__main__":
    run()
