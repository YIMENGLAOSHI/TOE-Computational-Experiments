"""Post-hoc on E22 (preregistered: False).

The pre-registered V2 asked the mutual graph to *partition* into L-1 complete blocks. It does not:
9 of 12 graphs have a row where the loop's response died locally. This file asks the narrower
question the protocol actually cares about -- is the cycle length readable? -- with three readouts,
and reports every one of them rather than picking the winner after the fact.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.run_e18 import run_to_steady
from experiments.E22.generators import cases

LEDGERS = _ROOT / "evidence" / "ledgers"


def main():
    raw = {r["tag"]: r for r in json.loads((LEDGERS / "E22_raw.json").read_text())["records"]}
    out = {"preregistered": False,
           "source": "evidence/ledgers/E22_raw.json (M) + steady states (x*)",
           "note": "no kicks are repeated; only run_to_steady is called to read x*",
           "graphs": []}
    for tag, (net, n), meta in cases("RING"):
        L, r = meta["L"], raw[tag]
        x0, _T, _e = run_to_steady(net, n)
        M = {int(u): set(vs) for u, vs in r["M"].items()}
        rows = []
        for row in meta["row_cycles"]:
            deg = [len([w for w in row if w != v and w in M.get(v, ()) and v in M.get(w, ())])
                   for v in row]
            k_max = L * (L - 1) // 2
            rows.append({"row": row[0] // L, "pairs": sum(deg) // 2, "pairs_max": k_max,
                         "x_min": round(min(x0[v] for v in row), 4),
                         "x_max": round(max(x0[v] for v in row), 4), "deg": deg,
                         "complete": sum(deg) // 2 == k_max})
        blocks = r["decide"]["blocks"]
        big = [b["size"] for b in blocks if b["size"] >= 3]
        modal = max(set(big), key=big.count) if big else 0
        out["graphs"].append({"tag": tag, "L": L, "rows": rows,
                              "strict_blocks": bool(len(blocks) == L - 1
                                                    and all(b["size"] == L
                                                            and b["n_pairs"] == L * (L - 1) // 2
                                                            for b in blocks)),
                              "modal_block": modal,
                              "largest_block": max([b["size"] for b in blocks], default=0)})
    out["summary"] = {
        "graphs": len(out["graphs"]),
        "all_rows_complete": sum(1 for g in out["graphs"] if all(r["complete"] for r in g["rows"])),
        "strict_blocks_correct": sum(1 for g in out["graphs"] if g["strict_blocks"]),
        "modal_block_correct": sum(1 for g in out["graphs"] if g["modal_block"] == g["L"]),
        "largest_block_correct": sum(1 for g in out["graphs"] if g["largest_block"] == g["L"]),
        "holes_per_graph": {g["tag"]: sum(1 for r in g["rows"] if not r["complete"])
                            for g in out["graphs"]},
        "rows_total": sum(len(g["rows"]) for g in out["graphs"]),
        "rows_complete": sum(1 for g in out["graphs"] for r in g["rows"] if r["complete"]),
    }
    dest = LEDGERS / "E22_posthoc.json"
    dest.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["summary"], indent=1))
    for g in out["graphs"]:
        print(g["tag"], "L=%d" % g["L"], "strict=%s" % g["strict_blocks"],
              "modal=%d largest=%d" % (g["modal_block"], g["largest_block"]),
              "holes=%d" % sum(1 for r in g["rows"] if not r["complete"]))
    return out


if __name__ == "__main__":
    main()
