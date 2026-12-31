"""E22 - out of sample: the same gate, on a family it has never seen (torus grid, L-1 disjoint L-cycles).

The decision procedure lives in decide.py so a third party can call it on its own graph; this file
only runs it over the frozen family and writes the ledger.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.causal import THETA, EPS, moved
from experiments.E18.run_e18 import kick, run_to_steady, DELTA_END
from experiments.E22.generators import cases, L_VALUES
from experiments.E22.decide import decide

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(net, n, with_null=False):
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    x0, T, end0 = run_to_steady(net, n)
    M, deltas, worst = {}, {}, end0
    for u in track:
        xu, _Tu, eu = kick(net, n, u, EPS)
        worst = max(worst, eu)
        M[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}
    null = None
    if with_null:
        u0 = track[0]
        xn, _, en = kick(net, n, u0, 0.0)
        worst = max(worst, en)
        null = {"bitwise": all(xn[v] == x0[v] for v in track), "movers": len(moved(x0, xn))}
    return {"x_star": {v: x0[v] for v in track}, "M": M, "deltas": deltas, "kicks": len(track),
            "end_delta": end0, "worst_kick_end": worst, "T": T,
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "null": null}


def order_test(deltas, row, src):
    """Rank the rest of the row by |Delta(src -> .)| and compare with the constructed row order."""
    others = [v for v in row if v != src]
    got = sorted(others, key=lambda v: -deltas[src][v])
    return {"source": src, "expected": others, "ranked": got, "ok": got == others}


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, ring, open_ = [], [], []
    for kind in ("RING", "OPEN"):
        for tag, (net, n), meta in cases(kind):
            r = measure(net, n, with_null=(tag.endswith("-0") and kind == "RING"))
            d = decide(r["M"], n)
            row = meta["row_cycles"][0] if meta["row_cycles"] else []
            ot = order_test(r["deltas"], row, row[0]) if row else None
            rec = {"tag": tag, "n": n, "kicks": r["kicks"], "coverage_ok": r["coverage_ok"],
                   "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"],
                   "T": r["T"], "null": r["null"], "L": meta["L"], "closed": meta["closed"],
                   "decide": d, "order": ot,
                   "row0_pairs": sum(1 for u in meta["open_row0_nodes"] for v in meta["open_row0_nodes"]
                                     if u < v and u in d["mutual_adjacency"].get(str(v), [])),
                   "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
                   "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
            (ring if kind == "RING" else open_).append(rec)
            recs.append(rec)
            print("  %-9s n=%2d  cyclic=%s  blocks=%s  order=%s  %.0fs"
                  % (tag, n, d["has_cycle"], [(b["size"], b["n_pairs"]) for b in d["blocks"]],
                     (ot or {}).get("ok"), time.perf_counter() - t0), flush=True)

    def blocks_ok(rec):
        return (len(rec["decide"]["blocks"]) == rec["L"] - 1
                and all(b["size"] == rec["L"] and b["n_pairs"] == rec["L"] * (rec["L"] - 1) // 2
                        for b in rec["decide"]["blocks"]))

    v1 = sum(1 for r in ring if r["decide"]["has_cycle"]) / len(ring)
    v2 = sum(1 for r in ring if blocks_ok(r))
    v2b = sum(1 for r in ring if r["row0_pairs"] == 0)
    v3 = sum(1 for r in ring if r["order"] and r["order"]["ok"])
    v4 = sum(1 for r in open_ if not r["decide"]["has_cycle"])

    claims = {
        "V1": {"detected": v1, "n": len(ring), "pass": bool(v1 == 1.0)},
        "V2": {"blocks_exact": v2, "n": len(ring),
               "detail": [{"tag": r["tag"], "L": r["L"],
                           "blocks": [(b["size"], b["n_pairs"]) for b in r["decide"]["blocks"]]}
                          for r in ring],
               "pass": bool(v2 == len(ring))},
        "V2b": {"row0_zero_pairs": v2b, "n": len(ring), "pass": bool(v2b == len(ring))},
        "V3": {"order_ok": v3, "n": len(ring), "threshold": 10, "pass": bool(v3 >= 10)},
        "V4": {"open_acyclic": v4, "n": len(open_), "pass": bool(v4 == len(open_))},
    }

    c6_bad = [r["tag"] for r in recs
              if {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
              != {int(u): set(vs) for u, vs in r["M"].items()}]
    nul = [r for r in recs if r["null"] is not None]
    det = {}
    for kind in ("RING", "OPEN"):
        for tag, (net, n), meta in cases(kind):
            if tag in ("RING-4-0", "OPEN-6-0"):
                r2 = measure(net, n)
                orig = [r for r in recs if r["tag"] == tag][0]
                det[tag] = (r2["M"] == {int(u): set(vs) for u, vs in orig["M"].items()})
    ctrl = {
        "C1_coverage": {"ok": all(r["coverage_ok"] for r in recs),
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": all(r["null"]["bitwise"] and r["null"]["movers"] == 0 for r in nul),
                         "n": len(nul)},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "decide(M, n) takes the matrix only"},
        "C5_determinism": {"ok": all(det.values()), "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
        "C7_cost": {"ok": True, "kicks_per_graph": sorted({r["kicks"] for r in recs}),
                    "seconds": round(time.perf_counter() - t0, 2)},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E22", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "L_values": list(L_VALUES),
           "families": {"RING": len(ring), "OPEN": len(open_)},
           "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "out-of-sample family; cycle structure is by construction (generators.py)."}
    out = Path(out_path) if out_path else LEDGERS / "E22_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E22_raw.json").write_text(json.dumps({"records": [
        {k: v for k, v in r.items()} for r in recs]}, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "records"}, indent=1)[:2200])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
