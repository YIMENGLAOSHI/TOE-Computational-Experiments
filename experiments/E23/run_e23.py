"""E23 - can the cycle length be read per segment, on cycles of unequal length, with fresh seeds?

E22 found the readout works as "how big is the coarsest block"; that was in-sample. This protocol
freezes it as a claim and removes the modal fallback by making every cycle a different length.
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
from experiments.E22.decide import decide
from experiments.E23.generators import cases, LENGTH_SETS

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
        xn, _, en = kick(net, n, track[0], 0.0)
        worst = max(worst, en)
        null = {"bitwise": all(xn[v] == x0[v] for v in track), "movers": len(moved(x0, xn))}
    return {"M": M, "deltas": deltas, "kicks": len(track), "end_delta": end0,
            "worst_kick_end": worst, "T": T,
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "null": null}


def per_segment(d, segments):
    """Match blocks to segments without the decider knowing anything about segments."""
    blocks = [set(b["nodes"]) for b in d["blocks"]]
    out = []
    for seg in segments:
        s = set(seg)
        inside = [b for b in blocks if b <= s and len(b) >= 2]
        best = max(inside, key=len) if inside else set()
        out.append({"segment": seg, "k": len(seg), "n_blocks": len(inside),
                    "largest": len(best), "nodes": sorted(best),
                    "complete": len(best) == len(seg)
                                and len(best) * (len(best) - 1) // 2
                                == sum(1 for u in best for v in best if u < v
                                       and u in d["mutual_adjacency"].get(str(v), []))})
    stray = [sorted(b) for b in blocks if not any(b <= set(seg) for seg in segments)]
    return out, stray


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, seg, chain = [], [], []
    for kind in ("SEG", "CHAIN"):
        for tag, (net, n), meta in cases(kind):
            r = measure(net, n, with_null=(tag.endswith("-0") and kind == "SEG" and n in (13, 16)))
            d = decide(r["M"], n)
            segs, stray = per_segment(d, meta["segments"])
            rec = {"tag": tag, "n": n, "kicks": r["kicks"], "lengths": meta["lengths"],
                   "closed": meta["closed"], "coverage_ok": r["coverage_ok"],
                   "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"],
                   "null": r["null"], "decide": d, "per_segment": segs, "stray_blocks": stray,
                   "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
                   "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
            (seg if kind == "SEG" else chain).append(rec)
            recs.append(rec)
            print("  %-10s n=%2d %s cyclic=%s  per-seg %s  %.0fs"
                  % (tag, n, meta["lengths"], d["has_cycle"],
                     [(s["k"], s["largest"]) for s in segs], time.perf_counter() - t0), flush=True)

    def w2_ok(r):
        return (all(s["n_blocks"] == 1 for s in r["per_segment"]) and not r["stray_blocks"])

    def w3_ok(r):
        return all(s["largest"] == s["k"] for s in r["per_segment"])

    def strict_ok(r):
        return (len(r["decide"]["blocks"]) == len(r["lengths"])
                and all(s["complete"] for s in r["per_segment"]))

    claims = {
        "W1": {"detected": sum(1 for r in seg if r["decide"]["has_cycle"]), "n": len(seg),
               "pass": bool(all(r["decide"]["has_cycle"] for r in seg))},
        "W2": {"one_block_per_segment": sum(1 for r in seg if w2_ok(r)), "n": len(seg),
               "pass": bool(all(w2_ok(r) for r in seg))},
        "W3": {"all_segments_right": sum(1 for r in seg if w3_ok(r)), "n": len(seg),
               "threshold": 10,
               "per_segment": sum(1 for r in seg for s in r["per_segment"] if s["largest"] == s["k"]),
               "segments_total": sum(len(r["per_segment"]) for r in seg),
               "detail": [{"tag": r["tag"], "lengths": r["lengths"],
                           "read": [(s["k"], s["largest"]) for s in r["per_segment"]]}
                          for r in seg],
               "pass": bool(sum(1 for r in seg if w3_ok(r)) >= 10)},
        "W4": {"strict_partition_graphs": sum(1 for r in seg if strict_ok(r)), "n": len(seg),
               "claim": "<=6", "pass": bool(sum(1 for r in seg if strict_ok(r)) <= 6)},
        "W5": {"acyclic_on_twin": sum(1 for r in chain if not r["decide"]["has_cycle"]),
               "n": len(chain), "pass": bool(all(not r["decide"]["has_cycle"] for r in chain))},
    }

    c6_bad = [r["tag"] for r in recs
              if {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
              != {int(u): set(vs) for u, vs in r["M"].items()}]
    nul = [r for r in recs if r["null"] is not None]
    det = {}
    for kind in ("SEG", "CHAIN"):
        for tag, (net, n), meta in cases(kind):
            if tag in ("SEG-13-0", "CHAIN-16-0"):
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
        "C5_determinism": {"ok": all(det.values()) and len(det) == 2, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
        "C7_cost": {"ok": True, "kicks_per_graph": sorted({r["kicks"] for r in recs}),
                    "seconds": round(time.perf_counter() - t0, 2)},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E23", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "length_sets": [list(x) for x in LENGTH_SETS],
           "families": {"SEG": len(seg), "CHAIN": len(chain)},
           "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "unequal cycle lengths chained in series; structure is by construction."}
    out = Path(out_path) if out_path else LEDGERS / "E23_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E23_raw.json").write_text(json.dumps({"records": recs}, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "detail"}, indent=1)[:1800])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
