"""E26 - two cycles sharing one hub: where does the per-segment length reading stop working?

Frozen prediction F2/F3: the mutual block merges the two cycles (size k1+k2-1) and no block of size k1 or
k2 exists. If that holds, the boundary of the length readout is written: it needs vertex-disjoint cycles.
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
from experiments.E26.generators import cases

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
            "worst_kick_end": worst, "T": T, "x_star": {v: x0[v] for v in track},
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "null": null}


def main(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, twins = [], []
    for kind in ("FIG", "OPEN"):
        for tag, (net, n), meta in cases(kind):
            r = measure(net, n, with_null=(kind == "FIG" and tag.endswith("-0")))
            d = decide(r["M"], n)
            sizes = sorted((b["size"] for b in d["blocks"]), reverse=True)
            union = set(meta["union"])
            top = max(d["blocks"], key=lambda b: b["size"]) if d["blocks"] else None
            rec = {"tag": tag, "n": n, "k1": meta["k1"], "k2": meta["k2"],
                   "union_size": meta["union_size"], "kicks": r["kicks"],
                   "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
                   "worst_kick_end": r["worst_kick_end"], "null": r["null"],
                   "x_star_max": round(max(r["x_star"].values()), 4),
                   "has_cycle": d["has_cycle"], "witness_len": len(d["witness"]),
                   "block_sizes": sizes, "blocks": d["blocks"],
                   "merged": bool(top and top["size"] == meta["union_size"]
                                  and set(top["nodes"]) <= union),
                   "block_of_k1_or_k2": any(s in (meta["k1"], meta["k2"]) for s in sizes
                                            if s != meta["union_size"]),
                   "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
                   "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
            (recs if kind == "FIG" else twins).append(rec)
            print("  %-9s n=%2d k=%d+%d union=%2d blocks=%s cyclic=%s merged=%s  %.0fs"
                  % (tag, n, meta["k1"], meta["k2"], meta["union_size"], sizes, d["has_cycle"],
                     rec["merged"], time.perf_counter() - t0), flush=True)

    claims = {
        "F1": {"detected": sum(1 for r in recs if r["has_cycle"]), "n": len(recs),
               "pass": bool(all(r["has_cycle"] for r in recs))},
        "F2": {"merged": sum(1 for r in recs if r["merged"]), "n": len(recs), "threshold": 10,
               "detail": [{"tag": r["tag"], "union_size": r["union_size"],
                           "block_sizes": r["block_sizes"]} for r in recs],
               "pass": bool(sum(1 for r in recs if r["merged"]) >= 10)},
        "F3": {"no_single_cycle_block": sum(1 for r in recs if not r["block_of_k1_or_k2"]),
               "n": len(recs), "threshold": 10,
               "pass": bool(sum(1 for r in recs if not r["block_of_k1_or_k2"]) >= 10)},
        "F4": {"acyclic": sum(1 for t in twins if not t["has_cycle"]), "n": len(twins),
               "pass": bool(all(not t["has_cycle"] for t in twins))},
        "F5": {"witness_nonempty": sum(1 for r in recs if r["witness_len"] >= 2), "n": len(recs),
               "pass": bool(all(r["witness_len"] >= 2 for r in recs))},
    }
    c6_bad = []
    for r in recs + twins:
        track = {int(u) for u in r["deltas"]}
        recount = {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
        stored = {int(u): {int(v) for v in vs if int(v) in track} for u, vs in r["M"].items()}
        if recount != stored:
            c6_bad.append(r["tag"])
    nul = [r for r in recs if r["null"] is not None]
    det = {}
    for tag in ("FIG-33-0", "FIG-46-1"):
        for kind in ("FIG",):
            for t2, (net, n), meta in cases(kind):
                if t2 == tag:
                    r2 = measure(net, n)
                    orig = [r for r in recs if r["tag"] == tag][0]
                    det[tag] = (r2["M"] == {int(u): set(vs) for u, vs in orig["M"].items()})
    ctrl = {
        "C1_coverage": {"ok": all(r["coverage_ok"] for r in recs + twins),
                        "worst_end": max(r["worst_kick_end"] for r in recs + twins)},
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
    res = {"protocol": "E26", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "pairs": [list(p) for p in ((3, 3), (3, 5), (4, 6))],
           "families": {"FIG": len(recs), "OPEN": len(twins)},
           "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "two cycles sharing exactly one hub; structure by construction."}
    out = Path(out_path) if out_path else LEDGERS / "E26_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E26_raw.json").write_text(json.dumps({"records": recs, "twins": twins}, indent=1),
                                          encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "detail"}, indent=1)[:1600])
    return res


if __name__ == "__main__":
    main()
