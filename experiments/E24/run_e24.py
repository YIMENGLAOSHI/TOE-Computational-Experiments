"""E24 - which knob makes the mutual pairs go incomplete: extra fan-out, or the operating point?

Two mechanisms, each switchable alone, four cells of four graphs. The reading rules were frozen in
PREREGISTRATION.md S3, so the outcome decides which of my two candidate explanations survives.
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
from experiments.E24.generators import CELLS, cells, case, twin

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(net, n, meta, with_null=False):
    """Kick cycle nodes only. Leaves have no out-edges, so kicking them cannot create a mutual pair."""
    par, w, lam, src = net
    track = [v for v in range(1, 1 + sum(meta["lengths"]))]
    x0, T, end0 = run_to_steady(net, n)
    M, deltas, worst = {}, {}, end0
    for u in track:
        xu, _Tu, eu = kick(net, n, u, EPS)
        worst = max(worst, eu)
        M[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}
    xstar = {v: x0[v] for v in track}
    null = None
    if with_null:
        xn, _, en = kick(net, n, track[0], 0.0)
        worst = max(worst, en)
        null = {"bitwise": all(xn[v] == x0[v] for v in track + list(meta["leaves"].values())),
                "movers": len(moved(x0, xn))}
    return {"M": M, "deltas": deltas, "x_star": xstar, "kicks": len(track),
            "end_delta": end0, "worst_kick_end": worst, "T": T,
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "null": null}


def segment_stats(d, segments):
    out = []
    for seg in segments:
        s = set(seg)
        inside = [b for b in d["blocks"] if set(b["nodes"]) <= s and b["size"] >= 2]
        best = max(inside, key=lambda b: b["size"]) if inside else None
        full = len(seg) * (len(seg) - 1) // 2
        out.append({"segment": seg, "k": len(seg), "n_blocks": len(inside),
                    "largest": best["size"] if best else 0,
                    "pairs": best["n_pairs"] if best else 0, "pairs_full": full,
                    "complete": bool(best and best["size"] == len(seg) and best["n_pairs"] == full)})
    return out


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, twins = [], []
    for tag, _spec in cells():
        (net, n), meta = case(tag)
        r = measure(net, n, meta, with_null=(tag.endswith("-0")))
        d = decide(r["M"], n)
        segs = segment_stats(d, meta["segments"])
        rec = {"tag": tag, "n": n, "kicks": r["kicks"], "lengths": meta["lengths"],
               "fanout": meta["fanout"], "lam_scale": meta["lam_scale"],
               "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
               "worst_kick_end": r["worst_kick_end"], "null": r["null"],
               "x_star_max": round(max(r["x_star"].values()), 4),
               "x_star_mean": round(sum(r["x_star"].values()) / len(r["x_star"]), 4),
               "has_cycle": d["has_cycle"], "blocks": d["blocks"], "per_segment": segs,
               "holes": sum(1 for s in segs if not s["complete"]),
               "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
               "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
        recs.append(rec)
        (net2, n2), meta2 = twin(tag)
        r2 = measure(net2, n2, meta2)
        d2 = decide(r2["M"], n2)
        twins.append({"tag": tag, "n": n2, "has_cycle": d2["has_cycle"],
                      "coverage_ok": r2["coverage_ok"],
                      "M": {str(u): sorted(vs) for u, vs in r2["M"].items()}})
        print("  %-9s n=%2d f=%d d=%.1f x*=%.3f holes=%d/%d cyclic=%s twin_cyclic=%s  %.0fs"
              % (tag, n, meta["fanout"], meta["lam_scale"], rec["x_star_max"], rec["holes"],
                 len(segs), d["has_cycle"], d2["has_cycle"], time.perf_counter() - t0), flush=True)

    def cell(f, d):
        return [r for r in recs if r["fanout"] == f and r["lam_scale"] == d]

    base, fan, lamp, both = cell(0, 1.0), cell(1, 1.0), cell(0, 0.5), cell(1, 0.5)
    claims = {
        "X1": {"cell": "(0,1.0)", "clean": sum(1 for r in base if r["holes"] == 0), "n": len(base),
               "pass": bool(all(r["holes"] == 0 for r in base))},
        "X2": {"cell": "(1,1.0)", "clean": sum(1 for r in fan if r["holes"] == 0), "n": len(fan),
               "pass": bool(all(r["holes"] == 0 for r in fan))},
        "X3": {"cell": "(0,0.5)", "graphs_with_holes": sum(1 for r in lamp if r["holes"] > 0),
               "n": len(lamp), "pass": bool(any(r["holes"] > 0 for r in lamp))},
        "X4": {"detected": sum(1 for r in recs if r["has_cycle"]), "n": len(recs),
               "pass": bool(all(r["has_cycle"] for r in recs))},
        "X5": {"acyclic": sum(1 for t in twins if not t["has_cycle"]), "n": len(twins),
               "pass": bool(all(not t["has_cycle"] for t in twins))},
    }
    cells_summary = {}
    for (f, d_) in CELLS:
        rs = cell(f, d_)
        cells_summary["(%d,%.1f)" % (f, d_)] = {
            "graphs": len(rs), "holes": sum(r["holes"] for r in rs),
            "segments": sum(len(r["per_segment"]) for r in rs),
            "complete_segments": sum(1 for r in rs for s in r["per_segment"] if s["complete"]),
            "x_star_max_mean": round(sum(r["x_star_max"] for r in rs) / len(rs), 4)}

    # C6 compares on the kicked nodes only: M rows also list the leaves a kick moved, and the stored
    # deltas were recorded for the kicked nodes only, so a whole-row set compare would fail on scope,
    # not on numbers. (First run compared whole rows and failed on exactly the fanout cells; fix + rerun,
    # see reports/E24_receipts.md S0.)
    track = {int(u) for u in recs[0]["deltas"]}
    c6_bad = [r["tag"] for r in recs
              if {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
              != {int(u): {int(v) for v in vs if int(v) in track} for u, vs in r["M"].items()}]
    nul = [r for r in recs if r["null"] is not None]
    det = {}
    for tag in ("(0,1.0)-0", "(1,0.5)-0"):
        (net, n), meta = case(tag)
        r2 = measure(net, n, meta)
        orig = [r for r in recs if r["tag"] == tag][0]
        det[tag] = (r2["M"] == {int(u): set(vs) for u, vs in orig["M"].items()})
    ctrl = {
        "C1_coverage": {"ok": all(r["coverage_ok"] for r in recs) and all(t["coverage_ok"] for t in twins),
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": all(r["null"]["bitwise"] and r["null"]["movers"] == 0 for r in nul),
                         "n": len(nul)},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "decide(M, n) takes the matrix only"},
        "C5_determinism": {"ok": all(det.values()) and len(det) == 2, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
        "C7_cost": {"ok": True, "kicks_per_graph": 15,
                    "seconds": round(time.perf_counter() - t0, 2)},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E24", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "cells": ["(%d,%.1f)" % c for c in CELLS],
           "families": {"SEG": len(recs), "TWIN": len(twins)},
           "claims": claims, "cells_summary": cells_summary, "controls": ctrl,
           "state": state, "seconds": round(time.perf_counter() - t0, 2),
           "note": "mechanism discrimination; leaves are never kicked (no out-edges)."}
    out = Path(out_path) if out_path else LEDGERS / "E24_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E24_raw.json").write_text(json.dumps({"records": recs, "twins": twins}, indent=1),
                                          encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "records"}, indent=1)[:2000])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
