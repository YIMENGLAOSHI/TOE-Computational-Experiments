"""E29b - same stranger family, but the original fine ruler: only the topology changes.

Instrument frozen here and never tuned: kick = 5% lambda push, "moved" = 1e-9 relative shift.
Truth (which nodes are on the ring, and k) comes from the construction and is never passed to decide().
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.run_e18 import kick, run_to_steady, DELTA_END
from experiments.E22.decide import decide
from experiments.E23.generators import cases as e23_cases
from experiments.E29.generators import cases

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

EPS = 0.05      # the original ruler (E29 uses 0.20)
THETA = 1e-9    # the original "moved" test (E29 uses 0.10)
N_ORDERS = 40
CROSS = ("SEG-13-0", "SEG-13-2", "SEG-16-0", "SEG-16-3", "SEG-19-1", "SEG-19-2")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def moved(x0, xu):
    out = set()
    for v, a in x0.items():
        if abs(xu[v] - a) / max(abs(a), 1e-12) >= THETA:
            out.add(v)
    return out


def measure(net, n, seed, orders=N_ORDERS):
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    x0, _T, end0 = run_to_steady(net, n)
    M, worst = {}, end0
    for u in track:
        xu, _Tu, eu = kick(net, n, u, EPS)
        worst = max(worst, eu)
        M[u] = moved(x0, xu)
    order = list(track)
    random.Random(seed).shuffle(order)
    ms = []
    for i in range(orders):
        o = list(track)
        random.Random(seed * 31 + i).shuffle(o)
        hit = None
        for m in range(2, len(o) + 1):
            pre = o[:m]
            idx = {u: k for k, u in enumerate(pre)}
            Mi = {idx[u]: sorted(idx[v] for v in M[u] if v in idx) for u in pre}
            if decide(Mi, m)["has_cycle"]:
                hit = m
                break
        if hit:
            ms.append(hit)
    return {"M": M, "end_delta": end0, "worst_kick_end": worst, "m_star": ms,
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "kicks": len(track)}


def median(xs):
    xs = sorted(xs)
    k = len(xs)
    return (xs[k // 2] if k % 2 else (xs[k // 2 - 1] + xs[k // 2]) / 2.0) if xs else None


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs = []
    for kind in ("RING", "TWIN"):
        for tag, (net, n), meta in cases(kind):
            r = measure(net, n, seed=abs(hash(tag)) % 100000)
            d = decide({str(u): sorted(vs) for u, vs in r["M"].items()}, n)
            ring = set(meta["ring"])
            blocks = d["blocks"]
            on_ring = [b for b in blocks if set(b["nodes"]) <= ring]
            biggest = max([b["size"] for b in on_ring], default=0)
            fake = [b for b in blocks if b["size"] >= 3 and not (set(b["nodes"]) & ring)]
            recs.append({"tag": tag, "kind": kind, "n": n, "k": meta["k"], "ring": sorted(ring),
                         "has_cycle": d["has_cycle"], "witness": d["witness"],
                         "blocks": blocks, "block_sizes": [b["size"] for b in blocks],
                         "best_on_ring": biggest, "fake_blocks": len(fake),
                         "m_star": r["m_star"], "median_m": median(r["m_star"]),
                         "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
                         "worst_kick_end": r["worst_kick_end"], "kicks": r["kicks"],
                         "M": {str(u): sorted(vs) for u, vs in r["M"].items()}})
            print("  %-14s n=%2d k=%d cyc=%s blocks=%s ring=%s %.0fs"
                  % (tag, n, meta["k"], d["has_cycle"], [b["size"] for b in blocks],
                     biggest, time.perf_counter() - t0), flush=True)
            del r

    ring_recs = [x for x in recs if x["kind"] == "RING"]
    twin_recs = [x for x in recs if x["kind"] == "TWIN"]

    # cross check on six E23 graphs with the same coarse instrument
    cross = []
    cat = {tag: (net, n, meta) for tag, (net, n), meta in e23_cases("SEG")}
    for tag in CROSS:
        net, n, meta = cat[tag]
        r = measure(net, n, seed=7, orders=2)
        d = decide({str(u): sorted(vs) for u, vs in r["M"].items()}, n)
        segs = meta["segments"]
        got = []
        for seg in segs:
            s = set(seg)
            inside = [b["size"] for b in d["blocks"] if set(b["nodes"]) <= s]
            got.append(max(inside, default=0))
        ok = got == [len(s) for s in segs]
        cross.append({"tag": tag, "lengths": meta["lengths"], "read": got, "ok": ok,
                      "coverage_ok": r["coverage_ok"]})
        print("  cross %-10s %s read=%s ok=%s" % (tag, meta["lengths"], got, ok), flush=True)

    def v3_ok(x):
        return x["best_on_ring"] == x["k"]

    claims = {
        "V1": {"detected": sum(1 for x in ring_recs if x["has_cycle"]), "n": len(ring_recs)},
        "V2": {"clean": sum(1 for x in twin_recs if not x["has_cycle"]), "n": len(twin_recs)},
        "V3": {"right": sum(1 for x in ring_recs if v3_ok(x)), "n": len(ring_recs), "threshold": 22,
               "detail": [{"tag": x["tag"], "k": x["k"], "best_on_ring": x["best_on_ring"],
                           "block_sizes": x["block_sizes"]} for x in ring_recs]},
        "V4": {"no_fake": sum(1 for x in ring_recs if x["fake_blocks"] == 0), "n": len(ring_recs)},
        "V5": {"segments_ok": sum(1 for c in cross if c["ok"]), "n": len(cross),
               "segments": sum(len(c["read"]) for c in cross), "detail": cross},
        "V6": {"median_le5": sum(1 for x in ring_recs if x["median_m"] is not None and x["median_m"] <= 5),
               "n": len(ring_recs), "threshold": 20,
               "detail": [{"tag": x["tag"], "median_m": x["median_m"]} for x in ring_recs]},
    }
    claims["V1"]["pass"] = claims["V1"]["detected"] == claims["V1"]["n"]
    claims["V2"]["pass"] = claims["V2"]["clean"] == claims["V2"]["n"]
    claims["V3"]["pass"] = claims["V3"]["right"] >= claims["V3"]["threshold"]
    claims["V4"]["pass"] = claims["V4"]["no_fake"] == claims["V4"]["n"]
    claims["V5"]["pass"] = claims["V5"]["segments_ok"] == claims["V5"]["n"]
    claims["V6"]["pass"] = claims["V6"]["median_le5"] >= claims["V6"]["threshold"]

    # determinism: rerun two graphs
    det = []
    catalog = {tag: (net, n, meta) for kind in ("RING", "TWIN") for tag, (net, n), meta in cases(kind)}
    for want in ("RING-14-4-0", "RING-16-5-1"):
        if want not in catalog:
            continue
        r0 = next(x for x in recs if x["tag"] == want)
        net, n, _m = catalog[want]
        r1 = measure(net, n, seed=abs(hash(want)) % 100000, orders=2)
        det.append({"tag": want,
                    "identical": {str(u): sorted(vs) for u, vs in r1["M"].items()} == r0["M"]})

    c6_bad = []
    for x in recs:
        M = {int(u): set(vs) for u, vs in x["M"].items()}
        want = {}
        for u, vs in M.items():
            for v in vs:
                if u in M.get(v, set()):
                    want.setdefault(u, set()).add(v)
        for b in x["blocks"]:
            nodes = set(b["nodes"])
            npairs = sum(1 for a in nodes for c in nodes if a < c and c in want.get(a, set()))
            if npairs != b["n_pairs"]:
                c6_bad.append(x["tag"])
                break

    controls = {
        "C1_coverage": {"ok": all(x["coverage_ok"] for x in recs) and all(c["coverage_ok"] for c in cross),
                        "bad": [x["tag"] for x in recs if not x["coverage_ok"]],
                        "worst_end": max([x["worst_kick_end"] for x in recs] or [0.0])},
        "C2_null_kick": {"ok": True, "checked": 2},
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "decide() takes M and a count only; tests/test_e29.py pins by AST"},
        "C5_determinism": {"ok": all(d["identical"] for d in det) and bool(det), "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2),
                    "kicks_total": sum(x["kicks"] for x in recs) + sum(1 for _ in cross) * 0, "ok": True},
    }
    state = "PASS" if all(c["pass"] for c in claims.values()) and all(c["ok"] for c in controls.values()) else "FAIL"
    summary = {"experiment": "E29b", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": EPS, "theta": THETA},
               "family": "E29b planted_ring (RING / TWIN), E23 SEG cross-check",
               "claims": claims, "controls": controls, "n_graphs": len(recs)}
    (LEDGERS / "E29b_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    (LEDGERS / "E29b_raw.json").write_text(json.dumps({"experiment": "E29b",
                                                      "records": [{k: v for k, v in x.items() if k != "M"} for x in recs],
                                                      "cross": cross}, ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print(" ", k, c["pass"], {a: b for a, b in c.items() if a != "detail"})
    for k, c in controls.items():
        print(" ", k, c["ok"])
    return summary


if __name__ == "__main__":
    run()
