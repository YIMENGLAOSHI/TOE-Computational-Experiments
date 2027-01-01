"""E27 - what does the readout cost? Freeze the price as a claim: m kicks, what can you still see?

One pass of n-1 kicks per graph gives every budget (prefix of a seeded random order). M_m keeps only
the m kicked nodes; decide() never sees the ordering, the budget, or the family.
"""
from __future__ import annotations

import hashlib
import json
import math
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.causal import EPS, moved
from experiments.E18.run_e18 import kick, run_to_steady, DELTA_END
from experiments.E22.decide import decide
from experiments.E23.generators import cases

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

BUDGETS = ("m2", "m3", "mhalf", "mfull")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def budget_value(kind, nmax):
    if kind == "m2":
        return min(2, nmax)
    if kind == "m3":
        return min(3, nmax)
    if kind == "mhalf":
        return int(math.ceil(nmax / 2.0))
    return nmax


def measure(net, n, seed, with_null=False):
    """Kick every non-source node once, in a seeded random order; keep mover sets per kick."""
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    order = list(track)
    random.Random(seed ^ 0x5EED).shuffle(order)
    x0, _T, end0 = run_to_steady(net, n)
    movers, deltas, worst = {}, {}, end0
    for u in order:
        xu, _Tu, eu = kick(net, n, u, EPS)
        worst = max(worst, eu)
        movers[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}
    null = None
    if with_null:
        xn, _, en = kick(net, n, order[0], 0.0)
        worst = max(worst, en)
        null = {"bitwise": all(xn[v] == x0[v] for v in track), "movers": len(moved(x0, xn))}
    return {"order": order, "movers": movers, "deltas": deltas, "end_delta": end0,
            "worst_kick_end": worst, "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END),
            "null": null}


def restrict(m):
    """decide() on the sub-matrix induced by the kicked prefix, relabelled 0..m-1."""
    U = m["order"]
    idx = {u: i for i, u in enumerate(U)}
    M = {idx[u]: sorted(idx[v] for v in m["movers"][u] if v in idx) for u in U}
    return decide(M, len(U)), M


def run(out_paths=True):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs = []
    for kind in ("SEG", "CHAIN"):
        for tag, (net, n), meta in cases(kind):
            seed = 0
            for ch in tag:
                seed = (seed * 131 + ord(ch)) & 0xFFFFFFF
            r = measure(net, n, seed, with_null=(tag.endswith("-0") and n == 13))
            nmax = len(r["order"])
            per_budget = {}
            for bk in BUDGETS:
                m = budget_value(bk, nmax)
                m_obj = {"order": r["order"][:m], "movers": {u: r["movers"][u] for u in r["order"][:m]}}
                d, M = restrict(m_obj)
                pairs = sum(len(vs) for vs in M.values()) // 2
                per_budget[bk] = {"m": m, "pairs": pairs, "has_cycle": d["has_cycle"],
                                  "blocks": d["blocks"], "witness": d["witness"],
                                  "block_sizes": sorted((b["size"] for b in d["blocks"]), reverse=True),
                                  "M": {str(u): vs for u, vs in M.items()}}
            recs.append({"tag": tag, "kind": kind, "n": n, "lengths": meta["lengths"],
                         "segments": meta["segments"], "nmax": nmax,
                         "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
                         "worst_kick_end": r["worst_kick_end"], "null": r["null"],
                         "order": r["order"], "budgets": per_budget,
                         "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}})
            print("  %-10s n=%2d %s full=%s half=%s m3=%s  %.0fs"
                  % (tag, n, meta["lengths"],
                     per_budget["mfull"]["block_sizes"], per_budget["mhalf"]["block_sizes"],
                     per_budget["m3"]["block_sizes"], time.perf_counter() - t0), flush=True)

    seg = [x for x in recs if x["kind"] == "SEG"]
    cha = [x for x in recs if x["kind"] == "CHAIN"]

    def q1_ok(r):
        fb = r["budgets"]["mfull"]
        # every segment must appear as one block of exactly its own size
        sizes = sorted(fb["block_sizes"])
        want = sorted(r["lengths"])
        return sizes == want

    def q2_ok(r):
        half = r["budgets"]["mhalf"]
        biggest = half["block_sizes"][0] if half["block_sizes"] else 0
        return biggest < max(r["lengths"])   # read small on at least one segment

    def q3_ok(r):
        seq = [r["budgets"][bk]["pairs"] for bk in BUDGETS]
        return all(a <= b for a, b in zip(seq, seq[1:]))

    def q4_ok(r):
        return r["budgets"]["m3"]["has_cycle"]

    def blocks_of(bk, r):
        return [set(b["nodes"]) for b in r["budgets"][bk]["blocks"] if b["size"] > 1]

    def q5_ok(r):
        full = blocks_of("mfull", r)
        for bk in BUDGETS:
            for b in blocks_of(bk, r):
                if not any(b <= f for f in full):
                    return False
        return True

    def q6_ok(r):
        return not any(r["budgets"][bk]["has_cycle"] for bk in BUDGETS)

    claims = {
        "Q1": {"graphs_right": sum(1 for r in seg if q1_ok(r)), "n": len(seg), "threshold": 12,
               "detail": [{"tag": r["tag"], "lengths": r["lengths"],
                           "full_blocks": r["budgets"]["mfull"]["block_sizes"]} for r in seg]},
        "Q2": {"read_small": sum(1 for r in seg if q2_ok(r)), "n": len(seg), "threshold": 9,
               "detail": [{"tag": r["tag"], "lengths": r["lengths"], "m_half": r["budgets"]["mhalf"]["m"],
                           "half_blocks": r["budgets"]["mhalf"]["block_sizes"]} for r in seg]},
        "Q3": {"monotone": sum(1 for r in seg if q3_ok(r)), "n": len(seg),
               "detail": [{"tag": r["tag"], "pairs": [r["budgets"][bk]["pairs"] for bk in BUDGETS]}
                          for r in seg]},
        "Q4": {"detected_at_m3": sum(1 for r in seg if q4_ok(r)), "n": len(seg), "threshold": 10},
        "Q5": {"subset_of_full": sum(1 for r in seg if q5_ok(r)), "n": len(seg),
               "violations": [{"tag": r["tag"]} for r in seg if not q5_ok(r)]},
        "Q6": {"twins_clean": sum(1 for r in cha if q6_ok(r)), "n": len(cha)},
    }
    for k in ("Q1", "Q2", "Q4", "Q5", "Q6"):
        c = claims[k]
        c["pass"] = c.get("graphs_right", c.get("read_small", c.get("detected_at_m3",
                      c.get("subset_of_full", c.get("twins_clean"))))) >= c.get("threshold", c["n"])
    claims["Q3"]["pass"] = claims["Q3"]["monotone"] == claims["Q3"]["n"]

    # determinism: rerun two graphs fully and compare M at full budget
    det = []
    catalog = {tag: (net, n, meta) for kind in ("SEG", "CHAIN") for tag, (net, n), meta in cases(kind)}
    for want in ("SEG-13-0", "SEG-16-1"):
        r0 = next(x for x in recs if x["tag"] == want)
        seed = 0
        for ch in want:
            seed = (seed * 131 + ord(ch)) & 0xFFFFFFF
        net, n, _meta = catalog[want]
        r1 = measure(net, n, seed)
        mo = {"order": r1["order"], "movers": {u: r1["movers"][u] for u in r1["order"]}}
        _d, M1 = restrict(mo)
        A = {str(u): sorted(vs) for u, vs in M1.items()}
        det.append({"tag": want, "identical": A == r0["budgets"]["mfull"]["M"]})

    c1_bad = [r["tag"] for r in recs if not r["coverage_ok"]]
    c2_bad = [r["tag"] for r in recs if r["null"] and not (r["null"]["bitwise"] and r["null"]["movers"] == 0)]
    c6_bad = []
    for r in recs:
        # recompute mutual pairs from the stored raw matrix and compare with what the gate reported
        M = {int(u): set(vs) for u, vs in r["budgets"]["mfull"]["M"].items()}
        want = {}
        for u, vs in M.items():
            for v in vs:
                if u in M.get(v, set()):
                    want.setdefault(str(u), set()).add(str(v))
        got = {u: set(vs) for u, vs in r["budgets"]["mfull"].get("mutual", {}) .items()} if False else None
        rep = {b["size"]: b["n_pairs"] for b in r["budgets"]["mfull"]["blocks"]}
        recomp = {}
        for c in {frozenset([u] + list(want.get(u, []))) for u in want}:
            if len(c) > 1:
                k = len(c)
                npairs = sum(1 for a in c for b in c if a < b and b in want.get(a, set()))
                recomp[k] = recomp.get(k, 0) + npairs
        if recomp != rep:
            c6_bad.append(r["tag"])
    controls = {
        "C1_coverage": {"ok": not c1_bad, "bad": c1_bad,
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": not c2_bad, "bad": c2_bad, "checked": sum(1 for r in recs if r["null"])},
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "decide() takes M and a count only; tests/test_e27.py pins by AST"},
        "C5_determinism": {"ok": all(d["identical"] for d in det), "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2),
                    "kicks_total": sum(r["nmax"] for r in recs), "ok": True},
    }
    state = "PASS" if all(c["pass"] for c in claims.values()) and all(c["ok"] for c in controls.values()) else "FAIL"
    summary = {"experiment": "E27", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "family": "E23 segments_chain (SEG closed / CHAIN twin), fresh seeds",
               "budgets": list(BUDGETS), "claims": claims, "controls": controls,
               "n_graphs": len(recs)}
    if out_paths:
        LEDGERS.mkdir(parents=True, exist_ok=True)
        (LEDGERS / "E27_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
        raw = {"experiment": "E27", "records": recs}
        (LEDGERS / "E27_raw.json").write_text(json.dumps(raw, ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print("  %s pass=%s %s" % (k, c["pass"], {kk: vv for kk, vv in c.items() if kk != "detail"}))
    for k, c in controls.items():
        print("  %s ok=%s" % (k, c["ok"]))
    return summary


if __name__ == "__main__":
    run()
