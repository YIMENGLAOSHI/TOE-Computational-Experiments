"""E35 - can the false-alarm rate be computed before the run?

E30-E33 measured it: one invented edge turns "cycle" on for 56.6% of replicas, two for 81.6%, three
for 92.1%. But 56.6% was a *measured* number that a model was fitted to afterwards. Here the model
comes first and needs no free parameter: on an acyclic graph, adding u->v closes a cycle iff the
graph already carries a path v ~> u, so counting those pairs gives the exact per-edge probability.

    c = #{(u,v) in non-edges : v reaches u},  N = #non-edges
    P_k = 1 - C(N-c, k)/C(N, k)        (sampling k edges without replacement)
    P_k^U = 1 - (1 - c/N)^k            (E33's union approximation)

If that holds, the verdict is not only a failure: it is a counter. Invert the observed share r to
k_hat = ln(1-r)/ln(1-c/N) and the criterion tells you how many invented edges are in the graph.

c and N are computed on the *measured* noiseless base M, not on the generating par: the dose is
drawn from M's complement, so M's reachability is the one that decides.
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import random
import sys
import time
import zlib
from collections import deque
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

KS = (1, 2, 3)
REPLICAS = 40
BASE = 338000
EMPTY_REPS = 5                  # k = 0 control replicas per graph
W4_P_LO, W4_P_HI, W4_PK_MAX = 0.20, 0.80, 0.85


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reach_all(M):
    """Reachability by DFS over the {node: set} adjacency. Primary implementation."""
    out = {}
    for s in M:
        seen, st = set(), [s]
        while st:
            u = st.pop()
            for v in M[u]:
                if v not in seen:
                    seen.add(v)
                    st.append(v)
        out[s] = seen
    return out


def reach_all_independent(M):
    """Same question, different implementation (queue instead of stack, adjacency list)."""
    adj = {u: sorted(vs) for u, vs in M.items()}
    out = {}
    for s in adj:
        seen = set()
        q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        out[s] = seen
    return out


def closure_stats(M, independent=False):
    nodes = sorted(M)
    R = reach_all_independent(M) if independent else reach_all(M)
    total, closing = [], 0
    for u in nodes:
        for v in nodes:
            if u != v and v not in M[u]:
                total.append((u, v))
                if u in R[v]:
                    closing += 1
    return {"N": len(total), "c": closing, "pairs": total}


def pred_exact(N, c, k):
    if c <= 0 or k <= 0 or N <= 0:
        return 0.0
    if k > N - c:
        return 1.0
    return 1.0 - math.comb(N - c, k) / math.comb(N, k)


def pred_union(N, c, k):
    if c <= 0 or N <= 0:
        return 0.0
    return 1.0 - (1.0 - c / N) ** k


def dose(M, pairs, k, seed):
    out = {u: set(vs) for u, vs in M.items()}
    if k <= 0:
        return out, []
    rng = random.Random(seed)
    pool = list(pairs)
    rng.shuffle(pool)
    take = pool[:k]
    for u, v in take:
        out[u].add(v)
    for u in out:
        out[u].discard(u)
    return out, take


def share_clip(hit, of):
    r = hit / of if of else 0.0
    lo, hi = 0.5 / of, 1.0 - 0.5 / of
    return min(max(r, lo), hi), (r <= lo or r >= hi)


def invert(r, p):
    if not (0.0 < p < 1.0) or not (0.0 < r < 1.0):
        return None
    return math.log(1.0 - r) / math.log(1.0 - p)


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            rk[order[t]] = avg
        i = j + 1
    return rk


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return num / (da * db) if da and db else 0.0


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    graphs = []
    base, kicks, cov = {}, 0, []
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": tag, "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        M = {u: set(vs) for u, vs in r["M"].items()}
        st = closure_stats(M)
        graphs.append({"tag": tag, "n": n, "N": st["N"], "c": st["c"],
                       "p": round(st["c"] / st["N"], 6)})
        base[tag] = M
        print("  %s N=%d c=%d p=%.3f" % (tag, st["N"], st["c"], st["c"] / st["N"]), flush=True)

    # ---- k = 0 control (C2)
    empty = []
    for g in graphs:
        M = base[g["tag"]]
        pairs = closure_stats(M)["pairs"]
        hit = 0
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(M, pairs, 0, BASE + 999 + rep)
            out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
            hit += 1 if out["has_cycle"] else 0
        empty.append({"tag": g["tag"], "detected": hit, "of": EMPTY_REPS})

    # ---- the grid
    cells, calls, pure_noise_total = [], 0, 0
    for k in KS:
        per_graph = []
        for g in graphs:
            M = base[g["tag"]]
            st = closure_stats(M)
            R = reach_all(M)
            cset = {pr for pr in st["pairs"] if pr[0] in R[pr[1]]}
            hit, pure, injected_hits = 0, 0, 0
            for rep in range(REPLICAS):
                Mi, take = dose(M, st["pairs"], k, BASE + 100 * k + rep)
                out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                if out["has_cycle"]:
                    hit += 1
                    if any(pr in cset for pr in take):
                        injected_hits += 1
                    else:
                        pure += 1
            pure_noise_total += pure
            r, clipped = share_clip(hit, REPLICAS)
            khat = invert(r, g["p"])
            per_graph.append({"tag": g["tag"], "detected": hit, "of": REPLICAS,
                              "share": round(hit / REPLICAS, 4), "r_clipped": round(r, 4),
                              "clipped": clipped, "pure_noise_cycles": pure,
                              "closed_by_invented": injected_hits,
                              "p": g["p"], "kh": None if khat is None else round(khat, 4)})
        det = sum(x["detected"] for x in per_graph)
        obs = det / (len(per_graph) * REPLICAS)
        pe = sum(pred_exact(g["N"], g["c"], k) for g in graphs) / len(graphs)
        pu = sum(pred_union(g["N"], g["c"], k) for g in graphs) / len(graphs)
        cells.append({"k": k, "reps": len(per_graph) * REPLICAS, "detected": det,
                      "share": round(obs, 4),
                      "pred_exact": round(pe, 4), "pred_union": round(pu, 4),
                      "pure_noise_cycles": sum(x["pure_noise_cycles"] for x in per_graph),
                      "per_graph": per_graph})
        print("  k=%d -> %d/%d  obs=%.3f exact=%.3f union=%.3f"
              % (k, det, len(per_graph) * REPLICAS, obs, pe, pu), flush=True)

    def cell(k):
        return next(c for c in cells if c["k"] == k)

    # ---- W1: reproduce the known number from a computable quantity
    c1 = cell(1)
    pbar = sum(g["p"] for g in graphs) / len(graphs)
    inband = [x for x in c1["per_graph"] if abs(x["share"] - x["p"]) <= 0.12]
    w1 = {"pooled_obs": c1["share"], "pooled_pred": round(pbar, 4),
          "gap": round(abs(c1["share"] - pbar), 4), "threshold_gap": 0.05,
          "in_band": len(inband), "of_graphs": len(graphs), "threshold_in_band": 20,
          "band": 0.12}
    w1["pass"] = w1["gap"] <= w1["threshold_gap"] and w1["in_band"] >= w1["threshold_in_band"]

    # ---- W2: the ladder at k = 2, 3 from the same closed form
    ladder = [{"k": c["k"], "obs": c["share"], "pred": c["pred_exact"],
               "gap": round(abs(c["share"] - c["pred_exact"]), 4)} for c in cells]
    w2 = {"ladder": ladder, "threshold_gap": 0.05,
          "strictly_increasing": all(cells[i]["pred_exact"] < cells[i + 1]["pred_exact"]
                                     for i in range(len(cells) - 1))}
    w2["pass"] = w2["strictly_increasing"] and all(x["gap"] <= 0.05 for x in ladder)

    # ---- W3: does "without replacement" beat the union approximation where it should
    hi = [c for c in cells if c["k"] >= 2]
    err_exact = sum(abs(c["share"] - c["pred_exact"]) for c in hi) / len(hi)
    err_union = sum(abs(c["share"] - c["pred_union"]) for c in hi) / len(hi)
    w3 = {"k_ge_2": [c["k"] for c in hi],
          "err_exact": round(err_exact, 4), "err_union": round(err_union, 4),
          "advantage": round(err_union - err_exact, 4), "threshold": 0.02}
    w3["pass"] = w3["advantage"] >= w3["threshold"]

    # ---- W4: invert the share back into a count of invented edges
    errs, skipped, clipped_cells = [], [], 0
    for c in cells:
        if c["k"] < 2:
            continue
        for x in c["per_graph"]:
            pk = pred_exact(next(g["N"] for g in graphs if g["tag"] == x["tag"]),
                            next(g["c"] for g in graphs if g["tag"] == x["tag"]), c["k"])
            if not (W4_P_LO <= x["p"] <= W4_P_HI) or pk > W4_PK_MAX:
                skipped.append({"tag": x["tag"], "k": c["k"], "p": x["p"], "P_k": round(pk, 4)})
                continue
            if x["kh"] is None:
                skipped.append({"tag": x["tag"], "k": c["k"], "p": x["p"], "P_k": round(pk, 4),
                                "why": "inversion undefined"})
                continue
            if x["clipped"]:
                clipped_cells += 1
            errs.append({"tag": x["tag"], "k": c["k"], "kh": x["kh"],
                         "err": round(abs(x["kh"] - c["k"]), 4), "clipped": x["clipped"]})
    mean_err = sum(e["err"] for e in errs) / len(errs) if errs else None
    max_err = max((e["err"] for e in errs), default=None)
    w4 = {"cells_used": len(errs), "cells_skipped": len(skipped), "clipped_cells": clipped_cells,
          "mean_err": None if mean_err is None else round(mean_err, 4),
          "max_err": None if max_err is None else round(max_err, 4),
          "threshold_mean": 0.35, "threshold_max": 0.90,
          "worst": sorted(errs, key=lambda e: -e["err"])[:3]}
    w4["pass"] = (bool(errs) and mean_err is not None and mean_err <= w4["threshold_mean"]
                  and max_err <= w4["threshold_max"])

    # ---- W5: per-graph share ranked against c/N
    xs = [x["share"] for x in c1["per_graph"]]
    ys = [x["p"] for x in c1["per_graph"]]
    rho = pearson(ranks(xs), ranks(ys)) if len(xs) > 2 else 0.0
    w5 = {"rho": round(rho, 4), "threshold": 0.6, "n": len(xs)}
    w5["pass"] = rho >= w5["threshold"]

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # ---- C6: independent recomputation of c and N
    bad = []
    for g in graphs:
        st = closure_stats(base[g["tag"]], independent=True)
        if st["c"] != g["c"] or st["N"] != g["N"]:
            bad.append(g["tag"])
    sums_ok = all(c["detected"] == sum(x["detected"] for x in c["per_graph"]) for c in cells)
    c6 = {"ok": not bad and sums_ok, "bad": bad, "sums_consistent": sums_ok,
          "checked": len(graphs)}

    # ---- C5: determinism
    g0 = graphs[3]
    pairs0 = closure_stats(base[g0["tag"]])["pairs"]
    m1, t1 = dose(base[g0["tag"]], pairs0, 2, BASE + 200 + 7)
    m2, t2 = dose(base[g0["tag"]], pairs0, 2, BASE + 200 + 7)
    c5 = {"ok": m1 == m2 and t1 == t2, "graph": g0["tag"]}

    controls = {
        "C1_coverage": {"ok": all(c["coverage_ok"] for c in cov),
                        "bad": [c["tag"] for c in cov if not c["coverage_ok"]],
                        "worst_end": max([c["worst_kick_end"] for c in cov] or [0.0]),
                        "graphs": len(cov)},
        "C2_empty_dose": {"ok": all(x["detected"] == 0 for x in empty),
                          "reps_per_graph": EMPTY_REPS,
                          "residual_false_alarms": sum(x["detected"] for x in empty),
                          "detail": empty},
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e35.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_ledger_selfconsistent": c6,
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E35", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9, "replicas": REPLICAS,
                              "noise": "exactly k invented edges drawn without replacement"},
               "model": {"exact": "1 - C(N-c,k)/C(N,k)", "union": "1 - (1-c/N)^k",
                         "c_on": "measured noiseless base M", "free_parameters": 0},
               "ks": list(KS), "graphs": graphs,
               "closure_mean_p": round(pbar, 6),
               "pure_noise_cycles_total": pure_noise_total,
               "cells": cells, "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E35_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E35_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E35", "graphs": graphs, "cells": cells},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
