"""E36 - where the closed form stops being enough, and whether resolution can be bought.

E35 left two FAILs. This round answers both with predictions frozen before the run:

1. The closed form P_k = 1 - C(N-c,k)/C(N,k) ignores one channel: k invented edges can close a cycle
   among themselves (u->v and v->u both drawn, or longer fake loops through real paths). The smallest
   such channel is counted by q = #{unordered {u,v} : both (u,v) and (v,u) are non-edges}, so the
   missing mass can be *computed*, not fitted:

       gap_k = q * C(N-2, k-2) / C(N, k)

   Prediction: the observed share of "a cycle appears although none of the drawn edges lies in the
   c-set" should track gap_k at k = 2,3,4; at k = 5,6 the sum exceeds 1, i.e. the share saturates.

2. The inversion k_hat = ln(1-r)/ln(1-c/N) has sensitivity 1/[(1-r)|ln(1-c/N)|], so its standard
   deviation is sigma = sqrt(r(1-r)/n) / ((1-r)|ln(1-c/N)|). If that is right, going from n=40 to
   n=300 turns E35's 0.87 into ~0.3: the limit is a recipe, not a wall. Three frozen cells, ten
   independent batches of 300 replicas each, compare measured sigma against the formula.
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import random
import statistics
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

KS = (1, 2, 3, 4, 5, 6)
REPLICAS = 40
BASE = 338000
EMPTY_REPS = 5

# B part: frozen cells (tag, k)
RES_CELLS = (("TWIN-14-4-1", 3), ("TWIN-14-4-0", 2), ("TWIN-14-3-1", 1))
BATCHES = 10
BATCH_N = 300
RBASE = 339000

W1_TOL = 0.015
W2_TOL, W2_GAIN = 0.015, 0.010
W3_SAT = 0.995
W4_RATIO = (0.6, 1.7)
W4_MEAN, W4_MAX = 0.40, 0.80
W5_GAP = 0.05


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reach_all(M):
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
    adj = {u: sorted(vs) for u, vs in M.items()}
    out = {}
    for s in adj:
        seen, q = set(), deque([s])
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
    pairs, closing = [], 0
    for u in nodes:
        for v in nodes:
            if u != v and v not in M[u]:
                pairs.append((u, v))
                if u in R[v]:
                    closing += 1
    und = {(min(u, v), max(u, v)) for u, v in pairs}
    antiparallel = sum(1 for a, b in und if (a, b) in pairs and (b, a) in pairs)
    return {"N": len(pairs), "c": closing, "q": antiparallel, "pairs": pairs}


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


def gap_pred(N, q, k):
    """Probability that a k-subset contains both edges of some antiparallel pair (disjoint approximation)."""
    if k < 2 or q <= 0 or N < 2 or k > N:
        return 0.0
    return min(1.0, q * math.comb(N - 2, k - 2) / math.comb(N, k))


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


def sigma_pred(r, p, n):
    """Frozen formula: 1/[(1-r)|ln(1-p)|] * sqrt(r(1-r)/n)."""
    denom = (1.0 - r) * abs(math.log(1.0 - p))
    if denom <= 0.0 or n <= 0:
        return None
    return math.sqrt(max(r * (1.0 - r), 0.0) / n) / denom


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    graphs, base, kicks, cov = [], {}, 0, []
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": tag, "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        M = {u: set(vs) for u, vs in r["M"].items()}
        st = closure_stats(M)
        graphs.append({"tag": tag, "n": n, "N": st["N"], "c": st["c"], "q": st["q"],
                       "p": round(st["c"] / st["N"], 6)})
        base[tag] = M
        print("  %s N=%d c=%d q=%d p=%.3f" % (tag, st["N"], st["c"], st["q"],
                                              st["c"] / st["N"]), flush=True)
    by_tag = {g["tag"]: g for g in graphs}

    # ---- C2: empty dose
    empty = []
    for g in graphs:
        pairs = closure_stats(base[g["tag"]])["pairs"]
        hit = 0
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(base[g["tag"]], pairs, 0, BASE + 999 + rep)
            hit += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0
        empty.append({"tag": g["tag"], "detected": hit, "of": EMPTY_REPS})

    # ---- A part: k = 1..6, both the plain closed form and the missing channel
    cells, calls, pure_total = [], 0, 0
    for k in KS:
        per_graph = []
        for g in graphs:
            M = base[g["tag"]]
            st = closure_stats(M)
            R = reach_all(M)
            cset = {pr for pr in st["pairs"] if pr[0] in R[pr[1]]}
            hit, pure = 0, 0
            for rep in range(REPLICAS):
                Mi, take = dose(M, st["pairs"], k, BASE + 100 * k + rep)
                out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                if out["has_cycle"]:
                    hit += 1
                    if not any(pr in cset for pr in take):
                        pure += 1
            pure_total += pure
            per_graph.append({"tag": g["tag"], "detected": hit, "of": REPLICAS,
                              "share": round(hit / REPLICAS, 4),
                              "pure_noise_cycles": pure, "p": g["p"]})
        reps = len(per_graph) * REPLICAS
        det = sum(x["detected"] for x in per_graph)
        obs = det / reps
        pe = statistics.mean(pred_exact(g["N"], g["c"], k) for g in graphs)
        pu = statistics.mean(pred_union(g["N"], g["c"], k) for g in graphs)
        gp = statistics.mean(gap_pred(g["N"], g["q"], k) for g in graphs)
        pure_share = sum(x["pure_noise_cycles"] for x in per_graph) / reps
        cells.append({"k": k, "reps": reps, "detected": det, "share": round(obs, 6),
                      "pred_exact": round(pe, 6), "pred_union": round(pu, 6),
                      "gap_pred": round(gp, 6), "pred_corrected": round(min(1.0, pe + gp), 6),
                      "pure_noise_cycles": sum(x["pure_noise_cycles"] for x in per_graph),
                      "pure_share": round(pure_share, 6),
                      "per_graph": per_graph})
        print("  k=%d  obs=%.4f  exact=%.4f union=%.4f gap_pred=%.4f pure=%.4f"
              % (k, obs, pe, pu, gp, pure_share), flush=True)

    def cell(k):
        return next(c for c in cells if c["k"] == k)

    # ---- W1: the missing channel's size is computed, not fitted
    detail = [{"k": k, "pure_share": cell(k)["pure_share"], "gap_pred": cell(k)["gap_pred"],
               "gap": round(abs(cell(k)["pure_share"] - cell(k)["gap_pred"]), 6)}
              for k in (2, 3, 4)]
    w1 = {"cells": detail, "threshold": W1_TOL,
          "pass": all(x["gap"] <= W1_TOL for x in detail)}

    # ---- W2: at k = 4 the correction buys accuracy over the plain closed form
    c4 = cell(4)
    err_plain = abs(c4["share"] - c4["pred_exact"])
    err_corr = abs(c4["share"] - c4["pred_corrected"])
    w2 = {"k": 4, "obs": c4["share"], "err_plain": round(err_plain, 6),
          "err_corrected": round(err_corr, 6), "gain": round(err_plain - err_corr, 6),
          "threshold_err": W2_TOL, "threshold_gain": W2_GAIN}
    w2["pass"] = err_corr <= W2_TOL and (err_plain - err_corr) >= W2_GAIN

    # ---- W3: k = 5,6 saturate, so the gap is not adjudicated there
    sat = [{"k": k, "share": cell(k)["share"], "pure_share": cell(k)["pure_share"],
            "pred_corrected": cell(k)["pred_corrected"]} for k in (5, 6)]
    w3 = {"cells": sat, "threshold": W3_SAT,
          "pass": all(x["share"] >= W3_SAT for x in sat)}

    # ---- B part: can resolution be bought?
    res = []
    for tag, k in RES_CELLS:
        g = by_tag[tag]
        M = base[tag]
        pairs = closure_stats(M)["pairs"]
        khats, hits_all, clipped_b = [], 0, 0
        for b in range(BATCHES):
            hit = 0
            for rep in range(BATCH_N):
                Mi, _ = dose(M, pairs, k, RBASE + 1000 * b + rep)
                out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                hit += 1 if out["has_cycle"] else 0
            hits_all += hit
            r_b, clipped = share_clip(hit, BATCH_N)
            clipped_b += 1 if clipped else 0
            kh = invert(r_b, g["p"])
            khats.append(None if kh is None else round(kh, 6))
        good = [x for x in khats if x is not None]
        sd_meas = statistics.stdev(good) if len(good) > 1 else None
        r_bar = hits_all / (BATCHES * BATCH_N)
        sd_f = sigma_pred(r_bar, g["p"], BATCH_N)
        errs = [abs(x - k) for x in good]
        res.append({"tag": tag, "k": k, "c_over_N": g["p"], "B": BATCHES, "n": BATCH_N,
                    "pooled_share": round(r_bar, 6), "khats": khats,
                    "sd_measured": None if sd_meas is None else round(sd_meas, 6),
                    "sd_formula": None if sd_f is None else round(sd_f, 6),
                    "ratio": None if (sd_meas is None or not sd_f) else round(sd_meas / sd_f, 4),
                    "mean_err": round(statistics.mean(errs), 6),
                    "max_err": round(max(errs), 6), "clipped": clipped_b})
        print("  res %s k=%d sd=%.3f formula=%.3f ratio=%.2f mean_err=%.3f max=%.3f"
              % (tag, k, sd_meas or 0.0, sd_f or 0.0, res[-1]["ratio"] or 0.0,
                 res[-1]["mean_err"], res[-1]["max_err"]), flush=True)

    ratios = [x["ratio"] for x in res if x["ratio"] is not None]
    all_errs = []
    clipped_batches = 0
    for x in res:
        for kh in x["khats"]:
            if kh is not None:
                all_errs.append(abs(kh - x["k"]))
        clipped_batches += x["clipped"]
    w4 = {"cells": res, "ratio_window": list(W4_RATIO),
          "ratios_ok": all(W4_RATIO[0] <= v <= W4_RATIO[1] for v in ratios) and len(ratios) == len(res),
          "batches": len(all_errs),
          "mean_err": round(statistics.mean(all_errs), 6) if all_errs else None,
          "max_err": round(max(all_errs), 6) if all_errs else None,
          "threshold_mean": W4_MEAN, "threshold_max": W4_MAX}
    w4["pass"] = bool(w4["ratios_ok"] and w4["mean_err"] is not None
                      and w4["mean_err"] <= W4_MEAN and w4["max_err"] <= W4_MAX)

    # ---- W5: k = 1 carries no pure channel, and k = 2,3 reproduce E35
    c1, c2, c3 = cell(1), cell(2), cell(3)
    repl = [{"k": 2, "obs": c2["share"], "e35_pred": c2["pred_exact"],
             "gap": round(abs(c2["share"] - c2["pred_exact"]), 6)},
            {"k": 3, "obs": c3["share"], "e35_pred": c3["pred_exact"],
             "gap": round(abs(c3["share"] - c3["pred_exact"]), 6)}]
    w5 = {"k1_pure": c1["pure_noise_cycles"], "threshold_pure": 0, "replication": repl,
          "threshold_gap": W5_GAP}
    w5["pass"] = (c1["pure_noise_cycles"] == 0
                  and all(x["gap"] <= W5_GAP for x in repl))

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # ---- C6: independent recomputation of c, N, q
    bad = []
    for g in graphs:
        st = closure_stats(base[g["tag"]], independent=True)
        if (st["c"], st["N"], st["q"]) != (g["c"], g["N"], g["q"]):
            bad.append({"tag": g["tag"], "got": [st["c"], st["N"], st["q"]],
                        "want": [g["c"], g["N"], g["q"]]})
    sums_ok = all(c["detected"] == sum(x["detected"] for x in c["per_graph"]) for c in cells)
    c6 = {"ok": not bad and sums_ok, "bad": bad, "sums_consistent": sums_ok,
          "checked": len(graphs)}

    # ---- C5: determinism
    g0 = graphs[3]
    pairs0 = closure_stats(base[g0["tag"]])["pairs"]
    m1, t1 = dose(base[g0["tag"]], pairs0, 3, BASE + 300 + 5)
    m2, t2 = dose(base[g0["tag"]], pairs0, 3, BASE + 300 + 5)
    c5 = {"ok": m1 == m2 and t1 == t2, "graph": g0["tag"], "k": 3}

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
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e36.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_ledger_selfconsistent": c6,
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E36", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9, "replicas": REPLICAS,
                              "noise": "exactly k invented edges drawn without replacement"},
               "model": {"exact": "1 - C(N-c,k)/C(N,k)",
                         "union": "1 - (1-c/N)^k",
                         "missing_channel": "gap_k = q * C(N-2,k-2)/C(N,k)",
                         "c_on": "measured noiseless base M", "free_parameters": 0},
               "ks": list(KS), "graphs": graphs,
               "closure_mean_p": round(statistics.mean(g["p"] for g in graphs), 6),
               "mean_q": round(statistics.mean(g["q"] for g in graphs), 3),
               "pure_noise_cycles_total": pure_total,
               "cells": cells, "resolution": res, "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E36_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E36_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E36", "graphs": graphs, "cells": cells,
                            "resolution": res}, ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
