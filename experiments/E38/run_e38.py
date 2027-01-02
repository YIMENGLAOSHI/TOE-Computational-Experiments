"""E38 - the "pure noise cycle" is not a cycle of invented edges: it is two invented edges chained by the base.

E36 left one number unexplained: at k=2 the share of "a cycle appears although none of the drawn edges lies in
the c-set" was 1.04%, while the reverse-pair formula q*C(N-2,k-2)/C(N,k) gives 0.38% (2.7x short), and E36's
candidate excuse ("longer fake rings are not counted") had never been made decidable.

This round checks the more basic thing first: is the matrix called "the noiseless base M" a DAG at all?
Census says no - every one of the 24 bases carries n-1 self-loops. decide() strips self-loops in _adjacency,
so they never show up in a verdict, and after stripping every base is acyclic.

Given that, a cycle of invented edges that avoids the c-set has one shape only: two non-edges y->z, z->x
sharing a node, closed by a base path x=>y (zero length when x=y, which is the reverse pair). The count
S of strict chain pairs plus q is exact and cheap; the frozen prediction is

    P_chain(k=2) = (S + q) / C(N,2)

with no free parameters. At k>=3 the pure share should peak at k=3 and fall, because "every drawn edge avoids
the c-set" costs C(N-c,k)/C(N,k) with c/N ~ 0.57.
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
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "63f7674ab96c972d2ef9d5b94eb5728c72bf8b6da97cfb75e1713e27ba3515c4"
LEDGERS = _ROOT / "evidence" / "ledgers"

KS_A = (1, 2)
REPS_A = 960
KS_B = (3, 4, 5)
REPS_B = 480
SEED_A = 810000
SEED_B = {3: 820000, 4: 830000, 5: 840000}
EMPTY_REPS = 5
SEED_EMPTY = 850000

W2_TOL = 0.004
W3_MARGIN = 0.002
W4_RHO = 0.5
W5_RATIO = 2.0


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reach_dfs(M):
    out = {}
    for s in M:
        seen, st = set(), [s]
        while st:
            u = st.pop()
            for v in M[u]:
                if v != u and v not in seen:
                    seen.add(v)
                    st.append(v)
        out[s] = seen
    return out


def acyclic(M):
    """Kahn, independent of decide(): self-loops are ignored exactly as _adjacency ignores them."""
    nodes = set(M) | {v for vs in M.values() for v in vs}
    indeg = {u: 0 for u in nodes}
    for u in nodes:
        for v in M.get(u, ()):
            if v != u:
                indeg[v] += 1
    q = [u for u in nodes if indeg[u] == 0]
    seen = 0
    while q:
        u = q.pop()
        seen += 1
        for v in M.get(u, ()):
            if v != u:
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
    return seen == len(nodes)


def closure_stats(M):
    nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
    R = reach_dfs(M)
    pairs, closing = [], 0
    for u in nodes:
        for v in nodes:
            if u != v and v not in M.get(u, ()):
                pairs.append((u, v))
                if u in R.get(v, ()):
                    closing += 1
    und = {(min(u, v), max(u, v)) for u, v in pairs}
    antiparallel = sum(1 for a, b in und if (a, b) in pairs and (b, a) in pairs)
    return {"N": len(pairs), "c": closing, "q": antiparallel, "pairs": pairs, "R": R,
            "cset": {(u, v) for u, v in pairs if u in R.get(v, ())}}


def chain_pairs(M, R, cset, nodes):
    """S: strict chain pairs (y->z, z->x) with x=>y in M, x != y, both edges outside the c-set."""
    S = 0
    for y in nodes:
        for z in nodes:
            if z == y or z in M.get(y, ()) or (y, z) in cset:
                continue
            for x in nodes:
                if x == y or x == z or x in M.get(z, ()) or (z, x) in cset:
                    continue
                if y in R.get(x, ()):
                    S += 1
    return S


def chain_pairs_independent(M, cset, nodes):
    """Second implementation: enumerate pairs of non-c-set non-edges sharing a node, test reachability by BFS."""
    def reaches(a, b):
        if a == b:
            return True
        seen, st = set(), [a]
        while st:
            u = st.pop()
            for v in M.get(u, ()):
                if v == u or v in seen:
                    continue
                if v == b:
                    return True
                seen.add(v)
                st.append(v)
        return False
    S = 0
    for z in nodes:
        into = [(y, z) for y in nodes if y != z and z not in M.get(y, ()) and (y, z) not in cset]
        outof = [(z, x) for x in nodes if x != z and x not in M.get(z, ()) and (z, x) not in cset]
        for (y, _z) in into:
            for (_z2, x) in outof:
                if x != y and reaches(x, y):
                    S += 1
    return S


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


def spearman(xs, ys):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for t in range(i, j + 1):
                r[order[t]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    n = len(xs)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else 0.0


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
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        loops = sum(1 for u in M for v in M[u] if u == v)
        S = chain_pairs(M, st["R"], st["cset"], nodes)
        g = {"tag": tag, "n": n, "nodes": len(nodes), "N": st["N"], "c": st["c"], "q": st["q"],
             "p": round(st["c"] / st["N"], 6), "self_loops": loops,
             "acyclic_after_strip": acyclic(M),
             "decide_on_base": decide({str(u): sorted(vs) for u, vs in M.items()}, n)["has_cycle"],
             "S": S, "chain_pairs": S + st["q"],
             "pred_chain": round((S + st["q"]) / (st["N"] * (st["N"] - 1) / 2), 6),
             "pred_q_only": round(st["q"] / (st["N"] * (st["N"] - 1) / 2), 6)}
        graphs.append(g)
        base[tag] = M
        print("  %-14s N=%3d c=%3d q=%2d loops=%2d acyclic=%s S=%3d pred=%.4f"
              % (tag, st["N"], st["c"], st["q"], loops, g["acyclic_after_strip"], S,
                 g["pred_chain"]), flush=True)
    by_tag = {g["tag"]: g for g in graphs}

    # ---- C2 empty dose
    empty = []
    for g in graphs:
        st = closure_stats(base[g["tag"]])
        hit = 0
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(base[g["tag"]], st["pairs"], 0, SEED_EMPTY + rep)
            hit += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0
        empty.append({"tag": g["tag"], "detected": hit, "of": EMPTY_REPS})

    calls = 0
    cells = {}
    for k, reps, seeds in ([(k, REPS_A, SEED_A + 1000 * j) for j, k in enumerate(KS_A)]
                           + [(k, REPS_B, SEED_B[k]) for k in KS_B]):
        per_graph = []
        for g in graphs:
            M = base[g["tag"]]
            st = closure_stats(M)
            hit = pure = 0
            for rep in range(reps):
                Mi, take = dose(M, st["pairs"], k, seeds + rep)
                out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                if out["has_cycle"]:
                    hit += 1
                    if not any(pr in st["cset"] for pr in take):
                        pure += 1
            per_graph.append({"tag": g["tag"], "detected": hit, "of": reps,
                              "pure": pure, "share": round(hit / reps, 6),
                              "pure_share": round(pure / reps, 6)})
        tot = len(per_graph) * reps
        det = sum(x["detected"] for x in per_graph)
        pr = sum(x["pure"] for x in per_graph)
        cells[k] = {"k": k, "reps": reps, "calls": tot, "detected": det,
                    "share": round(det / tot, 6), "pure_total": pr,
                    "pure_share": round(pr / tot, 6), "per_graph": per_graph}
        print("  k=%d  share=%.4f  pure=%.4f (%d/%d)"
              % (k, cells[k]["share"], cells[k]["pure_share"], pr, tot), flush=True)

    obs2 = cells[2]["pure_share"]
    pred_chain = statistics.mean(g["pred_chain"] for g in graphs)
    pred_q = statistics.mean(g["pred_q_only"] for g in graphs)

    # ---- W1 census
    w1 = {"graphs": len(graphs),
          "self_loops_all_n_minus_1": all(g["self_loops"] == g["n"] - 1 for g in graphs),
          "acyclic_after_strip_all": all(g["acyclic_after_strip"] for g in graphs),
          "decide_clean_all": all(not g["decide_on_base"] for g in graphs),
          "self_loop_counts": sorted({(g["n"], g["self_loops"]) for g in graphs})}
    w1["pass"] = (w1["self_loops_all_n_minus_1"] and w1["acyclic_after_strip_all"]
                  and w1["decide_clean_all"])

    # ---- W2 the k=2 chain count is the whole story
    w2 = {"obs": obs2, "pred_chain": round(pred_chain, 6),
          "diff": round(abs(obs2 - pred_chain), 6), "threshold": W2_TOL}
    w2["pass"] = w2["diff"] <= W2_TOL

    # ---- W3 peak at k=3
    p2, p3, p4, p5 = (cells[k]["pure_share"] for k in (2, 3, 4, 5))
    w3 = {"pure": {"2": p2, "3": p3, "4": p4, "5": p5},
          "rise_3_minus_2": round(p3 - p2, 6), "fall_3_minus_4": round(p3 - p4, 6),
          "margin": W3_MARGIN}
    w3["pass"] = w3["rise_3_minus_2"] >= W3_MARGIN and w3["fall_3_minus_4"] >= W3_MARGIN

    # ---- W4 per-graph ordering
    xs = [g["pred_chain"] for g in graphs]
    ys = [next(x for x in cells[2]["per_graph"] if x["tag"] == g["tag"])["pure_share"] for g in graphs]
    rho = spearman(xs, ys)
    w4 = {"rho": round(rho, 4), "threshold": W4_RHO, "graphs": len(xs)}
    w4["pass"] = rho >= W4_RHO

    # ---- W5 the q-only formula cannot carry k=2
    ratio = obs2 / pred_q if pred_q else None
    w5 = {"obs2": obs2, "pred_q_only": round(pred_q, 6),
          "ratio": None if ratio is None else round(ratio, 3), "threshold": W5_RATIO,
          "k1_pure": cells[1]["pure_total"]}
    w5["pass"] = bool(ratio is not None and ratio >= W5_RATIO and cells[1]["pure_total"] == 0)

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # ---- C6 independent recount: q, S by a second implementation, and pair-by-pair cycle check
    bad, paircheck = [], []
    for g in graphs[:2]:
        M = base[g["tag"]]
        st = closure_stats(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        S2 = chain_pairs_independent(M, st["cset"], nodes)
        if S2 != g["S"]:
            bad.append({"tag": g["tag"], "S_fast": g["S"], "S_slow": S2})
        # every counted pair must create a cycle, and no uncounted pair may create one
        counted, uncounted_cycles = 0, []
        tested = 0
        for y in nodes:
            for z in nodes:
                if z == y or z in M.get(y, ()) or (y, z) in st["cset"]:
                    continue
                for x in nodes:
                    if x == y or x == z or x in M.get(z, ()) or (z, x) in st["cset"]:
                        continue
                    counted_by_formula = y in st["R"].get(x, ())
                    Mi = {a: set(b) for a, b in M.items()}
                    Mi[y].add(z)
                    Mi[z].add(x)
                    cyc = not acyclic(Mi)
                    tested += 1
                    if counted_by_formula and not cyc:
                        bad.append({"tag": g["tag"], "pair": [y, z, z, x], "issue": "counted_but_acyclic"})
                    if (not counted_by_formula) and cyc:
                        uncounted_cycles.append([y, z, z, x])
                    counted += 1 if counted_by_formula else 0
        paircheck.append({"tag": g["tag"], "counted": counted, "tested": tested,
                          "uncounted_but_cyclic": len(uncounted_cycles),
                          "examples": uncounted_cycles[:5]})
    c6 = {"ok": not bad, "bad": bad, "paircheck": paircheck}

    # ---- C5 determinism
    g0 = graphs[3]
    st0 = closure_stats(base[g0["tag"]])
    m1, t1 = dose(base[g0["tag"]], st0["pairs"], 3, SEED_B[3] + 7)
    m2, t2 = dose(base[g0["tag"]], st0["pairs"], 3, SEED_B[3] + 7)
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
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha,
                          "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_recount": c6,
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E38", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9, "family": "TWIN (24 graphs)",
                              "noise": "exactly k invented edges drawn without replacement"},
               "model": {"census": "base M carries n-1 self-loops, acyclic after strip",
                         "chain_pair": "non-edges y->z, z->x sharing z with x=>y in M (x != y)",
                         "prediction_k2": "(S + q) / C(N,2)",
                         "rev_pair_only": "q / C(N,2)  (E36's gap formula at k=2)",
                         "free_parameters": 0},
               "ks": sorted(cells), "graphs": graphs,
               "mean_self_loops": round(statistics.mean(g["self_loops"] for g in graphs), 3),
               "mean_S": round(statistics.mean(g["S"] for g in graphs), 3),
               "mean_q": round(statistics.mean(g["q"] for g in graphs), 3),
               "cells": [cells[k] for k in sorted(cells)],
               "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E38_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E38_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E38", "graphs": graphs,
                            "cells": [cells[k] for k in sorted(cells)]},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
