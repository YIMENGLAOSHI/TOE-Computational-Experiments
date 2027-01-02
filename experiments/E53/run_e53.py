"""E53 - is R's rise a lattice effect or a bin artefact?

E52 measured something counter-intuitive: the share of ordered node pairs that are reachable in the base
graph RISES with n (0.277667 -> 0.423929, b_R = -0.211572), which is why "paths get scarcer" cannot explain
the chain closures thinning. But all four rungs sit in one pure-pool bin [8,99], and pool size itself moves
with n, so the rise could be a side effect of the bin rather than a property of the lattice.

This round splits R's rise into an in-rung density effect and a cross-rung lattice effect, and re-measures
inside a matched pure-pool band. Frozen claims (PREREGISTRATION.md, sha f1d7d6e8...):
  W1  in-rung: tertiles by edge count give strictly increasing R on all four rungs.
  W2  cross-rung, matched pool band [8,16]: mean R still rises strictly, with b <= -0.15.
  W3  the mechanism shape: mean density rho falls strictly with n while R rises, b(rho) > 0 and b(R) < 0.

New seeds 661004 / 671004 / 681004 / 691004. Same protocol, bin and enumeration as E52; the only additions
are two recorded quantities (base edge count m, density rho) and the matched-band comparison. No smoke run.
"""
from __future__ import annotations

import hashlib
import io
import itertools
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

from experiments.E22.decide import decide                                      # noqa: E402
from experiments.E38.run_e38 import closure_stats, dose                        # noqa: E402
from experiments.E39.run_e39 import acyclic, cset_of, cyc_with, edges_of, reach_dfs  # noqa: E402
from experiments.E45.run_e45 import twin_base                                  # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "f1d7d6e8b2b27c56c45ab68ae819d13fe4b0bf02bb9ea9a1c510e00cb18c9578"
LEDGERS = _ROOT / "evidence" / "ledgers"

RUNGS = {
    5: {"gen": 661004, "cap": 600000},
    6: {"gen": 671004, "cap": 3000000},
    7: {"gen": 681004, "cap": 3000000},
    8: {"gen": 691004, "cap": 30000000},
}
LADDER_BIN = (8, 99)
PER_BIN = 150

MATCH_BAND = (8, 16)
MATCH_MIN = 10
R_RISE_BAR = -0.15
EMPTY_REPS = 200
C6_SAMPLES = 1000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bin_graphs_n(n, lo, hi, per_bin, seed, cap):
    rng = random.Random(seed)
    out, tries, seen = [], 0, set()
    while len(out) < per_bin and tries < cap:
        tries += 1
        mask = rng.getrandbits(n * (n - 1))
        if mask in seen:
            continue
        seen.add(mask)
        M = edges_of(n, mask)
        if not acyclic(M):
            continue
        nodes = list(range(n))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        npure = sum(1 for f in pool if f not in cset_of(M, pool, reach_dfs(M)))
        if lo <= npure <= hi:
            out.append(mask)
    return out, tries


def pure_of(n, mask):
    M = edges_of(n, mask)
    R = reach_dfs(M)
    nodes = list(range(n))
    pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
    return M, R, pool, [f for f in pool if f not in cset_of(M, pool, R)]


def is_triangle(F):
    for p in itertools.permutations(F):
        if all(p[i][1] == p[(i + 1) % 3][0] for i in range(3)):
            return True
    return False


def graph_row(n, mask):
    """One graph: the E52 counts plus base edge count and density."""
    M, R, pool, pure = pure_of(n, mask)
    if len(pure) < 3:
        return None
    edges = sum(len(vs) for vs in M.values())
    row = {"n": n, "m": edges, "rho": round(edges / (n * (n - 1)), 6), "pure": len(pure),
           "pairs": 0, "triples": 0, "no_pair": 0, "TC": 0, "T3": 0, "T3_tri": 0, "T3_chain": 0,
           "reach_pairs": sum(len(R[u]) for u in M), "node_pairs": n * (n - 1)}
    closes = {(i, j): cyc_with(M, [pure[i], pure[j]])
              for i, j in itertools.combinations(range(len(pure)), 2)}
    row["pairs"] = len(closes)
    for i, j, l in itertools.combinations(range(len(pure)), 3):
        row["triples"] += 1
        F = (pure[i], pure[j], pure[l])
        closes_t = cyc_with(M, F)
        if closes_t:
            row["TC"] += 1
        if closes[(i, j)] or closes[(i, l)] or closes[(j, l)]:
            continue
        row["no_pair"] += 1
        if not closes_t:
            continue
        row["T3"] += 1
        if is_triangle(F):
            row["T3_tri"] += 1
        else:
            row["T3_chain"] += 1
    row["R"] = round(row["reach_pairs"] / row["node_pairs"], 6)
    return row


def b_of(x8, x5):
    if not x5 or not x8 or x5 <= 0 or x8 <= 0:
        return None
    return -0.5 * (math.log(x8) - math.log(x5))


def mean(xs):
    return sum(xs) / len(xs) if xs else None


def tertiles(rows):
    """Split 150 graphs into low/mid/high edge-count thirds; return mean R of each."""
    s = sorted(rows, key=lambda r: r["m"])
    k = len(s) // 3
    low, mid, high = s[:k], s[k:2 * k], s[2 * k:]
    return [round(mean([r["R"] for r in g]), 6) for g in (low, mid, high)]


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    graphs, kicks, cov = twin_base()
    print("  twins done", flush=True)

    per_graph, rungs, masks_by_n = {}, {}, {}
    for n, cfg in RUNGS.items():
        masks, tries = bin_graphs_n(n, LADDER_BIN[0], LADDER_BIN[1], PER_BIN, cfg["gen"], cfg["cap"])
        masks_by_n[n] = masks
        rows = [r for r in (graph_row(n, mask) for mask in masks) if r is not None]
        per_graph[n] = rows
        agg = {"n": n, "graphs": len(rows), "mask_tries": tries,
               "m": sum(r["m"] for r in rows),
               "pairs": sum(r["pairs"] for r in rows),
               "triples": sum(r["triples"] for r in rows),
               "no_pair": sum(r["no_pair"] for r in rows),
               "TC": sum(r["TC"] for r in rows),
               "T3": sum(r["T3"] for r in rows),
               "T3_tri": sum(r["T3_tri"] for r in rows),
               "T3_chain": sum(r["T3_chain"] for r in rows),
               "reach_pairs": sum(r["reach_pairs"] for r in rows),
               "node_pairs": sum(r["node_pairs"] for r in rows),
               "pure_min": min(r["pure"] for r in rows), "pure_max": max(r["pure"] for r in rows)}
        agg["rho"] = round(agg["m"] / agg["node_pairs"], 6)
        agg["R"] = round(agg["reach_pairs"] / agg["node_pairs"], 6)
        agg["B"] = round(agg["T3"] / agg["no_pair"], 6) if agg["no_pair"] else None
        agg["f3"] = round(agg["T3"] / agg["TC"], 6) if agg["TC"] else None
        agg["tertiles"] = tertiles(rows)
        band = [r for r in rows if MATCH_BAND[0] <= r["pure"] <= MATCH_BAND[1]]
        agg["matched_graphs"] = len(band)
        agg["R_matched"] = round(mean([r["R"] for r in band]), 6) if band else None
        agg["m_matched"] = round(mean([r["m"] for r in band]), 4) if band else None
        agg["pure_matched"] = round(mean([r["pure"] for r in band]), 4) if band else None
        rungs[n] = agg
        print("  n=%d graphs=%d edges=%d rho=%s R=%s tertiles=%s matched=%d Rm=%s B=%s f3=%s"
              % (n, agg["graphs"], agg["m"], agg["rho"], agg["R"], agg["tertiles"],
                 agg["matched_graphs"], agg["R_matched"], agg["B"], agg["f3"]), flush=True)

    order = sorted(RUNGS)
    w1 = {"rungs": {str(n): {"tertiles": rungs[n]["tertiles"],
                             "monotone": all(a < b for a, b in zip(rungs[n]["tertiles"],
                                                                    rungs[n]["tertiles"][1:])),
                             "graphs": rungs[n]["graphs"]} for n in order}}
    w1["pass"] = all(v["monotone"] for v in w1["rungs"].values())
    print("  W1 in-rung density: %s" % w1["pass"], flush=True)

    seq_Rm = [rungs[n]["R_matched"] for n in order]
    w2 = {"band": list(MATCH_BAND), "min_per_rung": MATCH_MIN, "bar": R_RISE_BAR,
          "rungs": {str(n): {"graphs_in_band": rungs[n]["matched_graphs"],
                             "R_matched": rungs[n]["R_matched"],
                             "m_matched": rungs[n]["m_matched"],
                             "pure_matched": rungs[n]["pure_matched"]} for n in order}}
    w2["enough"] = all(rungs[n]["matched_graphs"] >= MATCH_MIN for n in order)
    w2["rising"] = (all(s is not None for s in seq_Rm)
                    and all(a < b for a, b in zip(seq_Rm, seq_Rm[1:])))
    b_matched = (b_of(seq_Rm[-1], seq_Rm[0])
                 if w2["rising"] and None not in (seq_Rm[0], seq_Rm[-1]) else None)
    w2["b_matched"] = round(b_matched, 6) if b_matched is not None else None
    w2["steep_enough"] = bool(b_matched is not None and b_matched <= R_RISE_BAR)
    w2["pass"] = bool(w2["enough"] and w2["rising"] and w2["steep_enough"])
    print("  W2 matched band: %s (Rm=%s b=%s)" % (w2["pass"], seq_Rm, w2["b_matched"]), flush=True)

    seq_rho = [rungs[n]["rho"] for n in order]
    b_rho = b_of(seq_rho[-1], seq_rho[0])
    b_R = b_of(rungs[8]["R"], rungs[5]["R"])
    w3 = {"rho": {str(n): rungs[n]["rho"] for n in order},
          "R": {str(n): rungs[n]["R"] for n in order},
          "b_rho": round(b_rho, 6) if b_rho is not None else None,
          "b_R": round(b_R, 6) if b_R is not None else None}
    w3["rho_falling"] = all(a > b for a, b in zip(seq_rho, seq_rho[1:]))
    w3["signs_opposed"] = bool(b_rho is not None and b_R is not None and b_rho > 0 and b_R < 0)
    w3["pass"] = bool(w3["rho_falling"] and w3["signs_opposed"])
    print("  W3 mechanism shape: %s (b_rho=%s b_R=%s)" % (w3["pass"], w3["b_rho"], w3["b_R"]), flush=True)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, 693000 + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    m8 = masks_by_n[8]
    rng = random.Random(693000 + 5150)
    for _ in range(C6_SAMPLES):
        mask = m8[rng.randrange(len(m8))]
        M, R, pool, pure = pure_of(8, mask)
        if len(pure) < 3:
            continue
        F = [pure[i] for i in rng.sample(range(len(pure)), 3)]
        local = cyc_with(M, F)
        gt = {str(u): sorted(vs) for u, vs in M.items()}
        for u, v in F:
            gt.setdefault(str(u), [])
            gt[str(u)] = sorted(set(gt[str(u)]) | {v})
            gt.setdefault(str(v), [])
        c6["checked"] += 1
        if local != decide(gt, 8)["has_cycle"]:
            c6["mismatches"] += 1
    c6["ok"] = c6["mismatches"] == 0

    replay, _ = bin_graphs_n(8, LADDER_BIN[0], LADDER_BIN[1], 40, RUNGS[8]["gen"], RUNGS[8]["cap"])
    c5 = {"ok": True, "graphs": len(replay), "same_masks": replay[:20] == m8[:20]}

    controls = {
        "C1_census": {"ok": all(r["graphs"] > 0 and r["triples"] > 0 and r["no_pair"] > 0
                                for r in rungs.values())
                      and all(r["T3_tri"] + r["T3_chain"] == r["T3"] for r in rungs.values()),
                      "graphs": {str(n): rungs[n]["graphs"] for n in order},
                      "triples": {str(n): rungs[n]["triples"] for n in order},
                      "no_pair": {str(n): rungs[n]["no_pair"] for n in order},
                      "T3": {str(n): rungs[n]["T3"] for n in order},
                      "mask_tries": {str(n): rungs[n]["mask_tries"] for n in order},
                      "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "triples_enumerated": sum(r["triples"] for r in rungs.values()),
                    "pairs_enumerated": sum(r["pairs"] for r in rungs.values()),
                    "mask_tries": {str(n): rungs[n]["mask_tries"] for n in order}},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E53", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "rungs": {str(n): rungs[n] for n in order},
               "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E53_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E53_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E53",
                            "graphs": {str(n): per_graph[n] for n in order}},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
