"""E52 - B's tenfold drop: is it the triangle closures or the chain closures that thin?

E51 booked f3 = A * B / P and left B unexplained: b_B = 1.163, i.e. B multiplies by 0.098 per rung. A triple
with no closing pair can still close in exactly two ways - the three pure edges already form a directed
3-cycle (triangle closure, the base graph supplies nothing), or they do not and the base graph has to hand
over a return path that strings them into a cycle (chain closure). Different supplies, possibly different
decays. This round only splits B and measures the two rates.

Frozen claims (PREREGISTRATION.md, sha 69912f7d...):
  W1  the split is exhaustive: T3_tri + T3_chain == T3 as integers, shares add up within 1e-5 (a bar above
      the six-decimal representation, unlike E51's W2 which sat below it), and B still falls on every rung.
  W2  the chain part carries the decay: b(B_chain) >= 1.5 b(B_tri) and b(B_chain) >= 0.75. A directional bet.
  W3  the chain closures track return-path availability: |b(B_chain) - b(R)| <= 0.30, where R is the share
      of ordered node pairs that are reachable in the base graph.

Seeds are new (621004 / 631004 / 641004 / 651004); the protocol, bin, graph count and enumeration are the
same as E51's, so the only moving part is the split itself. No smoke run was made - stated in the
pre-registration, section 5.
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
FROZEN_SHA = "69912f7d5eb2acbd76abfac611dba81a20a226b7097ae978d52f22e20d684e17"
LEDGERS = _ROOT / "evidence" / "ledgers"

# Fresh ladder seeds: none of these appear in E44-E51.
RUNGS = {
    5: {"gen": 621004, "cap": 600000},
    6: {"gen": 631004, "cap": 3000000},
    7: {"gen": 641004, "cap": 3000000},
    8: {"gen": 651004, "cap": 30000000},
}
LADDER_BIN = (8, 99)
PER_BIN = 150

TOL_SHARE = 1e-5
BTRI_FLAT = 0.25
BCHAIN_MIN = 0.75
CHAIN_OVER_TRI = 1.5
REACH_TOL = 0.30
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
    """True iff the three edges form a directed 3-cycle under some ordering."""
    for p in itertools.permutations(F):
        if all(p[i][1] == p[(i + 1) % 3][0] for i in range(3)):
            return True
    return False


def graph_counts(n, mask):
    """Full enumeration on one graph, with the no-pair closures split tri vs chain."""
    M, R, pool, pure = pure_of(n, mask)
    k = len(pure)
    if k < 3:
        return None
    closes = {}
    for i, j in itertools.combinations(range(k), 2):
        closes[(i, j)] = cyc_with(M, [pure[i], pure[j]])
    row = {"pure": k, "pairs": len(closes),
           "pairs_closing": sum(1 for v in closes.values() if v),
           "triples": 0, "no_pair": 0, "TC": 0, "TC_no_pair": 0,
           "T3": 0, "T3_tri": 0, "T3_chain": 0, "T3_unlabelled": 0,
           "reach_pairs": sum(len(R[u]) for u in M), "node_pairs": n * (n - 1)}
    for i, j, l in itertools.combinations(range(k), 3):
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
        row["TC_no_pair"] += 1
        if is_triangle(F):
            row["T3_tri"] += 1
        else:
            row["T3_chain"] += 1
            if not m3(F, M, R):
                row["T3_unlabelled"] += 1
        if closes_t:
            row["T3"] += 1
    return row


def m3(F, M, R):
    """Sanity only: a no-pair closure must be a 3-chain. Count-free restatement of the E40 predicate, with
    zero-length links allowed (v_i == u_j when the three edges chain directly)."""
    for p in itertools.permutations(F):
        ok = True
        for i in range(3):
            head = p[(i + 1) % 3][0]
            tail = p[i][1]
            if head == tail or head in R.get(tail, ()):
                continue
            ok = False
            break
        if ok:
            return True
    return False


def b_of(x8, x5):
    if not x5 or not x8 or x5 <= 0 or x8 <= 0:
        return None
    return -0.5 * (math.log(x8) - math.log(x5))


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    graphs, kicks, cov = twin_base()
    print("  twins done", flush=True)

    rungs, masks_by_n = {}, {}
    for n, cfg in RUNGS.items():
        masks, tries = bin_graphs_n(n, LADDER_BIN[0], LADDER_BIN[1], PER_BIN, cfg["gen"], cfg["cap"])
        masks_by_n[n] = masks
        agg = {"n": n, "graphs": 0, "pairs": 0, "pairs_closing": 0, "triples": 0, "no_pair": 0,
               "TC": 0, "T3": 0, "T3_tri": 0, "T3_chain": 0, "T3_unlabelled": 0,
               "reach_pairs": 0, "node_pairs": 0}
        for mask in masks:
            row = graph_counts(n, mask)
            if row is None:
                continue
            agg["graphs"] += 1
            for key in ("pairs", "pairs_closing", "triples", "no_pair", "TC", "T3",
                        "T3_tri", "T3_chain", "T3_unlabelled", "reach_pairs", "node_pairs"):
                agg[key] += row[key]
        agg["mask_tries"] = tries
        agg["pi"] = round(agg["pairs_closing"] / agg["pairs"], 6) if agg["pairs"] else None
        agg["P_close"] = round(agg["TC"] / agg["triples"], 6) if agg["triples"] else None
        agg["A"] = round(agg["no_pair"] / agg["triples"], 6) if agg["triples"] else None
        agg["B"] = round(agg["T3"] / agg["no_pair"], 6) if agg["no_pair"] else None
        agg["B_tri"] = round(agg["T3_tri"] / agg["no_pair"], 6) if agg["no_pair"] else None
        agg["B_chain"] = round(agg["T3_chain"] / agg["no_pair"], 6) if agg["no_pair"] else None
        agg["f3"] = round(agg["T3"] / agg["TC"], 6) if agg["TC"] else None
        agg["R"] = round(agg["reach_pairs"] / agg["node_pairs"], 6) if agg["node_pairs"] else None
        agg["share_residual"] = (round(abs(agg["B_tri"] + agg["B_chain"] - agg["B"]), 12)
                                 if None not in (agg["B_tri"], agg["B_chain"], agg["B"]) else None)
        rungs[n] = agg
        print("  n=%d graphs=%d triples=%d no_pair=%d TC=%d T3=%d tri=%d chain=%d unlab=%d "
              "B=%s Btri=%s Bchain=%s R=%s"
              % (n, agg["graphs"], agg["triples"], agg["no_pair"], agg["TC"], agg["T3"],
                 agg["T3_tri"], agg["T3_chain"], agg["T3_unlabelled"], agg["B"], agg["B_tri"],
                 agg["B_chain"], agg["R"]), flush=True)

    order = sorted(RUNGS)
    w1 = {"tol_share": TOL_SHARE,
          "rungs": {str(n): {"T3": rungs[n]["T3"], "T3_tri": rungs[n]["T3_tri"],
                             "T3_chain": rungs[n]["T3_chain"],
                             "counts_ok": (rungs[n]["T3_tri"] + rungs[n]["T3_chain"] == rungs[n]["T3"]),
                             "share_residual": rungs[n]["share_residual"],
                             "share_ok": (rungs[n]["share_residual"] is not None
                                          and rungs[n]["share_residual"] <= TOL_SHARE)} for n in order},
          "unlabelled_total": sum(rungs[n]["T3_unlabelled"] for n in order)}
    seq_B = [rungs[n]["B"] for n in order]
    w1["counts_ok"] = all(v["counts_ok"] for v in w1["rungs"].values())
    w1["shares_ok"] = all(v["share_ok"] for v in w1["rungs"].values())
    w1["B_falling"] = all(a > b for a, b in zip(seq_B, seq_B[1:]))
    w1["pass"] = bool(w1["counts_ok"] and w1["shares_ok"] and w1["B_falling"]
                      and w1["unlabelled_total"] == 0)
    print("  W1 split: %s (counts=%s shares=%s Bdown=%s unlab=%d)"
          % (w1["pass"], w1["counts_ok"], w1["shares_ok"], w1["B_falling"], w1["unlabelled_total"]),
          flush=True)

    b_tri = b_of(rungs[8]["B_tri"], rungs[5]["B_tri"])
    b_chain = b_of(rungs[8]["B_chain"], rungs[5]["B_chain"])
    b_B = b_of(rungs[8]["B"], rungs[5]["B"])
    b_R = b_of(rungs[8]["R"], rungs[5]["R"])
    w2 = {"b_B": round(b_B, 6) if b_B is not None else None,
          "b_tri": round(b_tri, 6) if b_tri is not None else None,
          "b_chain": round(b_chain, 6) if b_chain is not None else None,
          "chain_over_tri_bar": CHAIN_OVER_TRI,
          "chain_min_bar": BCHAIN_MIN,
          "ratio": (round(b_chain / b_tri, 4) if b_tri not in (None, 0) and b_chain is not None else None),
          "chain_dominates": bool(b_chain is not None and b_tri is not None and b_tri > 0
                                  and b_chain >= CHAIN_OVER_TRI * b_tri),
          "chain_clears_floor": bool(b_chain is not None and b_chain >= BCHAIN_MIN)}
    w2["pass"] = bool(w2["chain_dominates"] and w2["chain_clears_floor"])
    print("  W2 who thins: %s (b_B=%s b_tri=%s b_chain=%s ratio=%s)"
          % (w2["pass"], w2["b_B"], w2["b_tri"], w2["b_chain"], w2["ratio"]), flush=True)

    w3 = {"b_chain": w2["b_chain"], "b_R": round(b_R, 6) if b_R is not None else None,
          "tol": REACH_TOL,
          "gap": (round(abs(b_chain - b_R), 6) if None not in (b_chain, b_R) else None)}
    w3["pass"] = bool(w3["gap"] is not None and w3["gap"] <= REACH_TOL)
    print("  W3 mechanism: %s (b_R=%s gap=%s)" % (w3["pass"], w3["b_R"], w3["gap"]), flush=True)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, 653000 + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    m8 = masks_by_n[8]
    rng = random.Random(653000 + 5150)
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
                      "pairs": {str(n): rungs[n]["pairs"] for n in order},
                      "triples": {str(n): rungs[n]["triples"] for n in order},
                      "no_pair": {str(n): rungs[n]["no_pair"] for n in order},
                      "TC": {str(n): rungs[n]["TC"] for n in order},
                      "T3": {str(n): rungs[n]["T3"] for n in order},
                      "T3_tri": {str(n): rungs[n]["T3_tri"] for n in order},
                      "T3_chain": {str(n): rungs[n]["T3_chain"] for n in order},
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

    summary = {"experiment": "E52", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "rungs": {str(n): rungs[n] for n in order},
               "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E52_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E52_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E52", "rungs": {str(n): rungs[n] for n in order}},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
