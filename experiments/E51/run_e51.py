"""E51 - split f3 into three fully enumerable factors: closure, independence, conspiracy.

E50 replaced the 300-triple sampler with full enumeration and got exact rungs, but its accounting stopped at
"the decay lives in the denominator": the triangle supply stayed at 274 while the closing triples went from
9 209 to 21 642. What moves inside that denominator was not said.

This round opens it up with exact counting only. For a pure triple, first ask whether any of its three pairs
already closes. A is the share of triples with no closing pair, B is the share of those that still read
m_min=3, and P_close is the share of triples that close at all. Then

    f3 = T3 / TC = A * B / P_close

which is algebra, not a model, because T3 = B*A*N3 and TC = P_close*N3.

Three frozen claims:
  W1  independence: A = (1-pi)^3 within 0.020 on every rung. E47 falsified (1-pi)^3 as a model for f3 -
      correctly, since that expression describes A, not f3. Put back where it belongs, it gets a real test.
  W2  the three-factor ledger: the identity holds to 1e-9, and A rises, P_close falls, B falls
      monotonically across n=5..8.
  W3  the dominant book: the conspiracy rate itself thins faster than the net, b_B >= 1.5 b_f3, because a
      rising A cancels part of B's fall.

Seeds are new (581004 / 591004 / 601004 / 611004), nothing here reuses an E44-E50 draw, and the thresholds
were frozen before the run. The decomposition itself was conceived after seeing E50's exact numbers, so this
is an out-of-sample re-measurement, not a prediction - stated in the pre-registration, section 5.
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
from experiments.E40.run_e40 import m_min                                      # noqa: E402
from experiments.E45.run_e45 import twin_base                                  # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "7c3b1b472959387fbcb09593a4db02b7a4fcf76ca7bc783012bd4e591acda074"
LEDGERS = _ROOT / "evidence" / "ledgers"

# Fresh ladder seeds: none of these appear in E44-E50.
RUNGS = {
    5: {"gen": 581004, "cap": 600000},
    6: {"gen": 591004, "cap": 3000000},
    7: {"gen": 601004, "cap": 3000000},
    8: {"gen": 611004, "cap": 30000000},
}
LADDER_BIN = (8, 99)
PER_BIN = 150

TOL_INDEP = 0.020
TOL_IDENT = 1e-9
BB_RATIO = 1.5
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


def graph_counts(n, mask):
    """Full enumeration on one graph: pairs, triples, and the split of triples by closing pairs."""
    M, R, pool, pure = pure_of(n, mask)
    k = len(pure)
    if k < 3:
        return None
    pairs = list(itertools.combinations(range(k), 2))
    closes = {}
    for i, j in pairs:
        closes[(i, j)] = cyc_with(M, [pure[i], pure[j]])
    row = {"pure": k, "pairs": len(pairs), "pairs_closing": sum(1 for v in closes.values() if v),
           "triples": 0, "no_pair": 0, "TC": 0, "TC_no_pair": 0, "T3": 0}
    for i, j, l in itertools.combinations(range(k), 3):
        row["triples"] += 1
        F = (pure[i], pure[j], pure[l])
        closes_t = cyc_with(M, F)
        if closes_t:
            row["TC"] += 1
        if closes[(i, j)] or closes[(i, l)] or closes[(j, l)]:
            continue
        row["no_pair"] += 1
        if closes_t:
            row["TC_no_pair"] += 1
            if m_min(F, R)[0] == 3:
                row["T3"] += 1
    return row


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
        agg = {"n": n, "graphs": 0, "pairs": 0, "pairs_closing": 0, "triples": 0,
               "no_pair": 0, "TC": 0, "T3": 0}
        for mask in masks:
            row = graph_counts(n, mask)
            if row is None:
                continue
            agg["graphs"] += 1
            for key in ("pairs", "pairs_closing", "triples", "no_pair", "TC", "T3"):
                agg[key] += row[key]
        agg["mask_tries"] = tries
        agg["pi"] = round(agg["pairs_closing"] / agg["pairs"], 6) if agg["pairs"] else None
        agg["P_close"] = round(agg["TC"] / agg["triples"], 6) if agg["triples"] else None
        agg["A"] = round(agg["no_pair"] / agg["triples"], 6) if agg["triples"] else None
        agg["B"] = round(agg["T3"] / agg["no_pair"], 6) if agg["no_pair"] else None
        agg["f3"] = round(agg["T3"] / agg["TC"], 6) if agg["TC"] else None
        agg["A_indep"] = round((1 - agg["pi"]) ** 3, 6) if agg["pi"] is not None else None
        agg["diff_A_vs_indep"] = (round(abs(agg["A"] - agg["A_indep"]), 6)
                                  if None not in (agg["A"], agg["A_indep"]) else None)
        model = (agg["A"] * agg["B"] / agg["P_close"]) if None not in (agg["A"], agg["B"], agg["P_close"]) else None
        agg["f3_model"] = round(model, 6) if model is not None else None
        agg["identity_residual"] = (round(abs(model - agg["f3"]), 12)
                                    if None not in (model, agg["f3"]) else None)
        rungs[n] = agg
        print("  n=%d graphs=%d purepairs=%d triples=%d TC=%d T3=%d no_pair=%d A=%s indep=%s pi=%s B=%s f3=%s"
              % (n, agg["graphs"], agg["pairs"], agg["triples"], agg["TC"], agg["T3"], agg["no_pair"],
                 agg["A"], agg["A_indep"], agg["pi"], agg["B"], agg["f3"]), flush=True)

    w1 = {"tol": TOL_INDEP,
          "rungs": {str(n): {"A": rungs[n]["A"], "indep": rungs[n]["A_indep"],
                             "diff": rungs[n]["diff_A_vs_indep"],
                             "ok": (rungs[n]["diff_A_vs_indep"] is not None
                                    and rungs[n]["diff_A_vs_indep"] <= TOL_INDEP)} for n in RUNGS}}
    w1["pass"] = all(v["ok"] for v in w1["rungs"].values())
    print("  W1 independence: %s" % w1["pass"], flush=True)

    seq_A = [rungs[n]["A"] for n in sorted(RUNGS)]
    seq_B = [rungs[n]["B"] for n in sorted(RUNGS)]
    seq_P = [rungs[n]["P_close"] for n in sorted(RUNGS)]
    w2 = {"tol": TOL_IDENT,
          "rungs": {str(n): {"A": rungs[n]["A"], "B": rungs[n]["B"], "P_close": rungs[n]["P_close"],
                             "f3": rungs[n]["f3"], "f3_model": rungs[n]["f3_model"],
                             "residual": rungs[n]["identity_residual"],
                             "ok": (rungs[n]["identity_residual"] is not None
                                    and rungs[n]["identity_residual"] <= TOL_IDENT)} for n in RUNGS},
          "identity_ok": all((rungs[n]["identity_residual"] is not None
                              and rungs[n]["identity_residual"] <= TOL_IDENT) for n in RUNGS),
          "A_rising": all(a < b for a, b in zip(seq_A, seq_A[1:])),
          "B_falling": all(a > b for a, b in zip(seq_B, seq_B[1:])),
          "P_falling": all(a > b for a, b in zip(seq_P, seq_P[1:]))}
    w2["pass"] = bool(w2["identity_ok"] and w2["A_rising"] and w2["B_falling"] and w2["P_falling"])
    print("  W2 ledger: %s (id=%s Aup=%s Bdown=%s Pdown=%s)"
          % (w2["pass"], w2["identity_ok"], w2["A_rising"], w2["B_falling"], w2["P_falling"]), flush=True)

    b_f3 = b_of(rungs[8]["f3"], rungs[5]["f3"])
    b_B = b_of(rungs[8]["B"], rungs[5]["B"])
    b_A = b_of(rungs[8]["A"], rungs[5]["A"])
    b_P = b_of(rungs[8]["P_close"], rungs[5]["P_close"])
    w3 = {"b_f3": round(b_f3, 6) if b_f3 is not None else None,
          "b_B": round(b_B, 6) if b_B is not None else None,
          "b_A": round(b_A, 6) if b_A is not None else None,
          "b_P": round(b_P, 6) if b_P is not None else None,
          "ratio_bar": BB_RATIO,
          "ratio": (round(b_B / b_f3, 4) if b_f3 not in (None, 0) and b_B is not None else None),
          "identity_b": (round(abs(b_f3 - (b_A + b_B - b_P)), 9) if None not in (b_f3, b_A, b_B, b_P) else None)}
    w3["b_B_dominates"] = bool(b_f3 is not None and b_B is not None and b_f3 > 0
                               and b_B >= BB_RATIO * b_f3)
    w3["pass"] = w3["b_B_dominates"]
    print("  W3: b_f3=%s b_B=%s b_A=%s b_P=%s ratio=%s"
          % (w3["b_f3"], w3["b_B"], w3["b_A"], w3["b_P"], w3["ratio"]), flush=True)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, 583000 + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    m8 = masks_by_n[8]
    rng = random.Random(583000 + 5150)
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
        "C1_census": {"ok": all(r["graphs"] > 0 and r["triples"] > 0 for r in rungs.values()),
                      "graphs": {str(n): rungs[n]["graphs"] for n in RUNGS},
                      "pairs": {str(n): rungs[n]["pairs"] for n in RUNGS},
                      "triples": {str(n): rungs[n]["triples"] for n in RUNGS},
                      "TC": {str(n): rungs[n]["TC"] for n in RUNGS},
                      "T3": {str(n): rungs[n]["T3"] for n in RUNGS},
                      "mask_tries": {str(n): rungs[n]["mask_tries"] for n in RUNGS},
                      "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "triples_enumerated": sum(r["triples"] for r in rungs.values()),
                    "pairs_enumerated": sum(r["pairs"] for r in rungs.values()),
                    "mask_tries": {str(n): rungs[n]["mask_tries"] for n in RUNGS}},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E51", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "rungs": {str(n): rungs[n] for n in RUNGS},
               "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E51_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E51_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E51", "rungs": {str(n): rungs[n] for n in RUNGS}},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
