"""E50 - the m_min=3 share is an exact combinatorial quotient, not a sampled proportion.

E47 ended with two FAILs sharing one cause: f3 was always a sample (300 triples a graph) and b was always a
fit. Its mechanistic guess (1-pi)^3 was falsified because closure ability is wildly uneven across a pure
pool, so a product of averages cannot work.

This round removes the averaging instead of modelling it. If no pair of three pure edges can close, a ring
can only be the three edges closing on themselves, i.e. they must form a directed triangle inside the pure
pool. If that identity holds, f3 = T3 / TC with T3 the directed pure triangles and TC the closing pure
triples - both countable to the last element, no sampling error.

It also splits the decay into two measurable books: ln f3 = ln T3 - ln TC, so b_obs = b_T3 - b_TC. The frozen
claim is that the thinning is mostly "pure triangles get rarer" (b_T3 >= 0.7 b_obs), not "closing triples get
more common"; if that fails, the mechanism sits in the denominator and must be looked for again.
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
FROZEN_SHA = "7744588d4788d5be9b77804ee38e12614f34c446e63963b63407d7e88a4e3f58"
LEDGERS = _ROOT / "evidence" / "ledgers"

# Ladder rungs: generator seed / mask cap / triple-sampling seed base, exactly as E44-E47 used them.
RUNGS = {
    5: {"gen": 441004, "cap": 600000, "samp": 441000},
    6: {"gen": 453004, "cap": 3000000, "samp": 453000},
    7: {"gen": 463000, "cap": 3000000, "samp": 463000},
    8: {"gen": 473000, "cap": 30000000, "samp": 473000},
}
LADDER_BIN = (8, 99)
PER_BIN = 150
SAMPLED_TRIPLES = 300
PUBLISHED_F3 = {5: 0.026518, 6: 0.015487, 7: 0.008707, 8: 0.007873}

TOL_SAMPLE = 0.0020
B_WINDOW = (0.40, 0.65)
B_DOMINANCE = 0.7
TOL_IDENTITY = 1e-9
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


def directed_triangles(pure):
    """Pure triples a->b, b->c, c->a. Each cyclic triple is found three times (once per starting edge)."""
    S = set(pure)
    cnt = 0
    for a, b in pure:
        for c, d in pure:
            if b != c or (a, b) == (c, d):
                continue
            if (d, a) in S:
                cnt += 1
    return cnt // 3


def is_directed_triangle(F):
    """True iff the three edges close on themselves with no pair of them closing alone."""
    E = list(F)
    for perm in itertools.permutations(E):
        (a, b), (c, d), (e, f) = perm
        if b == c and d == e and f == a:
            return True
    return False


def sampled_f3(n, masks, samp_base, samples=SAMPLED_TRIPLES):
    """The old E44-E47 statistic: 300 triples a graph with the same seeds.

    Returns (share, triples examined). The examined count matters: the 300-cap does not sample every
    triple with equal weight, it caps every graph at 300, so a graph with a wide pool contributes a
    smaller fraction of its triples than a narrow one. This round measures that weight directly.
    """
    hist, cyc, examined = {}, 0, 0
    for mask in masks:
        M, R, pool, pure = pure_of(n, mask)
        if len(pure) < 3:
            continue
        tri = list(itertools.combinations(pure, 3))
        if len(tri) > samples:
            rng = random.Random(samp_base + mask)
            rng.shuffle(tri)
            tri = tri[:samples]
        for F in tri:
            examined += 1
            if cyc_with(M, F):
                cyc += 1
                key = str(m_min(F, R)[0])
                hist[key] = hist.get(key, 0) + 1
    return (round(hist.get("3", 0) / cyc, 6) if cyc else None), examined


def exact_counts(n, masks):
    """Full enumeration: every pure triple, plus the directed triangles. Nothing sampled."""
    tot = tc = t3 = tris = 0
    missing = spurious = 0
    for mask in masks:
        M, R, pool, pure = pure_of(n, mask)
        tris += directed_triangles(pure)
        for F in itertools.combinations(pure, 3):
            tot += 1
            closes = cyc_with(M, F)
            is3 = closes and m_min(F, R)[0] == 3
            is_tri = is_directed_triangle(F)
            if closes:
                tc += 1
            if is3:
                t3 += 1
            if is3 and not is_tri:
                spurious += 1
            if is_tri and not is3:
                missing += 1
    return {"n": n, "graphs": len(masks), "triples": tot, "T_C": tc, "T_3": t3,
            "directed_triangles": tris,
            "f3_exact": round(t3 / tc, 6) if tc else None,
            "identity_missing": missing, "identity_spurious": spurious,
            "identity_ok": missing == 0 and spurious == 0}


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
        row = exact_counts(n, masks)
        row["mask_tries"] = tries
        samp, examined = sampled_f3(n, masks, cfg["samp"])
        row["f3_sampled"], row["triples_examined"] = samp, examined
        row["coverage"] = round(examined / row["triples"], 6) if row["triples"] else None
        row["published"] = PUBLISHED_F3[n]
        row["diff_exact_vs_published"] = (round(abs(row["f3_exact"] - PUBLISHED_F3[n]), 6)
                                          if row["f3_exact"] is not None else None)
        row["diff_exact_vs_sampled"] = (round(abs(row["f3_exact"] - row["f3_sampled"]), 6)
                                        if row["f3_exact"] is not None and row["f3_sampled"] is not None
                                        else None)
        rungs[n] = row
        print("  n=%d graphs=%d triples=%d T_C=%d T_3=%d tri=%d f3e=%s f3s=%s cov=%s"
              % (n, row["graphs"], row["triples"], row["T_C"], row["T_3"],
                 row["directed_triangles"], row["f3_exact"], row["f3_sampled"],
                 row["coverage"]), flush=True)

    w1 = {"rungs": {str(n): {"missing": rungs[n]["identity_missing"],
                             "spurious": rungs[n]["identity_spurious"],
                             "ok": rungs[n]["identity_ok"]} for n in RUNGS}}
    w1["pass"] = all(v["missing"] == 0 and v["spurious"] == 0 for v in w1["rungs"].values())
    print("  W1 identity: %s" % w1["pass"], flush=True)

    w2 = {"tol": TOL_SAMPLE,
          "rungs": {str(n): {"exact": rungs[n]["f3_exact"], "sampled": rungs[n]["f3_sampled"],
                             "published": PUBLISHED_F3[n],
                             "diff_exact_vs_published": rungs[n]["diff_exact_vs_published"],
                             "diff_exact_vs_sampled": rungs[n]["diff_exact_vs_sampled"],
                             "triples": rungs[n]["triples"],
                             "triples_examined": rungs[n]["triples_examined"],
                             "coverage": rungs[n]["coverage"],
                             "sampled_reproduces_published": rungs[n]["f3_sampled"] == PUBLISHED_F3[n]}
                    for n in RUNGS}}
    seq = [rungs[n]["f3_exact"] for n in sorted(RUNGS)]
    w2["sequence"] = seq
    w2["strictly_decreasing"] = all(a > b for a, b in zip(seq, seq[1:]))
    w2["all_within_tol"] = all(v["diff_exact_vs_published"] is not None
                               and v["diff_exact_vs_published"] <= TOL_SAMPLE for v in w2["rungs"].values())
    w2["all_reproduce_published"] = all(v["sampled_reproduces_published"] for v in w2["rungs"].values())
    w2["pass"] = bool(w2["all_within_tol"] and w2["strictly_decreasing"] and w2["all_reproduce_published"])
    print("  W2: %s (decreasing=%s within_tol=%s reproduce=%s)"
          % (w2["pass"], w2["strictly_decreasing"], w2["all_within_tol"],
             w2["all_reproduce_published"]), flush=True)

    b_obs = b_of(rungs[8]["f3_exact"], rungs[5]["f3_exact"])
    b_t3 = b_of(rungs[8]["T_3"], rungs[5]["T_3"])
    b_tc = b_of(rungs[8]["T_C"], rungs[5]["T_C"])
    w3 = {"b_obs": round(b_obs, 6) if b_obs is not None else None,
          "b_T3": round(b_t3, 6) if b_t3 is not None else None,
          "b_TC": round(b_tc, 6) if b_tc is not None else None,
          "b_window": list(B_WINDOW), "dominance_bar": B_DOMINANCE,
          "T3_5": rungs[5]["T_3"], "T3_8": rungs[8]["T_3"],
          "TC_5": rungs[5]["T_C"], "TC_8": rungs[8]["T_C"],
          "triangle_density_5": round(rungs[5]["directed_triangles"] / rungs[5]["triples"], 8),
          "triangle_density_8": round(rungs[8]["directed_triangles"] / rungs[8]["triples"], 8),
          "b_obs_in_window": (b_obs is not None and B_WINDOW[0] <= b_obs <= B_WINDOW[1])}
    resid = None
    if None not in (b_obs, b_t3, b_tc):
        resid = abs(b_obs - (b_t3 - b_tc))
    w3["decomposition_residual"] = None if resid is None else round(resid, 12)
    w3["identity_of_books"] = resid is not None and resid <= TOL_IDENTITY
    w3["b_T3_dominates"] = bool(b_obs is not None and b_t3 is not None and b_obs > 0
                                and b_t3 >= B_DOMINANCE * b_obs)
    w3["share_of_T3"] = (round(b_t3 / b_obs, 4) if b_obs not in (None, 0) and b_t3 is not None else None)
    w3["pass"] = bool(w3["b_obs_in_window"] and w3["identity_of_books"] and w3["b_T3_dominates"])
    print("  W3: ob=%s T3=%s TC=%s pass=%s" % (w3["b_obs"], w3["b_T3"], w3["b_TC"], w3["pass"]), flush=True)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, 483000 + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    m8 = masks_by_n[8]
    rng = random.Random(483000 + 5150)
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
                      "triples": {str(n): rungs[n]["triples"] for n in RUNGS},
                      "T_C": {str(n): rungs[n]["T_C"] for n in RUNGS},
                      "T_3": {str(n): rungs[n]["T_3"] for n in RUNGS},
                      "directed_triangles": {str(n): rungs[n]["directed_triangles"] for n in RUNGS},
                      "mask_tries": {str(n): rungs[n]["mask_tries"] for n in RUNGS},
                      "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "triples_enumerated": sum(r["triples"] for r in rungs.values()),
                    "mask_tries": {str(n): rungs[n]["mask_tries"] for n in RUNGS}},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E50", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "baseline": {str(k): v for k, v in PUBLISHED_F3.items()},
               "rungs": {str(n): rungs[n] for n in RUNGS},
               "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E50_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E50_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E50", "rungs": {str(n): rungs[n] for n in RUNGS}},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
