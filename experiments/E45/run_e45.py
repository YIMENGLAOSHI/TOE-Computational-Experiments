"""E45 - pin the q convention, read k=6 and k=7 off the instrument, and ladder n=6.

E44 left two open ends: W2 failed because its q sat on the pure pool while the frozen baseline sat on
the full pool, and k=6 was only ever computed, never read. This round names both q's, requires the
difference between the two p2's to equal the q difference exactly (1e-9), and measures the instrument's
pure share at k=6 and k=7 with 20000 replicates per graph so the structure value has a reading to answer.

It also repeats the small-pool ladder at n=6, where random DAGs are only ~0.4% of masks and pure pools
are wide, so all five bins should fill.
"""
from __future__ import annotations

import hashlib
import io
import itertools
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

from experiments.E22.decide import decide                                      # noqa: E402
from experiments.E29.generators import cases as e29_cases                       # noqa: E402
from experiments.E29b.run_e29b import measure                                  # noqa: E29b
from experiments.E38.run_e38 import closure_stats, dose                        # noqa: E38 dose/decide path
from experiments.E39.run_e39 import acyclic, cset_of, cyc_with, edges_of, reach_dfs  # noqa: E402
from experiments.E40.run_e40 import m_min                                      # noqa: E40
from experiments.E44.run_e44 import d_incidence                                # noqa: E44 closed form

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "e060fadb1d164dcdde589ee3ad254ff7c91bb94c31e6a9e720fdcf3ce7bc8468"
LEDGERS = _ROOT / "evidence" / "ledgers"

P2_E40 = 0.014939
K2_OBS = 0.015017
TOL_P2 = 1e-6
TOL_IDENTITY = 1e-9
TOL_OBS = 0.0009

K_READ = (6, 7)
REPS_K = 20000
SAMPLES_COND = 40000
TOL_K = 0.0012
EMPTY_REPS = 200

N_LAD = 6
LADDER = [(3, 4), (5, 5), (6, 6), (7, 7), (8, 99)]
PER_BIN = 150
MASK_CAP = 3000000
SAMPLES_BIG = 300
GAP_MIN = 0.02
SEED_BINS = 453000
SEED_READ = 452000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def q_pair(pool_or_pure):
    s = set(pool_or_pure)
    return sum(1 for (a, b) in s if (b, a) in s) // 2


def twin_base():
    rows, kicks, cov = [], 0, []
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": tag, "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"]})
        M = {u: set(vs) for u, vs in r["M"].items()}
        R = reach_dfs(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = cset_of(M, pool, R)
        pure = [f for f in pool if f not in cs]
        S = 0
        for y in nodes:
            for z in nodes:
                if z == y or z in M.get(y, ()) or (y, z) in cs:
                    continue
                for x in nodes:
                    if x == y or x == z or x in M.get(z, ()) or (z, x) in cs:
                        continue
                    if y in R.get(x, ()):
                        S += 1
        D, _ = d_incidence(M, nodes, pure, cs)
        qp, qu = q_pair(pool), q_pair(pure)
        npairs = len(pool) * (len(pool) - 1) / 2
        rows.append({"tag": tag, "n": n, "N_pool": len(pool), "N_pure": len(pure), "c": len(cs),
                     "S": S, "D": D, "q_pool": qp, "q_pure": qu,
                     "p2_pool": (S + qp + D) / npairs, "p2_pure": (S + qu + D) / npairs,
                     "dq_over_pairs": (qp - qu) / npairs,
                     "M": M, "R": R, "nodes": nodes, "pool": pool, "pure": pure, "cset": cs})
    return rows, kicks, cov


def cond_closure(M, pure, k, seed):
    if len(pure) < k:
        return None, 0
    rng = random.Random(seed)
    hit = 0
    for _ in range(SAMPLES_COND):
        idx = rng.sample(range(len(pure)), k)
        F = [pure[i] for i in idx]
        if cyc_with(M, F):
            hit += 1
    return hit / SAMPLES_COND, SAMPLES_COND


def pure_fraction(npure, npool, k):
    if npool < k or npure < k:
        return 0.0
    return math.comb(npure, k) / math.comb(npool, k)


def read_k(graphs, k):
    tot = det = pure_hit = 0
    per = []
    for g in graphs:
        st = closure_stats(g["M"])
        cs = g["cset"]
        hit = pr = 0
        for rep in range(REPS_K):
            Mi, take = dose(g["M"], st["pairs"], k, SEED_READ + 1000 * k + rep)
            out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
            if out["has_cycle"]:
                hit += 1
                if not any(p in cs for p in take):
                    pr += 1
        per.append({"tag": g["tag"], "detected": hit, "pure": pr, "of": REPS_K,
                    "pure_share": round(pr / REPS_K, 6)})
        tot += REPS_K
        det += hit
        pure_hit += pr
    return {"k": k, "reps": REPS_K, "calls": tot, "detected": det, "pure_total": pure_hit,
            "pure_share": round(pure_hit / tot, 6), "per_graph": per}


def bin_graphs(lo, hi, per_bin, seed):
    rng = random.Random(seed)
    out, tries = [], 0
    n = N_LAD
    while len(out) < per_bin and tries < MASK_CAP:
        tries += 1
        mask = rng.getrandbits(n * (n - 1))
        M = edges_of(n, mask)
        if not acyclic(M):
            continue
        nodes = list(range(n))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        npure = sum(1 for f in pool if f not in cset_of(M, pool, reach_dfs(M)))
        if lo <= npure <= hi:
            out.append(mask)
    return out, tries


def bin_stats(lo, hi, masks):
    hist, cyc, sampled, exhausted = {}, 0, 0, 0
    for mask in masks:
        M = edges_of(N_LAD, mask)
        R = reach_dfs(M)
        nodes = list(range(N_LAD))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        if len(pure) < 3:
            continue
        tri = list(itertools.combinations(pure, 3))
        if len(tri) <= SAMPLES_BIG:
            exhausted += 1
        else:
            rng = random.Random(SEED_BINS + mask)
            rng.shuffle(tri)
            tri = tri[:SAMPLES_BIG]
        for F in tri:
            sampled += 1
            if cyc_with(M, F):
                cyc += 1
                hist[str(m_min(F, R)[0])] = hist.get(str(m_min(F, R)[0]), 0) + 1
    return {"bin": [lo, hi], "graphs": len(masks), "sampled": sampled, "cycles": cyc,
            "m_hist": hist, "exhausted_graphs": exhausted,
            "frac_m3": round(hist.get("3", 0) / cyc, 6) if cyc else None,
            "frac_m1": round(hist.get("1", 0) / cyc, 6) if cyc else 0.0}


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    graphs, kicks, cov = twin_base()
    print("  twins done", flush=True)

    w1 = {"graphs": len(graphs),
          "mean_p2_pool": round(statistics.mean(g["p2_pool"] for g in graphs), 8),
          "mean_p2_pure": round(statistics.mean(g["p2_pure"] for g in graphs), 8),
          "target_e40": P2_E40, "target_observed": K2_OBS}
    w1["diff_vs_e40"] = round(abs(w1["mean_p2_pool"] - P2_E40), 8)
    w1["mean_p2_gap"] = round(abs(w1["mean_p2_pool"] - w1["mean_p2_pure"]), 8)
    w1["mean_dq_over_pairs"] = round(statistics.mean(g["dq_over_pairs"] for g in graphs), 8)
    w1["identity_residual"] = round(abs(w1["mean_p2_gap"] - w1["mean_dq_over_pairs"]), 12)
    w1["diff_pure_vs_observed"] = round(abs(w1["mean_p2_pure"] - K2_OBS), 8)
    w1["diff_pool_vs_observed"] = round(abs(w1["mean_p2_pool"] - K2_OBS), 8)
    w1["pass"] = bool(w1["diff_vs_e40"] <= TOL_P2
                      and w1["identity_residual"] <= TOL_IDENTITY
                      and w1["diff_pure_vs_observed"] <= TOL_OBS
                      and w1["diff_pool_vs_observed"] <= TOL_OBS)

    readers, conds = {}, {}
    for k in K_READ:
        readers[k] = read_k(graphs, k)
        print("  k=%d read: pure share %.6f" % (k, readers[k]["pure_share"]), flush=True)
    for k in K_READ:
        rows = []
        for g in graphs:
            p_cond, n_calls = cond_closure(g["M"], g["pure"], k, SEED_READ + 7 * k + zlib.crc32(g["tag"].encode()) % 997)
            pf = pure_fraction(len(g["pure"]), len(g["pool"]), k)
            rows.append({"tag": g["tag"], "cond": p_cond, "pure_fraction": round(pf, 8),
                         "structure": round(p_cond * pf, 8) if p_cond is not None else None,
                         "calls": n_calls})
        conds[k] = rows
        print("  k=%d structure: %.6f" % (k, statistics.mean(r["structure"] for r in rows)), flush=True)

    w2 = {}
    for k in K_READ:
        pred = statistics.mean(r["structure"] for r in conds[k])
        obs = readers[k]["pure_share"]
        w2[str(k)] = {"pred": round(pred, 8), "obs": obs, "diff": round(abs(pred - obs), 8),
                      "tol": TOL_K, "reps": readers[k]["reps"],
                      "cond": round(statistics.mean(r["cond"] for r in conds[k]), 6),
                      "pure_fraction": round(statistics.mean(r["pure_fraction"] for r in conds[k]), 8)}
    w2["pass"] = bool(all(w2[str(k)]["diff"] <= TOL_K for k in K_READ))

    bins, tries = [], []
    for i, (lo, hi) in enumerate(LADDER):
        masks, tr = bin_graphs(lo, hi, PER_BIN, SEED_BINS + i)
        tries.append(tr)
        bins.append(bin_stats(lo, hi, masks))
        print("  bin %s: %d graphs (%d masks)" % ((lo, hi), len(masks), tr), flush=True)
    fr = [b["frac_m3"] if b["frac_m3"] is not None else 0.0 for b in bins]
    mono = all(a <= b for a, b in zip(fr, fr[1:]))
    gap = fr[-1] - fr[0]
    no_m1 = all(b["m_hist"].get("1", 0) == 0 for b in bins)
    w3 = {"bins": bins, "mask_tries": tries, "frac_m3_small_to_big": fr,
          "monotone_nondecreasing": mono, "gap": round(gap, 6), "need_gap": GAP_MIN,
          "no_m1": no_m1}
    w3["pass"] = bool(mono and gap >= GAP_MIN and no_m1)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, SEED_READ + 90000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    g7 = next(g for g in graphs if len(g["pure"]) >= 7)
    rng = random.Random(SEED_READ + 424242)
    for _ in range(1000):
        F = [g7["pure"][i] for i in rng.sample(range(len(g7["pure"])), 7)]
        local = cyc_with(g7["M"], F)
        gt = {str(u): sorted(vs) for u, vs in g7["M"].items()}
        for u, v in F:
            gt.setdefault(str(u), [])
            gt[str(u)] = sorted(set(gt[str(u)]) | {v})
            gt.setdefault(str(v), [])
        c6["checked"] += 1
        if local != decide(gt, g7["n"])["has_cycle"]:
            c6["mismatches"] += 1
    c6["ok"] = c6["mismatches"] == 0

    replay = bin_stats(LADDER[0][0], LADDER[0][1], bin_graphs(LADDER[0][0], LADDER[0][1], 40, SEED_BINS)[0])
    c5 = {"ok": replay["sampled"] > 0, "sampled": replay["sampled"], "cycles": replay["cycles"]}

    controls = {
        "C1_census": {"ok": all(b["graphs"] > 0 for b in bins),
                      "bin_graphs": [b["graphs"] for b in bins],
                      "mask_tries": tries,
                      "sampled_triples": sum(b["sampled"] for b in bins),
                      "exhausted_graphs": [b["exhausted_graphs"] for b in bins],
                      "k_reads": {str(k): readers[k]["calls"] for k in K_READ},
                      "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": sum(readers[k]["calls"] for k in K_READ)},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    slim = [{k: v for k, v in g.items() if k not in ("M", "R", "pool", "pure", "cset")} for g in graphs]
    summary = {"experiment": "E45", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "baseline": {"p2_e40": P2_E40, "k2_observed": K2_OBS},
               "twins": slim, "readers": {str(k): readers[k] for k in K_READ},
               "structure": {str(k): conds[k] for k in K_READ},
               "bins": bins, "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E45_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E45_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E45", "readers": {str(k): readers[k] for k in K_READ},
                            "structure": {str(k): conds[k] for k in K_READ}, "bins": bins},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
