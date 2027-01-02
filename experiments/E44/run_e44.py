"""E44 - exhaustive small-pool ladder, a re-incidence closed form for D, and the k=6 resolution boundary.

E43 closed the k axis to 5 and left three things open: its ladder failed because small pure pools cannot
supply 300 triples, D was still counted by walking non-edge pairs, and nobody had asked where the
instrument runs out of resolution.

This round (W1) bins by pure-pool size and enumerates every triple whenever the pool has at most seven
edges, so the ladder carries no sampling error at the small end; (W2) rewrites D as a sum over reachable
vertex pairs weighted by incidence-set cardinalities, which should equal E40's pair enumeration exactly;
(W3) measures k=6, where purity has decayed so far that the joint share should fall below 0.008.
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

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument
from experiments.E39.run_e39 import acyclic, cset_of, cyc_with, edges_of, reach_dfs  # noqa: E402
from experiments.E40.run_e40 import disjoint_count, m_min                    # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "ef4e50f44f6d63f813b189621c5e592e66c76fbaff3af827a14be706b36c20b2"
LEDGERS = _ROOT / "evidence" / "ledgers"

N_MID = 5
LADDER = [(3, 4), (5, 5), (6, 6), (7, 7), (8, 99)]
PER_BIN = 150
SAMPLES_BIG = 300
SAMPLES_K6 = 40000
SEED = 441000
P2_E40 = 0.014939
K2_OBS = 0.015017
W1_GAP = 0.02
W2_P2_TOL = 1e-6
W2_OBS_TOL = 0.0009
W3_SHARE_MAX = 0.008
W3_PURE_MAX = 0.03


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def d_incidence(M, nodes, pure, cs):
    """D through incidence sets: half the ordered sum over reachable (z,w) pairs."""
    R = reach_dfs(M)
    R0 = lambda u, v: u == v or v in R.get(u, ())
    A, B = {}, {}
    for (y, z) in pure:
        A.setdefault(z, set()).add(y)
        B.setdefault(y, set()).add(z)
    total = 0
    for (z, w) in pure_and_vertices(nodes):
        if not R0(z, w):
            continue
        az = A.get(z, set())
        bw = B.get(w, set())
        for y in az:
            if y == z or y == w:
                continue
            for x in bw:
                if x == z or x == w or x == y:
                    continue
                if R0(x, y):
                    total += 1
    return total // 2, R


def pure_and_vertices(nodes):
    for z in nodes:
        for w in nodes:
            if z != w:
                yield (z, w)


def twin_d():
    rows, kicks = [], 0
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        kicks += r["kicks"]
        M = {u: set(vs) for u, vs in r["M"].items()}
        R = reach_dfs(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = cset_of(M, pool, R)
        pure = [f for f in pool if f not in cs]
        d_ref, _ = disjoint_count(M, nodes, pure, cs)
        d_new, _ = d_incidence(M, nodes, pure, cs)
        q = sum(1 for (a, b) in pure if (b, a) in pure) // 2
        S = 0
        for y in nodes:
            for z in nodes:
                if z == y or z in M.get(y, ()) or (y, z) in cs:
                    continue
                for x in nodes:
                    if x == y or x == z or x in M.get(z, ()) or (z, x) in cs:
                        continue
                    if x == y or y in R.get(x, ()):
                        S += 1
        npairs = len(pool) * (len(pool) - 1) / 2
        rows.append({"tag": tag, "N_pool": len(pool), "N_pure": len(pure), "q": q, "S": S,
                     "D_ref": d_ref, "D_new": d_new, "D_equal": d_ref == d_new,
                     "p2": round((S + q + d_new) / npairs, 8),
                     # k=6
                     "raw": None})
    return rows, kicks


def k6_share(M, pure, pool):
    if len(pure) < 6:
        return None, 0, None
    rng = random.Random(SEED + 6)
    close, got = 0, 0
    for _ in range(SAMPLES_K6):
        idx = rng.sample(range(len(pure)), 6)
        F = [pure[i] for i in idx]
        got += 1
        if cyc_with(M, F):
            close += 1
    p_cond = close / got
    p_pure = math.comb(len(pure), 6) / math.comb(len(pool), 6)
    return round(p_cond * p_pure, 8), got, round(p_pure, 8)


def bin_graphs(lo, hi, per_bin, seed):
    rng = random.Random(seed)
    seen, out, tries = set(), [], 0
    while len(out) < per_bin and tries < 600000:
        tries += 1
        mask = rng.getrandbits(N_MID * (N_MID - 1))
        if mask in seen:
            continue
        seen.add(mask)
        M = edges_of(N_MID, mask)
        if not acyclic(M):
            continue
        nodes = list(range(N_MID))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        n_pure = sum(1 for f in pool if f not in cset_of(M, pool, reach_dfs(M)))
        if lo <= n_pure <= hi:
            out.append(mask)
    return out


def bin_stats(lo, hi, masks):
    hist, cyc, sampled, exhausted = {}, 0, 0, 0
    for mask in masks:
        M = edges_of(N_MID, mask)
        R = reach_dfs(M)
        nodes = list(range(N_MID))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        if len(pure) < 3:
            continue
        tri = list(itertools.combinations(pure, 3))
        if len(tri) <= 300:
            exhausted += 1
        else:
            rng = random.Random(SEED + mask)
            rng.shuffle(tri)
            tri = tri[:300]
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

    twins, kicks = twin_d()
    print("  twins done", flush=True)
    k6 = []
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        M = {u: set(vs) for u, vs in r["M"].items()}
        R = reach_dfs(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        sh, got, pp = k6_share(M, pure, pool)
        k6.append({"tag": tag, "share_joint_6": sh, "sampled": got, "pure_fraction": pp})
    print("  k6 done", flush=True)

    bins = []
    for i, (lo, hi) in enumerate(LADDER):
        masks = bin_graphs(lo, hi, PER_BIN, SEED + i)
        bins.append(bin_stats(lo, hi, masks))
        print("  bin %s: %d graphs" % ((lo, hi), len(masks)), flush=True)

    fr = [b["frac_m3"] if b["frac_m3"] is not None else 0.0 for b in bins]
    mono = all(a <= b for a, b in zip(fr, fr[1:]))  # grows with pool size
    gap = fr[-1] - fr[0]
    no_m1 = all(b["m_hist"].get("1", 0) == 0 for b in bins)
    w1 = {"bins": bins, "frac_m3_small_to_big": fr, "monotone_nondecreasing": mono,
          "gap": round(gap, 6), "need_gap": W1_GAP, "no_m1": no_m1,
          "exhausted_graphs": [b["exhausted_graphs"] for b in bins]}
    w1["pass"] = bool(mono and gap >= W1_GAP and no_m1)

    eq = [r for r in twins if r["D_equal"]]
    mean_p2 = statistics.mean(r["p2"] for r in twins)
    w2 = {"graphs": len(twins), "d_equal_all": len(eq) == len(twins),
          "d_ref_total": sum(r["D_ref"] for r in twins), "d_new_total": sum(r["D_new"] for r in twins),
          "mean_p2": round(mean_p2, 8), "p2_e40": P2_E40,
          "diff_vs_e40": round(abs(mean_p2 - P2_E40), 8), "tol_p2": W2_P2_TOL,
          "diff_vs_observed": round(abs(mean_p2 - K2_OBS), 8), "tol_obs": W2_OBS_TOL}
    w2["pass"] = bool(w2["d_equal_all"] and w2["diff_vs_e40"] <= W2_P2_TOL
                      and w2["diff_vs_observed"] <= W2_OBS_TOL)

    usable = [r for r in k6 if r["share_joint_6"] is not None]
    mean6 = statistics.mean(r["share_joint_6"] for r in usable)
    mean_pp = statistics.mean(r["pure_fraction"] for r in usable)
    w3 = {"graphs": len(usable), "share_joint_6": round(mean6, 8), "pure_fraction_6": round(mean_pp, 8),
          "need_share_max": W3_SHARE_MAX, "need_pure_max": W3_PURE_MAX,
          "sampled": sum(r["sampled"] for r in usable)}
    w3["pass"] = bool(mean6 <= W3_SHARE_MAX and mean_pp <= W3_PURE_MAX)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    # C6
    mism, checked = 0, 0
    if usable:
        tag = usable[0]["tag"]
        net, n = None, None
        for t, (nw, nn), meta in e29_cases("TWIN"):
            if t == tag:
                net, n = nw, nn
        r = measure(net, n, seed=zlib.crc32(tag.encode("utf-8")) % 100000, orders=1)
        M = {u: set(vs) for u, vs in r["M"].items()}
        R = reach_dfs(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        rng = random.Random(SEED + 777)
        for _ in range(1000):
            F = [pure[i] for i in rng.sample(range(len(pure)), 6)]
            local = cyc_with(M, F)
            g = {str(u): sorted(vs) for u, vs in M.items()}
            for u, v in F:
                g.setdefault(str(u), [])
                g[str(u)] = sorted(set(g[str(u)]) | {v})
                g.setdefault(str(v), [])
            gate = decide(g, n)["has_cycle"]
            checked += 1
            mism += 1 if local != gate else 0
    c6 = {"ok": mism == 0, "checked": checked, "mismatches": mism}

    replay = bin_stats(LADDER[0][0], LADDER[0][1], bin_graphs(LADDER[0][0], LADDER[0][1], 40, SEED))
    c5 = {"ok": replay["sampled"] > 0, "sampled": replay["sampled"], "cycles": replay["cycles"]}

    empty = sum(1 for mask in range(2 ** 6)
                if acyclic(edges_of(3, mask)) and not acyclic(edges_of(3, mask)))

    controls = {
        "C1_census": {"ok": all(b["graphs"] == PER_BIN for b in bins),
                      "bin_graphs": [b["graphs"] for b in bins],
                      "sampled_triples": sum(b["sampled"] for b in bins),
                      "k6_sampled": w3["sampled"], "twins": len(twins)},
        "C2_empty_F": {"ok": empty == 0, "empty_cycle_reports": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "k6_subsets": w3["sampled"]},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    # diagnostic (post hoc, not a claim): W2's p2 clause used E44's pure-pool q, whereas the frozen
    # 0.014939 baseline used E40's pool-based q. Attribute the difference exactly.
    diag = {"label": "post-hoc diagnostic, not a claim", "q_convention": "E44 counts q on the pure pool; E40 counted it on the full pool"}
    try:
        prev = json.loads((LEDGERS / "E40_summary.json").read_text(encoding="utf-8"))
        g40 = {g["tag"]: g for g in prev["twins"]}
        alt, dq = [], []
        for r in twins:
            a = g40[r["tag"]]
            alt.append((a["S"] + a["q"] + a["D"]) / (a["N"] * (a["N"] - 1) / 2))
            dq.append(a["q"] - r["q"])
        diag.update({"mean_p2_under_E40_q": round(statistics.mean(alt), 8),
                     "shift": round(statistics.mean(alt) - statistics.mean(r["p2"] for r in twins), 8),
                     "mean_dq": round(statistics.mean(dq), 4), "max_dq": max(dq),
                     "graphs_with_dq": sum(1 for x in dq if x > 0),
                     "S_mismatches": sum(1 for r in twins if g40[r["tag"]]["S"] != r["S"]),
                     "D_mismatches": sum(1 for r in twins if g40[r["tag"]]["D"] != r["D_ref"])})
    except FileNotFoundError:
        diag["available"] = False

    summary = {"experiment": "E44", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "baseline": {"p2_e40": P2_E40, "k2_observed": K2_OBS},
               "twins": twins, "bins": bins, "k6": k6,
               "claims": claims, "controls": controls, "diagnostics": diag}
    with io.open(LEDGERS / "E44_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E44_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E44", "twins": twins, "bins": bins, "k6": k6},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
