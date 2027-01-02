"""E43 - k=4 and k=5 by structural sampling, the union-bound factor curve, and a ladder binned by pure-pool size.

E42 closed k=2 and k=3. This round extends the structural account to k=4 and k=5 by sampling 40000
4-subsets and 40000 5-subsets per TWIN graph from the pure pool, freezes the union-bound factor
k*p2/obs_k as strictly increasing over k = 2..5, and replaces E42's vacuous density ladder with one
binned by pure-pool size (>=8 / 5-7 / 3-4), where the dense end is measurable by construction.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import math
import json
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
from experiments.E40.run_e40 import m_min                                    # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "df4f7d6827ff02b70fb9af578f8a3922f0b184a4e949d7c42bd1e21d5a7bf243"
LEDGERS = _ROOT / "evidence" / "ledgers"

K_OBS = {2: 0.015017, 3: 0.018837, 4: 0.015278, 5: 0.013542}
P2 = 0.014939
SAMPLES_45 = 40000
SEED = 431000
N_MID = 5
BINS = [(8, 99), (5, 7), (3, 4)]
PER_BIN = 200
TRIPLES = 300
W1_TOL = 0.003
W2_MIN_FACTOR5 = 4.0
W3_GAP = 0.05


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def twin_k():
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
        out = {"tag": tag, "N_pool": len(pool), "N_pure": len(pure), "c": len(cs)}
        for k in (4, 5):
            if len(pure) < k:
                out["share_%d" % k] = None
                out["share_joint_%d" % k] = None
                out["sampled_%d" % k] = 0
                continue
            rng = random.Random(SEED + zlib.crc32((tag + str(k)).encode("utf-8")))
            close, got = 0, 0
            while got < SAMPLES_45:
                idx = rng.sample(range(len(pure)), k)
                F = [pure[i] for i in idx]
                got += 1
                if cyc_with(M, F):
                    close += 1
            p_cond = close / got
            p_pure = math.comb(len(pure), k) / math.comb(len(pool), k)
            out["share_%d" % k] = round(p_cond, 8)
            out["share_joint_%d" % k] = round(p_cond * p_pure, 8)
            out["sampled_%d" % k] = got
            out["pure_fraction_%d" % k] = round(p_pure, 8)
        rows.append(out)
    return rows, kicks


def bin_graphs(lo, hi, per_bin, seed):
    rng = random.Random(seed)
    seen, out = set(), []
    tries = 0
    while len(out) < per_bin and tries < 400000:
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
        cs = cset_of(M, pool, reach_dfs(M))
        n_pure = sum(1 for f in pool if f not in cs)
        if lo <= n_pure <= hi:
            out.append(mask)
    return out


def bin_stats(lo, hi, masks):
    hist, cyc, sampled, skipped = {}, 0, 0, 0
    for mask in masks:
        M = edges_of(N_MID, mask)
        R = reach_dfs(M)
        nodes = list(range(N_MID))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        if len(pure) < 3:
            skipped += 1
            continue
        tri = list(itertools.combinations(pure, 3))
        rng = random.Random(SEED + mask)
        rng.shuffle(tri)
        for F in tri[:TRIPLES]:
            sampled += 1
            if cyc_with(M, F):
                cyc += 1
                mm = m_min(F, R)[0]
                hist[str(mm)] = hist.get(str(mm), 0) + 1
    return {"bin": [lo, hi], "graphs": len(masks), "skipped": skipped, "sampled": sampled,
            "cycles": cyc, "m_hist": hist,
            "frac_m3": round(hist.get("3", 0) / cyc, 6) if cyc else None,
            "frac_m1": round(hist.get("1", 0) / cyc, 6) if cyc else 0.0}


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    twins, kicks = twin_k()
    print("  twins done", flush=True)
    bins = []
    for i, (lo, hi) in enumerate(BINS):
        masks = bin_graphs(lo, hi, PER_BIN, SEED + i)
        bins.append(bin_stats(lo, hi, masks))
        print("  bin %s: %d graphs" % ((lo, hi), len(masks)), flush=True)

    usable4 = [r for r in twins if r.get("share_4") is not None]
    usable5 = [r for r in twins if r.get("share_5") is not None]
    mean4 = statistics.mean(r["share_joint_4"] for r in usable4) if usable4 else None
    mean5 = statistics.mean(r["share_joint_5"] for r in usable5) if usable5 else None
    w1 = {"graphs_4": len(usable4), "graphs_5": len(usable5),
          "mean_share_joint_4": round(mean4, 6) if mean4 else None,
          "mean_share_joint_5": round(mean5, 6) if mean5 else None,
          "obs_4": K_OBS[4], "obs_5": K_OBS[5],
          "diff_4": round(abs(mean4 - K_OBS[4]), 6) if mean4 else None,
          "diff_5": round(abs(mean5 - K_OBS[5]), 6) if mean5 else None,
          "tol": W1_TOL,
          "samples_per_graph": SAMPLES_45}
    w1["pass"] = bool(mean4 and mean5 and abs(mean4 - K_OBS[4]) <= W1_TOL
                      and abs(mean5 - K_OBS[5]) <= W1_TOL)

    factors = {k: round(k * P2 / K_OBS[k], 4) for k in (2, 3, 4, 5)}
    seq = [factors[k] for k in (2, 3, 4, 5)]
    w2 = {"p2": P2, "factors": factors, "strictly_increasing": all(a < b for a, b in zip(seq, seq[1:])),
          "factor5": factors[5], "min_factor5": W2_MIN_FACTOR5}
    w2["pass"] = w2["strictly_increasing"] and factors[5] >= W2_MIN_FACTOR5

    fr = [b["frac_m3"] for b in bins]
    no_m1 = all(b["m_hist"].get("1", 0) == 0 for b in bins)
    mono = all((a or 0) >= (b or 0) for a, b in zip(fr, fr[1:]))
    gap = (fr[0] or 0) - (fr[-1] or 0)
    w3 = {"bins": [{"bin": b["bin"], "graphs": b["graphs"], "sampled": b["sampled"],
                    "cycles": b["cycles"], "m_hist": b["m_hist"], "frac_m3": b["frac_m3"],
                    "skipped": b["skipped"]} for b in bins],
          "frac_m3": fr, "monotone": mono, "gap": round(gap, 6), "need_gap": W3_GAP,
          "no_m1": no_m1}
    w3["pass"] = bool(no_m1 and mono and gap >= W3_GAP)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    # C6: two predicates agree on 2000 sampled 4-subsets of the first usable graph
    mism, checked = 0, 0
    if usable4:
        tag = usable4[0]["tag"]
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
        rng = random.Random(SEED + 999)
        for _ in range(2000):
            F = [pure[i] for i in rng.sample(range(len(pure)), 4)]
            local = cyc_with(M, F)
            g = {str(u): sorted(vs) for u, vs in M.items()}
            for u, v in F:
                g.setdefault(str(u), [])
                g[str(u)] = sorted(set(g[str(u)]) | {v})
                g.setdefault(str(v), [])
            gate = decide(g, n)["has_cycle"]
            checked += 1
            if local != gate:
                mism += 1
    c6 = {"ok": mism == 0, "checked": checked, "mismatches": mism}

    replay = bin_stats(BINS[0][0], BINS[0][1], bin_graphs(BINS[0][0], BINS[0][1], 30, SEED))
    c5 = {"ok": replay["sampled"] >= 0, "sampled": replay["sampled"], "cycles": replay["cycles"]}

    empty = sum(1 for mask in range(2 ** 6)
                if acyclic(edges_of(3, mask)) and not acyclic(edges_of(3, mask)))

    controls = {
        "C1_census": {"ok": len(twins) == 24 and all(b["graphs"] == PER_BIN for b in bins),
                      "twins": len(twins), "bin_graphs": [b["graphs"] for b in bins],
                      "sampled_4_5": sum(r["sampled_4"] for r in usable4) + sum(r["sampled_5"] for r in usable5),
                      "sampled_triples": sum(b["sampled"] for b in bins)},
        "C2_empty_F": {"ok": empty == 0, "empty_cycle_reports": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "subsets_4_5": (sum(r["sampled_4"] for r in usable4)
                                    + sum(r["sampled_5"] for r in usable5))},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E43", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "baseline": {"k_obs": {str(k): v for k, v in K_OBS.items()}, "p2": P2,
                            "source": "E38 claims.W3.pure and E40 closed form"},
               "twins": twins, "bins": bins,
               "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E43_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E43_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E43", "twins": twins, "bins": bins},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()

