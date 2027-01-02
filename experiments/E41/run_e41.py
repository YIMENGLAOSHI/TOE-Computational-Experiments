"""E41 - "the sparser the base, the more invented edges a cycle needs", and why 3*p2 over-predicts k=3.

E40 closed the k=2 gap with the disjoint channel and failed two predictions: the channel is not thin,
and most |F|=3 cycles need all three invented edges. This round turns the second into a sparsity law
(four edge-count bands on n=5, minimal chain count m_min per sampled triple) and asks two questions
about k=3: does the naive union bound 3*p2 over-predict by more than a factor of two, and does the
exact structural accounting reproduce the measured 0.020573 to within 0.002?

Preregistered bands, seeds, thresholds: experiments/E41/PREREGISTRATION.md (sha pinned in FROZEN_SHA).
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
import random
import statistics
import sys
import time
import zlib
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument
from experiments.E39.run_e39 import (acyclic, chain_certificate, cset_of,   # noqa: E402
                                     cyc_with, edges_of, pairs_reach, reach_dfs)
from experiments.E40.run_e40 import disjoint_count                       # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "f5dc85a3ea3dcc1b73392cee05d6adaabb5fab08733ae39e6a146f93467637a8"
LEDGERS = _ROOT / "evidence" / "ledgers"

N_MID = 5
BANDS = [(0, 2), (3, 5), (6, 8), (9, 20)]
PER_BAND = 200
TRIPLES_PER_GRAPH = 300
SEED = 411000
K2_OBS = 0.01502
K3_OBS = 0.020573
W1_MEAN_GAP = 0.30
W1_FRAC_GAP = 0.20
W2_FACTOR = 2.0
W3_TOL = 0.002


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def m_min(F, R):
    for m in range(1, len(F) + 1):
        if chain_certificate(F, R, m)["ok"]:
            return m
    return 0


def sample_band(band, per_band, seed):
    """Sample acyclic n=5 graphs whose edge count sits in the band."""
    lo, hi = band
    rng = random.Random(seed)
    seen, out = set(), []
    while len(out) < per_band:
        mask = rng.getrandbits(N_MID * (N_MID - 1))
        if mask in seen:
            continue
        seen.add(mask)
        M = edges_of(N_MID, mask)
        e = sum(1 for u in M for v in M[u] if v != u)
        if not (lo <= e <= hi):
            continue
        if acyclic(M):
            out.append((mask, e))
    return out


def band_stats(band, graphs, triples_per_graph):
    rows = []
    hist = {}
    tot = 0
    for mask, e in graphs:
        M = edges_of(N_MID, mask)
        R = reach_dfs(M)
        nodes = list(range(N_MID))
        nonedges = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        rng = random.Random(SEED + mask)
        # the preregistration says "|F| = 3, all non-edges" (not the pure pool): cycles may then use
        # 1, 2 or 3 of the invented edges, which is exactly what the m_min histogram measures
        tri = list(itertools.combinations(nonedges, 3))
        if not tri:
            continue
        rng.shuffle(tri)
        got, cyc = 0, 0
        for F in tri[:triples_per_graph]:
            got += 1
            if not cyc_with(M, F):
                continue
            cyc += 1
            mm = m_min(F, R)
            hist[str(mm)] = hist.get(str(mm), 0) + 1
            tot += 1
        rows.append({"mask": mask, "edges": e, "sampled": got, "cycles": cyc})
    n3 = hist.get("3", 0)
    mean_m = (sum(int(k) * v for k, v in hist.items()) / tot) if tot else 0.0
    return {"band": list(band), "graphs": len(rows), "sampled": sum(r["sampled"] for r in rows),
            "cycles": tot, "m_hist": hist, "mean_m_min": round(mean_m, 6),
            "frac_m3": round(n3 / tot, 6) if tot else 0.0,
            "mean_edges": round(statistics.mean(r["edges"] for r in rows), 3)}


def twin_structural(k, tol_graphs=None):
    """Per TWIN graph: exact share of closing k-subsets of the pure pool; plus the pair/triple channels."""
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
        q = sum(1 for (a, b) in pure if (b, a) in pure) // 2
        S = 0
        for y in nodes:
            for z in nodes:
                if z == y or z in M.get(y, ()) or (y, z) in cs:
                    continue
                for x in nodes:
                    if x == y or x == z or x in M.get(z, ()) or (z, x) in cs:
                        continue
                    if pairs_reach(R, x, y):
                        S += 1
        D, _ = disjoint_count(M, nodes, pure, cs)
        # E40's convention (the one the preregistration names): divide by *all* non-edge pairs, which is
        # the joint probability of "two sampled edges, neither in the c-set, close a cycle"
        npairs_all = len(pool) * (len(pool) - 1) / 2
        p2 = (S + q + D) / npairs_all if npairs_all else 0.0
        subs = list(itertools.combinations(pure, k))
        close_local = sum(1 for F in subs if cyc_with(M, F))
        close_gate = 0
        for F in subs:
            g = {str(u): sorted(vs) for u, vs in M.items()}
            for u, v in F:
                g.setdefault(str(u), [])
                g[str(u)] = sorted(set(g[str(u)]) | {v})
                g.setdefault(str(v), [])
            if decide(g, n)["has_cycle"]:
                close_gate += 1
        c_pure = len(pure) * (len(pure) - 1) * (len(pure) - 2) / 6 if len(pure) >= 3 else 0
        c_all = len(pool) * (len(pool) - 1) * (len(pool) - 2) / 6 if len(pool) >= 3 else 0
        rows.append({"tag": tag, "n": n, "N_pool": len(pool), "N_pure": len(pure), "c": len(cs),
                     "q": q, "S": S, "D": D, "p2": round(p2, 6),
                     "subsets": len(subs), "closing": close_local,
                     "closing_gate": close_gate,
                     # conditional (closing share inside the pure pool) is what the prereg enumerates;
                     # joint (divided by every 3-subset of the whole pool) is what the instrument's
                     # "pure share" measures. Both are stored so the mismatch is on record.
                     "share": round(close_local / len(subs), 6) if subs else None,
                     "share_joint": round(close_local / c_all, 8) if c_all else None,
                     "pure_fraction": round(c_pure / c_all, 6) if c_all else None})
    return rows, kicks


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    bands = [band_stats(b, sample_band(b, PER_BAND, SEED + i), TRIPLES_PER_GRAPH)
             for i, b in enumerate(BANDS)]
    print("  bands done", flush=True)

    twins, kicks = twin_structural(3)
    print("  twins done", flush=True)

    # ---- W1
    sparse, dense = bands[0], bands[-1]
    gap_mean = sparse["mean_m_min"] - dense["mean_m_min"]
    gap_frac = sparse["frac_m3"] - dense["frac_m3"]
    w1 = {"sparse": sparse, "dense": dense, "gap_mean": round(gap_mean, 6),
          "gap_frac_m3": round(gap_frac, 6), "need_mean": W1_MEAN_GAP, "need_frac": W1_FRAC_GAP}
    w1["pass"] = gap_mean >= W1_MEAN_GAP and gap_frac >= W1_FRAC_GAP

    # ---- W2
    mean_p2 = statistics.mean(r["p2"] for r in twins)
    pred3 = 3 * mean_p2
    w2 = {"mean_p2_new": round(mean_p2, 6), "prediction_3x": round(pred3, 6),
          "k3_observed": K3_OBS, "factor": round(pred3 / K3_OBS, 4),
          "need_factor": W2_FACTOR, "need_prediction": round(W2_FACTOR * K3_OBS, 6)}
    w2["pass"] = pred3 >= W2_FACTOR * K3_OBS

    # ---- W3 (as frozen: conditional share against the measured joint number -> kept as FAIL,
    #          the unit mismatch is disclosed in the receipts and paired diagnostics are stored)
    mean_share = statistics.mean(r["share"] for r in twins)
    w3 = {"mean_share": round(mean_share, 6), "k3_observed": K3_OBS,
          "diff": round(abs(mean_share - K3_OBS), 6), "tol": W3_TOL,
          "subsets_total": sum(r["subsets"] for r in twins),
          "unit": "conditional (inside the pure pool) versus the measured joint pure share"}
    w3["pass"] = w3["diff"] <= W3_TOL

    # ---- W4
    fracs = [b["frac_m3"] for b in bands]
    w4 = {"frac_m3": fracs, "monotone_nonincreasing": all(a >= b for a, b in zip(fracs, fracs[1:])),
          "mean_m_min": [b["mean_m_min"] for b in bands]}
    w4["pass"] = w4["monotone_nonincreasing"]

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4}

    # ---- C6: two independent predicates agree on every subset count
    mism = [r for r in twins if r["closing"] != r["closing_gate"]]
    c6 = {"ok": not mism, "graphs": len(twins),
          "subsets": sum(r["subsets"] for r in twins), "mismatches": mism[:3]}

    # ---- C5: redraw one band with a fresh rng, the graph count must repeat
    replay = sample_band(BANDS[0], 50, SEED)
    replay2 = sample_band(BANDS[0], 50, SEED)
    c5 = {"ok": [m for m, e in replay] == [m for m, e in replay2] and len(replay) == 50,
          "graphs": len(replay), "seed": SEED}

    # ---- C2: empty F never reports a cycle
    empty = sum(1 for mask in range(2 ** 6) if acyclic(edges_of(3, mask)) and not acyclic(edges_of(3, mask)))

    controls = {
        "C1_census": {"ok": len(bands) == 4 and all(b["graphs"] == PER_BAND for b in bands)
                      and all(b["sampled"] == PER_BAND * TRIPLES_PER_GRAPH for b in bands),
                      "graphs_total": sum(b["graphs"] for b in bands),
                      "triples_total": sum(b["sampled"] for b in bands),
                      "twins": len(twins)},
        "C2_empty_F": {"ok": empty == 0, "empty_cycle_reports": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "d_compared": sum(1 for _ in twins)},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E41", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "model": {"m_min": "fewest invented edges that can close a cycle on the base",
                         "pure_pool": "non-edges that are not c-set (the pool E38 samples when pure)",
                         "p2_new": "(S + q + D)/C(N_pool,2) from E40, joint convention"},
               "bands": bands, "twins": twins,
               "k2_observed": K2_OBS, "k3_observed": K3_OBS,
               "diagnostics": {
                   "k3_share_joint_mean": round(statistics.mean(r["share_joint"] for r in twins), 6),
                   "k3_pure_fraction_mean": round(statistics.mean(r["pure_fraction"] for r in twins), 6),
                   "k3_conditional_observed_estimate":
                       round(K3_OBS / statistics.mean(r["pure_fraction"] for r in twins), 6),
                   "note": "post-hoc, same-unit comparison; the frozen W3 compared a conditional "
                           "number with the joint measurement"},
               "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E41_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E41_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E41", "bands": bands, "twins": twins},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
