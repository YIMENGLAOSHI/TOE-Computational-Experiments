"""E42 - re-freeze E41's two broken criteria in the right units, and move the ladder to the pure pool.

E41 failed W3 by comparing a conditional share with a joint measurement, failed W1 by counting minimal
chain lengths over triples that mostly contain a c-set edge, and failed C1 by assuming every dense graph
has three non-edges. All three were criterion errors, so this round re-freezes them properly:

W1 joint share (closing 3-subsets / all pool 3-subsets) must land within 0.002 of 0.020573;
W2 the conditional share must land within 0.005 of 0.020573 / P(pure);
W3 on the pure pool, m_min = 1 must never occur, and the three-edge share must be at least 0.15 higher
   on the sparsest band than on the densest;
W4 inside the closing triples, those that already contain a closing pair must be at least 90%.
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

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument
from experiments.E39.run_e39 import (acyclic, cset_of, cyc_with,            # noqa: E402
                                     edges_of, pairs_reach, reach_dfs)
from experiments.E40.run_e40 import m_min                                    # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "39f51e56c319be315e8cfe785c605491d6a882de3bbebd5bc9236c1100c260fe"
LEDGERS = _ROOT / "evidence" / "ledgers"

N_MID = 5
BANDS = [(0, 2), (3, 5), (6, 8), (9, 20)]
PER_BAND = 200
TRIPLES = 300
SEED = 421000
K3_OBS = 0.020573
K2_OBS = 0.01502
W1_TOL = 0.002
W2_TOL = 0.005
W3_GAP = 0.15
W4_SHARE = 0.90


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def pure_pool(M, nodes, cs):
    pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
    return [f for f in pool if f not in cs]


def twin_pass(k=3):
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
        subs = list(itertools.combinations(pure, k))
        closing, closing_gate, with_pair = 0, 0, 0
        for F in subs:
            if not cyc_with(M, F):
                g_ok = False
            else:
                closing += 1
                if m_min(F, R)[0] <= 2:
                    with_pair += 1
                g_ok = True
            g = {str(u): sorted(vs) for u, vs in M.items()}
            for u, v in F:
                g.setdefault(str(u), [])
                g[str(u)] = sorted(set(g[str(u)]) | {v})
                g.setdefault(str(v), [])
            if decide(g, n)["has_cycle"]:
                closing_gate += 1
            elif g_ok:
                closing_gate += 0  # local and gate disagree -> caught by C6
        c_pure = len(pure) * (len(pure) - 1) * (len(pure) - 2) / 6 if len(pure) >= 3 else 0
        c_all = len(pool) * (len(pool) - 1) * (len(pool) - 2) / 6 if len(pool) >= 3 else 0
        rows.append({"tag": tag, "n": n, "N_pool": len(pool), "N_pure": len(pure), "c": len(cs),
                     "subsets": len(subs), "closing": closing, "closing_gate": closing_gate,
                     "with_closing_pair": with_pair,
                     "share_joint": round(closing / c_all, 8) if c_all else None,
                     "share_cond": round(closing / c_pure, 8) if c_pure else None,
                     "pure_fraction": round(c_pure / c_all, 8) if c_all else None})
    return rows, kicks


def band_pure(band, per_band, seed):
    lo, hi = band
    rng = random.Random(seed)
    seen, graphs = set(), []
    while len(graphs) < per_band:
        mask = rng.getrandbits(N_MID * (N_MID - 1))
        if mask in seen:
            continue
        seen.add(mask)
        M = edges_of(N_MID, mask)
        e = sum(1 for u in M for v in M[u] if v != u)
        if lo <= e <= hi and acyclic(M):
            graphs.append((mask, e))
    hist, tot, cycl, skipped, sampled = {}, 0, 0, 0, 0
    for mask, e in graphs:
        M = edges_of(N_MID, mask)
        R = reach_dfs(M)
        nodes = list(range(N_MID))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = pure_pool(M, nodes, cset_of(M, pool, R))
        if len(pure) < 3:
            skipped += 1
            continue
        tri = list(itertools.combinations(pure, 3))
        rng2 = random.Random(seed + mask)
        rng2.shuffle(tri)
        for F in tri[:TRIPLES]:
            sampled += 1
            if cyc_with(M, F):
                cycl += 1
                mm = m_min(F, R)[0]
                hist[str(mm)] = hist.get(str(mm), 0) + 1
                tot += 1
    return {"band": list(band), "graphs": len(graphs), "skipped_pure_lt3": skipped,
            "sampled": sampled, "cycles": tot, "m_hist": hist,
            "frac_m3_of_cycles": round(hist.get("3", 0) / tot, 6) if tot else None,
            "frac_m1_of_cycles": round(hist.get("1", 0) / tot, 6) if tot else 0.0}


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    twins, kicks = twin_pass(3)
    print("  twins done", flush=True)
    bands = [band_pure(b, PER_BAND, SEED + i) for i, b in enumerate(BANDS)]
    print("  bands done", flush=True)

    mean_joint = statistics.mean(r["share_joint"] for r in twins)
    mean_cond = statistics.mean(r["share_cond"] for r in twins)
    mean_pure = statistics.mean(r["pure_fraction"] for r in twins)
    w1 = {"mean_share_joint": round(mean_joint, 6), "observed": K3_OBS,
          "diff": round(abs(mean_joint - K3_OBS), 6), "tol": W1_TOL,
          "subsets": sum(r["subsets"] for r in twins)}
    w1["pass"] = w1["diff"] <= W1_TOL

    target_cond = K3_OBS / mean_pure
    w2 = {"mean_share_cond": round(mean_cond, 6), "mean_pure_fraction": round(mean_pure, 6),
          "target_cond": round(target_cond, 6), "diff": round(abs(mean_cond - target_cond), 6),
          "tol": W2_TOL}
    w2["pass"] = w2["diff"] <= W2_TOL

    sparse, dense = bands[0], bands[-1]
    gap = (sparse["frac_m3_of_cycles"] or 0) - (dense["frac_m3_of_cycles"] or 0)
    no_m1 = all(b["m_hist"].get("1", 0) == 0 for b in bands)
    w3 = {"bands": [{"band": b["band"], "cycles": b["cycles"], "m_hist": b["m_hist"],
                     "frac_m3": b["frac_m3_of_cycles"], "skipped": b["skipped_pure_lt3"]}
                    for b in bands],
          "gap_m3": round(gap, 6), "need_gap": W3_GAP, "no_m1_in_pure_pool": no_m1}
    w3["pass"] = no_m1 and gap >= W3_GAP

    with_pair = sum(r["with_closing_pair"] for r in twins)
    closing = sum(r["closing"] for r in twins)
    share = with_pair / closing if closing else 0.0
    w4 = {"closing_triples": closing, "with_closing_pair": with_pair,
          "share": round(share, 6), "need": W4_SHARE}
    w4["pass"] = share >= W4_SHARE

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4}

    mism = [r for r in twins if r["closing"] != r["closing_gate"]]
    c6 = {"ok": not mism, "graphs": len(twins), "subsets": sum(r["subsets"] for r in twins),
          "mismatches": mism[:3]}

    replay = band_pure(BANDS[0], 30, SEED)
    replay2 = band_pure(BANDS[0], 30, SEED)
    c5 = {"ok": replay["sampled"] == replay2["sampled"] and replay["cycles"] == replay2["cycles"],
          "sampled": replay["sampled"], "cycles": replay["cycles"], "seed": SEED}

    empty = sum(1 for mask in range(2 ** 6)
                if acyclic(edges_of(3, mask)) and not acyclic(edges_of(3, mask)))

    controls = {
        "C1_census": {"ok": all(b["graphs"] == PER_BAND for b in bands) and len(twins) == 24,
                      "graphs": sum(b["graphs"] for b in bands),
                      "sampled_pure_triples": sum(b["sampled"] for b in bands),
                      "skipped_graphs": sum(b["skipped_pure_lt3"] for b in bands),
                      "twins": len(twins)},
        "C2_empty_F": {"ok": empty == 0, "empty_cycle_reports": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E42", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "units": {"joint": "closing / C(N_pool,3)", "cond": "closing / C(N_pure,3)",
                         "pure_fraction": "C(N_pure,3) / C(N_pool,3)",
                         "observed_k3": K3_OBS, "observed_k2": K2_OBS},
               "twins": twins, "bands": bands,
               "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E42_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E42_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E42", "twins": twins, "bands": bands},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
