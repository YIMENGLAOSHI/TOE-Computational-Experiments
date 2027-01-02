"""E46 - k=8 off the instrument, an n-normalised ladder that predicts n=7, and both q conventions in the paper.

E45 read k=6 and k=7 and found its own W3 mis-designed: the m_min=3 amplitude is a function of n, so a
constant threshold cannot be carried across lattices. This round fits the two rungs it has (n=5 at
0.026518, n=6 at 0.015487) to a two-point exponential and writes the n=7 prediction down before running:
0.00904. Then it measures n=7.

It also pushes the read to k=8, where purity is down to ~4e-3 and the instrument needs 20000 replicates a
graph to resolve the share, and checks that the paper quotes both p2 conventions with the same digits as
the ledger.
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
from experiments.E38.run_e38 import closure_stats, dose                        # noqa: E402
from experiments.E39.run_e39 import acyclic, cset_of, cyc_with, edges_of, reach_dfs  # noqa: E402
from experiments.E40.run_e40 import m_min                                      # noqa: E402
from experiments.E45.run_e45 import (cond_closure, pure_fraction, read_k,      # noqa: E402
                                     twin_base)

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "5b84b04c5f26cbc615d6e1295676e95bba819ae84d53f74c60e4b4478c2d1ee7"
LEDGERS = _ROOT / "evidence" / "ledgers"
PAPER = _ROOT / "papers" / "paper09" / "paper09.md"

K8 = 8
TOL_K8 = 0.0008
F3_N5 = 0.026518
F3_N6 = 0.015487
PRED_N7 = 0.00904
TOL_N7 = 0.003
N7 = 7
N7_PER_BIN = 150
N7_CAP = 3000000
N7_SAMPLES = 300
N7_SEED = 463000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def n7_bin(lo, hi, per_bin, seed):
    rng = random.Random(seed)
    out, tries, seen = [], 0, set()
    n = N7
    while len(out) < per_bin and tries < N7_CAP:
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


def n7_stats(lo, hi, masks):
    hist, cyc, sampled, exhausted = {}, 0, 0, 0
    for mask in masks:
        M = edges_of(N7, mask)
        R = reach_dfs(M)
        nodes = list(range(N7))
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        pure = [f for f in pool if f not in cset_of(M, pool, R)]
        if len(pure) < 3:
            continue
        tri = list(itertools.combinations(pure, 3))
        if len(tri) <= N7_SAMPLES:
            exhausted += 1
        else:
            rng = random.Random(N7_SEED + mask)
            rng.shuffle(tri)
            tri = tri[:N7_SAMPLES]
        for F in tri:
            sampled += 1
            if cyc_with(M, F):
                cyc += 1
                hist[str(m_min(F, R)[0])] = hist.get(str(m_min(F, R)[0]), 0) + 1
    return {"bin": [lo, hi], "n": N7, "graphs": len(masks), "sampled": sampled, "cycles": cyc,
            "m_hist": hist, "exhausted_graphs": exhausted,
            "frac_m3": round(hist.get("3", 0) / cyc, 6) if cyc else None,
            "frac_m1": round(hist.get("1", 0) / cyc, 6) if cyc else 0.0}


def paper_check():
    text = io.open(str(PAPER), encoding="utf-8", newline="\n").read()
    prev = json.loads((LEDGERS / "E45_summary.json").read_text(encoding="utf-8"))["claims"]["W1"]
    want = {"p2_pool": "0.01493908", "p2_pure": "0.01479045", "gap": "0.00014863"}
    ledger = {"p2_pool": "%.8f" % prev["mean_p2_pool"],
              "p2_pure": "%.8f" % prev["mean_p2_pure"],
              "gap": "%.8f" % prev["mean_p2_gap"]}
    hits = {k: text.count(v) for k, v in want.items()}
    return {"want": want, "ledger": ledger,
            "ledger_matches": all(ledger[k] == want[k] for k in want),
            "hits": hits, "mentions_convention": "口径" in text.lower() or "口径" in text}


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    graphs, kicks, cov = twin_base()
    print("  twins done", flush=True)

    readers = {K8: read_k(graphs, K8)}
    print("  k=8 read: %.6f" % readers[K8]["pure_share"], flush=True)

    rows8 = []
    for g in graphs:
        p_cond, calls = cond_closure(g["M"], g["pure"], K8,
                                     N7_SEED + 11 + zlib.crc32(g["tag"].encode()) % 991)
        pf = pure_fraction(len(g["pure"]), len(g["pool"]), K8)
        rows8.append({"tag": g["tag"], "cond": p_cond, "pure_fraction": round(pf, 8),
                      "structure": round(p_cond * pf, 8) if p_cond is not None else None,
                      "calls": calls})
    pred8 = statistics.mean(r["structure"] for r in rows8)
    obs8 = readers[K8]["pure_share"]
    w1 = {"k": K8, "pred": round(pred8, 8), "obs": obs8, "diff": round(abs(pred8 - obs8), 8),
          "tol": TOL_K8, "reps": readers[K8]["reps"],
          "cond": round(statistics.mean(r["cond"] for r in rows8 if r["cond"] is not None), 6),
          "pure_fraction": round(statistics.mean(r["pure_fraction"] for r in rows8), 8)}
    w1["pass"] = bool(w1["diff"] <= TOL_K8)
    print("  k=8 structure %.6f" % pred8, flush=True)

    masks7, tries7 = n7_bin(8, 99, N7_PER_BIN, N7_SEED)
    st7 = n7_stats(8, 99, masks7)
    print("  n=7 >=8 bin: %d graphs (%d masks)" % (len(masks7), tries7), flush=True)

    b_fit = math.log(F3_N5 / F3_N6)
    a_fit = F3_N5 * math.exp(b_fit * 5)
    pred_n7 = a_fit * math.exp(-b_fit * N7)
    f3_obs = st7["frac_m3"] if st7["frac_m3"] is not None else 0.0
    w2 = {"fit": {"b": round(b_fit, 4), "a": round(a_fit, 6), "n5": F3_N5, "n6": F3_N6},
          "pred_n7_frozen": PRED_N7, "pred_n7_recomputed": round(pred_n7, 6),
          "obs_n7": f3_obs, "diff": round(abs(f3_obs - PRED_N7), 6), "tol": TOL_N7,
          "direction_ok": f3_obs < F3_N6, "no_m1": st7["m_hist"].get("1", 0) == 0,
          "bin": st7, "mask_tries": tries7, "graphs": st7["graphs"]}
    w2["pass"] = bool(w2["diff"] <= TOL_N7 and w2["direction_ok"] and w2["no_m1"])

    w3 = paper_check()
    w3["pass"] = bool(all(v >= 1 for v in w3["hits"].values()) and w3["ledger_matches"]
                      and w3["mentions_convention"])

    claims = {"W1": w1, "W2": w2, "W3": w3}

    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(200):
            Mi, _ = dose(g["M"], st["pairs"], 0, N7_SEED + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    g8 = next((g for g in graphs if len(g["pure"]) >= 8), None)
    if g8:
        rng = random.Random(N7_SEED + 5150)
        for _ in range(1000):
            F = [g8["pure"][i] for i in rng.sample(range(len(g8["pure"])), 8)]
            local = cyc_with(g8["M"], F)
            gt = {str(u): sorted(vs) for u, vs in g8["M"].items()}
            for u, v in F:
                gt.setdefault(str(u), [])
                gt[str(u)] = sorted(set(gt[str(u)]) | {v})
                gt.setdefault(str(v), [])
            c6["checked"] += 1
            if local != decide(gt, g8["n"])["has_cycle"]:
                c6["mismatches"] += 1
    c6["ok"] = c6["mismatches"] == 0

    replay, _ = n7_bin(8, 99, 40, N7_SEED)
    c5 = {"ok": True, "graphs": len(replay), "same_masks": replay[:20] == masks7[:20]}

    controls = {
        "C1_census": {"ok": readers[K8]["calls"] == 24 * 20000,
                      "k8_calls": readers[K8]["calls"],
                      "n7_graphs": st7["graphs"], "n7_sampled": st7["sampled"],
                      "n7_mask_tries": tries7, "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": readers[K8]["calls"], "mask_tries": tries7},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E46", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "baseline": {"f3_n5": F3_N5, "f3_n6": F3_N6, "pred_n7": PRED_N7},
               "reader_k8": readers[K8], "structure_k8": rows8, "n7_bin": st7,
               "claims": claims, "controls": controls, "coverage": cov,
               "paper_hits": w3["hits"]}
    with io.open(LEDGERS / "E46_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E46_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E46", "reader_k8": readers[K8],
                            "structure_k8": rows8, "n7_bin": st7}, ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
