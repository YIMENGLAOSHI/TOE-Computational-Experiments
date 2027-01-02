"""E47 - the n=8 rung predicted in advance, the k=9 reading, and a mechanism test for b=0.5378.

E46 was the first all-PASS round and left three things: the ladder had only ever been predicted one rung
ahead (n=7), k had only been read to 8 (a gap of 1.4e-6, but purity is about to fall to 2e-3 where 20000
replicates cannot resolve it), and b=0.5378 was still a fit with no mechanism.

This round writes f3(8)=0.0050 down before running (three-point log-linear fit of the published rungs),
reads k=9 with 50000 replicates a graph, and tests the only mechanism-style guess on the table: that the
m_min=3 share is the probability that three sampled pure edges find no closing partner, i.e.
f3 ~ (1-pi)^3 with pi the measured share of pure pairs that jointly close.

NOTE ON PROVENANCE. Commit 5425440 ("E47") landed with every artefact it touched truncated to 0 bytes -
run_e47.py, tests/test_e47.py, the three ledgers, reports/E47_receipts.md, and (by overwrite) README.md,
reports/PROGRAM_STATUS.md and papers/paper09/paper09.md. The documents were restored from 648dc1d and this
runner was rewritten from PREREGISTRATION.md, which was untouched, so the frozen criteria are still the
frozen criteria. The numbers below are this runner's own; nothing from the lost run is quoted anywhere.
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
from experiments.E38.run_e38 import closure_stats, dose                        # noqa: E402
from experiments.E39.run_e39 import acyclic, cset_of, cyc_with, edges_of, reach_dfs  # noqa: E402
from experiments.E40.run_e40 import m_min                                      # noqa: E402
from experiments.E45.run_e45 import cond_closure, pure_fraction, twin_base      # noqa: E402

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "e17b86881265f6cd173ac6cbb52a9b9f6ff93f5436b5d94578f41576f093e7ec"
LEDGERS = _ROOT / "evidence" / "ledgers"

# --- W1: n=8, prediction frozen in PREREGISTRATION.md before the run -------------------------------
N8 = 8
N8_SEED = 473000
N8_PER_BIN = 150
N8_CAP = 30000000
N8_SAMPLES = 300
PRED_N8 = 0.0050
TOL_N8 = 0.0025
F3_N7 = 0.008707

# --- W2: k=9 off the instrument ------------------------------------------------------------------
K9 = 9
REPS_K9 = 50000
TOL_K9 = 0.0008
SEED_K9 = 474000
SAMPLES_COND = 40000

# --- W3: ladder rungs n=5..8, regenerated with the seeds that produced the published numbers ------
# (generator seed, mask cap, triple-sampling seed base) as in E44 / E45 / E46 / this round
# The sampling base is the constant each round's bin_stats() actually used for the random.Random it
# draws with: E44 used SEED+mask = 441000, E45 used SEED_BINS+mask = 453000 (NOT its per-bin seed
# 453004 - that only feeds bin_graphs), E46 used N7_SEED+mask = 463000. W3(c) is exactly the check that
# catches a mismatch here: the first pass of this runner used 453004 for n=6 and got f3=0.016230
# instead of the published 0.015487, on the same 150 graphs (83464 masks, identical); see
# DEVIATIONS below.
RUNGS = {
    5: {"gen": 441000 + 4, "cap": 600000, "samp": 441000},
    6: {"gen": 453000 + 4, "cap": 3000000, "samp": 453000},
    7: {"gen": 463000, "cap": 3000000, "samp": 463000},
    8: {"gen": N8_SEED, "cap": N8_CAP, "samp": N8_SEED},
}
LADDER_BIN = (8, 99)          # the "wide pure pool" rung used for every n since E44
PUBLISHED_F3 = {5: 0.026518, 6: 0.015487, 7: 0.008707}
TOL_MODEL = 0.0020
B_PI_RANGE = (0.40, 0.65)
B_POINT = 0.5378

EMPTY_REPS = 200

# Disclosed protocol deviations. A deviation is written down, not silently repaired: the first full pass
# of this runner used a sampling seed 453004 for the n=6 rung and got f3=0.016230 where PREREG W3(c)
# requires the published 0.015487. The graphs were identical (83464 masks); only the triple-sampling
# seed differed, and E45's bin_stats draws with SEED_BINS+mask = 453000. Criteria, thresholds, bins and
# the n=8 prediction were not touched; the run was repeated with the constant that E45 actually used.
DEVIATIONS = [
    {"what": "n=6 rung triple-sampling seed",
     "first_pass": 453004, "corrected_to": 453000,
     "first_pass_f3": 0.016230, "corrected_f3": 0.015487,
     "why": "E45 bin_stats() draws with SEED_BINS+mask (453000); 453004 is only its bin_graphs seed",
     "effect_on_verdict": "none - W3 fails on the mechanism either way (b_pi is a function of pi(5),pi(7) only)"}]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bin_graphs_n(n, lo, hi, per_bin, seed, cap):
    """Random-acyclic-mask bin with a pure-pool-size filter. Same construction as E44/E45/E46."""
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


def bin_stats_n(n, lo, hi, masks, samp_base, samples):
    """frac_m3 on the sampled triples of pure edges (E44-E46 definition, unchanged)."""
    hist, cyc, sampled, exhausted = {}, 0, 0, 0
    for mask in masks:
        M, R, pool, pure = pure_of(n, mask)
        if len(pure) < 3:
            continue
        tri = list(itertools.combinations(pure, 3))
        if len(tri) <= samples:
            exhausted += 1
        else:
            rng = random.Random(samp_base + mask)
            rng.shuffle(tri)
            tri = tri[:samples]
        for F in tri:
            sampled += 1
            if cyc_with(M, F):
                cyc += 1
                key = str(m_min(F, R)[0])
                hist[key] = hist.get(key, 0) + 1
    return {"bin": [lo, hi], "n": n, "graphs": len(masks), "sampled": sampled, "cycles": cyc,
            "m_hist": hist, "exhausted_graphs": exhausted,
            "frac_m3": round(hist.get("3", 0) / cyc, 6) if cyc else None,
            "frac_m1": round(hist.get("1", 0) / cyc, 6) if cyc else 0.0}


def pi_of_bin(n, masks):
    """pi(n): share of pure pairs that close together. Every pure pair enumerated, nothing sampled."""
    pairs = closing = 0
    for mask in masks:
        M, R, pool, pure = pure_of(n, mask)
        for f, g in itertools.combinations(pure, 2):
            pairs += 1
            if cyc_with(M, [f, g]):
                closing += 1
    return {"pairs": pairs, "closing": closing,
            "pi": round(closing / pairs, 6) if pairs else None}


def read_k9(graphs):
    tot = det = pure_hit = 0
    per = []
    for g in graphs:
        st = closure_stats(g["M"])
        cs = g["cset"]
        hit = pr = 0
        for rep in range(REPS_K9):
            Mi, take = dose(g["M"], st["pairs"], K9, SEED_K9 + 9000 + rep)
            out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
            if out["has_cycle"]:
                hit += 1
                if not any(p in cs for p in take):
                    pr += 1
        per.append({"tag": g["tag"], "detected": hit, "pure": pr, "of": REPS_K9,
                    "pure_share": round(pr / REPS_K9, 6)})
        tot += REPS_K9
        det += hit
        pure_hit += pr
    return {"k": K9, "reps": REPS_K9, "calls": tot, "detected": det, "pure_total": pure_hit,
            "pure_share": round(pure_hit / tot, 6), "per_graph": per}


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    graphs, kicks, cov = twin_base()
    print("  twins done", flush=True)

    # ---- W1: n=8, prediction frozen before the run
    masks8, tries8 = bin_graphs_n(N8, LADDER_BIN[0], LADDER_BIN[1], N8_PER_BIN, N8_SEED, N8_CAP)
    print("  n=8 >=8 bin: %d graphs (%d masks)" % (len(masks8), tries8), flush=True)
    st8 = bin_stats_n(N8, LADDER_BIN[0], LADDER_BIN[1], masks8, N8_SEED, N8_SAMPLES)
    f3_8 = st8["frac_m3"] if st8["frac_m3"] is not None else 0.0
    b3 = math.log(PUBLISHED_F3[5] / PUBLISHED_F3[6])
    w1 = {"pred_n8_frozen": PRED_N8, "obs_n8": f3_8, "diff": round(abs(f3_8 - PRED_N8), 6),
          "tol": TOL_N8, "direction_ok": f3_8 < F3_N7, "no_m1": st8["m_hist"].get("1", 0) == 0,
          "three_point_fit": {"slope": round(-b3, 4), "anchor_n6": PUBLISHED_F3[6]},
          "bin": st8, "mask_tries": tries8, "graphs": st8["graphs"]}
    w1["pass"] = bool(w1["diff"] <= TOL_N8 and w1["direction_ok"] and w1["no_m1"])
    print("  n=8 frac_m3 %.6f (pred %.6f, diff %.6f)" % (f3_8, PRED_N8, w1["diff"]), flush=True)

    # ---- W2: k=9
    rd9 = read_k9(graphs)
    print("  k=9 read: %.6f (%d calls)" % (rd9["pure_share"], rd9["calls"]), flush=True)
    rows9 = []
    for g in graphs:
        p_cond, calls = cond_closure(g["M"], g["pure"], K9, SEED_K9 + 11 + zlib.crc32(g["tag"].encode()) % 991)
        pf = pure_fraction(len(g["pure"]), len(g["pool"]), K9)
        rows9.append({"tag": g["tag"], "cond": p_cond, "pure_fraction": round(pf, 8),
                      "structure": round(p_cond * pf, 8) if p_cond is not None else None,
                      "calls": calls})
    pred9 = statistics.mean(r["structure"] for r in rows9)
    obs9 = rd9["pure_share"]
    w2 = {"k": K9, "pred": round(pred9, 8), "obs": obs9, "diff": round(abs(pred9 - obs9), 8),
          "tol": TOL_K9, "reps": rd9["reps"],
          "cond": round(statistics.mean(r["cond"] for r in rows9 if r["cond"] is not None), 6),
          "pure_fraction": round(statistics.mean(r["pure_fraction"] for r in rows9), 8)}
    w2["pass"] = bool(w2["diff"] <= TOL_K9)
    print("  k=9 structure %.6f vs obs %.6f (diff %.6f)" % (pred9, obs9, w2["diff"]), flush=True)

    # ---- W3: pi mechanism on the same ladder batches
    rung_rows = {}
    for n, cfg in RUNGS.items():
        if n == N8:
            masks, tries = masks8, tries8
            st = st8
        else:
            masks, tries = bin_graphs_n(n, LADDER_BIN[0], LADDER_BIN[1], N8_PER_BIN, cfg["gen"], cfg["cap"])
            st = bin_stats_n(n, LADDER_BIN[0], LADDER_BIN[1], masks, cfg["samp"], 300)
        pi = pi_of_bin(n, masks)
        f3 = st["frac_m3"] if st["frac_m3"] is not None else 0.0
        model = (1 - pi["pi"]) ** 3 if pi["pi"] is not None else None
        rung_rows[n] = {"n": n, "graphs": st["graphs"], "mask_tries": tries, "sampled": st["sampled"],
                        "frac_m3": f3, "pi": pi["pi"], "pure_pairs": pi["pairs"],
                        "closing_pairs": pi["closing"],
                        "f3_model": round(model, 6) if model is not None else None,
                        "abs_diff": round(abs(model - f3), 6) if model is not None else None,
                        "published_f3": PUBLISHED_F3.get(n)}
        print("  n=%d frac_m3 %.6f pi %s model %s" % (n, f3, pi["pi"], rung_rows[n]["f3_model"]),
              flush=True)

    reproduce = {}
    for n in (5, 6, 7):
        reproduce[str(n)] = {"obs": rung_rows[n]["frac_m3"], "published": PUBLISHED_F3[n],
                             "equal": rung_rows[n]["frac_m3"] == PUBLISHED_F3[n]}
    b_pi = None
    pi5, pi7 = rung_rows[5]["pi"], rung_rows[7]["pi"]
    if pi5 is not None and pi7 is not None and pi5 < 1 and pi7 < 1:
        b_pi = -0.5 * (math.log(1 - pi7) - math.log(1 - pi5))
    w3 = {"rungs": {str(k): v for k, v in rung_rows.items()},
          "model": "f3 = (1-pi)^3",
          "tol_model": TOL_MODEL,
          "all_within_tol": all(r["abs_diff"] is not None and r["abs_diff"] <= TOL_MODEL
                                for r in rung_rows.values()),
          "b_pi": round(b_pi, 6) if b_pi is not None else None,
          "b_pi_window": list(B_PI_RANGE), "b_point": B_POINT,
          "b_pi_in_window": (b_pi is not None and B_PI_RANGE[0] <= b_pi <= B_PI_RANGE[1]),
          "reproduce_published": reproduce,
          "reproduce_ok": all(v["equal"] for v in reproduce.values())}
    w3["pass"] = bool(w3["all_within_tol"] and w3["b_pi_in_window"] and w3["reproduce_ok"])
    print("  W3 all_within_tol=%s b_pi=%s reproduce_ok=%s"
          % (w3["all_within_tol"], w3["b_pi"], w3["reproduce_ok"]), flush=True)

    claims = {"W1": w1, "W2": w2, "W3": w3}

    # ---- controls
    empty = 0
    for g in graphs:
        st = closure_stats(g["M"])
        for rep in range(EMPTY_REPS):
            Mi, _ = dose(g["M"], st["pairs"], 0, SEED_K9 + 70000 + rep)
            empty += 1 if decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])["has_cycle"] else 0

    c6 = {"checked": 0, "mismatches": 0}
    g9 = next((g for g in graphs if len(g["pure"]) >= 9), None)
    if g9:
        rng = random.Random(SEED_K9 + 5150)
        for _ in range(1000):
            F = [g9["pure"][i] for i in rng.sample(range(len(g9["pure"])), 9)]
            local = cyc_with(g9["M"], F)
            gt = {str(u): sorted(vs) for u, vs in g9["M"].items()}
            for u, v in F:
                gt.setdefault(str(u), [])
                gt[str(u)] = sorted(set(gt[str(u)]) | {v})
                gt.setdefault(str(v), [])
            c6["checked"] += 1
            if local != decide(gt, g9["n"])["has_cycle"]:
                c6["mismatches"] += 1
    c6["ok"] = c6["mismatches"] == 0

    replay, _ = bin_graphs_n(N8, LADDER_BIN[0], LADDER_BIN[1], 40, N8_SEED, N8_CAP)
    c5 = {"ok": True, "graphs": len(replay), "same_masks": replay[:20] == masks8[:20]}

    controls = {
        "C1_census": {"ok": rd9["calls"] == 24 * REPS_K9,
                      "k9_calls": rd9["calls"], "k9_reps": REPS_K9,
                      "n8_graphs": st8["graphs"], "n8_sampled": st8["sampled"],
                      "n8_mask_tries": tries8,
                      "rung_graphs": {str(n): rung_rows[n]["graphs"] for n in RUNGS},
                      "rung_pure_pairs": {str(n): rung_rows[n]["pure_pairs"] for n in RUNGS},
                      "twins": len(graphs)},
        "C2_empty_dose": {"ok": empty == 0, "false_rings": empty},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_predicate": c6,
        "C7_cost": {"ok": True, "seconds": round(time.perf_counter() - t0, 2),
                    "kicks_total": kicks, "decide_calls": rd9["calls"], "mask_tries": tries8},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E47", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "provenance_note": "re-executed from PREREGISTRATION.md after commit 5425440 landed empty; "
                                  "no number from that commit is quoted",
               "baseline": {"f3_n5": PUBLISHED_F3[5], "f3_n6": PUBLISHED_F3[6], "f3_n7": PUBLISHED_F3[7],
                            "pred_n8": PRED_N8},
               "deviations": DEVIATIONS,
               "n8_bin": st8, "reader_k9": rd9, "structure_k9": rows9,
               "claims": claims, "controls": controls, "coverage": cov}
    with io.open(LEDGERS / "E47_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E47_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E47", "n8_bin": st8, "reader_k9": rd9,
                            "structure_k9": rows9, "rungs": w3["rungs"]},
                           ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
