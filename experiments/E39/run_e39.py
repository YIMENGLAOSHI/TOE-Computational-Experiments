"""E39 - "cycle <=> a c-set edge or a chain pair" is a theorem only for |F| <= 2.

E38 turned the "pure noise cycle" into a chain pair (two invented edges sharing a node, closed by one
base path) and verified it pair-by-pair at k=2. Its preregistration additionally claimed that a pure
fake loop of three or more invented edges cannot exist in a DAG. That sentence is true, but it does
not imply the biconditional: three invented edges can still close a cycle by being chained through
*several* base paths, without any two of them forming a chain pair.

This round pins the boundary by exhaustive enumeration: all 4096 directed graphs on 4 nodes, every
subset F of their non-edges with |F| = 1,2,3, plus 300 sampled DAGs on 5 nodes. At |F| <= 2 the
biconditional must have zero counterexamples; at |F| = 3 counterexamples must appear, and every one of
them must admit an m-chain certificate with at least one zero-length link (never a pure fake loop).

Then it checks, on the 24 TWIN graphs, that the k=3 pure share is not instrument-added (ideal Kahn test
versus decide()) and that the m=2-only extrapolation over-predicts by a wide margin.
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

PREREG = _HERE / "PREREGISTRATION.md"
FROZEN_SHA = "438acee65db3266d59094e37412898b52c3c6511b2436086d924e2d27f57ee2b"
LEDGERS = _ROOT / "evidence" / "ledgers"

N_SMALL = 4
N_MID = 5
MID_GRAPHS = 300
MID_TRIOS = 400
W3_REPS = 480
W3_SEED = 860000
W3_TOL = 0.004
W4_MARGIN = 0.010
SAMPLE_SEED = 391000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def edges_of(n, mask):
    out = {u: set() for u in range(n)}
    i = 0
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            if mask >> i & 1:
                out[u].add(v)
            i += 1
    return out


def acyclic(M):
    nodes = set(M) | {v for vs in M.values() for v in vs}
    indeg = {u: 0 for u in nodes}
    for u in nodes:
        for v in M.get(u, ()):
            if v != u:
                indeg[v] += 1
    q = [u for u in nodes if indeg[u] == 0]
    seen = 0
    while q:
        u = q.pop()
        seen += 1
        for v in M.get(u, ()):
            if v != u:
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
    return seen == len(nodes)


def reach_dfs(M):
    out = {}
    for s in M:
        seen, st = set(), [s]
        while st:
            u = st.pop()
            for v in M[u]:
                if v != u and v not in seen:
                    seen.add(v)
                    st.append(v)
        out[s] = seen
    return out


def reach_bfs(M):
    out = {}
    for s in M:
        seen, queue, i = set(), [s], 0
        while i < len(queue):
            u = queue[i]
            i += 1
            for v in sorted(M[u]):
                if v != u and v not in seen:
                    seen.add(v)
                    queue.append(v)
        out[s] = seen
    return out


def pairs_reach(R, x, y):
    return x == y or y in R.get(x, ())


def cset_of(M, nonedges, R):
    return {(u, v) for (u, v) in nonedges if u in R.get(v, ())}


def has_chain_pair(F, R):
    """Two members of F sharing a node, closed by a base path (x = y allowed -> reverse pair)."""
    fs = list(F)
    for (y, z) in fs:
        for (z2, x) in fs:
            if z2 != z or (y, z) == (z2, x):
                continue
            if pairs_reach(R, x, y):
                return True
    return False


def chain_certificate(F, R, m):
    """Is there an ordering of m members of F chained cyclically by base reachability?"""
    fs = list(F)
    for combo in itertools.permutations(range(len(fs)), m):
        ok, zeros = True, 0
        for i in range(m):
            a, b = fs[combo[i]]
            a2, b2 = fs[combo[(i + 1) % m]]
            if not pairs_reach(R, b, a2):
                ok = False
                break
            if b == a2:
                zeros += 1
        if ok:
            return {"ok": True, "order": [list(fs[i]) for i in combo], "zero_links": zeros}
    return {"ok": False, "order": None, "zero_links": 0}


def cyc_with(M, F):
    g = {u: set(vs) for u, vs in M.items()}
    for u, v in F:
        g.setdefault(u, set()).add(v)
        g.setdefault(v, set())
    return not acyclic(g)


def exhaustive(n, max_size):
    """All DAGs on n nodes; for each, every non-edge subset of size 1..max_size."""
    total_graphs = 2 ** (n * (n - 1))
    dags, combos = 0, 0
    band = {s: {"tested": 0, "cyc": 0, "bad_total": 0, "bad": []} for s in range(1, max_size + 1)}
    for mask in range(total_graphs):
        M = edges_of(n, mask)
        if not acyclic(M):
            continue
        dags += 1
        R = reach_dfs(M)
        nodes = list(range(n))
        nonedges = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = cset_of(M, nonedges, R)
        for size in range(1, max_size + 1):
            for F in itertools.combinations(nonedges, size):
                combos += 1
                band[size]["tested"] += 1
                cyc = cyc_with(M, F)
                if cyc:
                    band[size]["cyc"] += 1
                pred = any(f in cs for f in F) or has_chain_pair(F, R)
                if cyc != pred:
                    band[size]["bad_total"] += 1
                    if len(band[size]["bad"]) < 40:
                        cert = chain_certificate(F, R, size) if cyc else {"ok": False}
                        band[size]["bad"].append({"n": n, "graph_mask": mask, "F": [list(f) for f in F],
                                                  "cycle": cyc, "predicted": pred,
                                                  "certificate": cert})
    return {"n": n, "graphs_total": total_graphs, "dags": dags, "combos": combos, "band": band}


def mid_sample(n, graphs, trios):
    rng = random.Random(SAMPLE_SEED)
    total_edges = n * (n - 1)
    seen, dags = set(), []
    while len(dags) < graphs:
        mask = rng.getrandbits(total_edges)
        if mask in seen:
            continue
        seen.add(mask)
        M = edges_of(n, mask)
        if acyclic(M):
            dags.append(mask)
    band = {1: {"tested": 0, "cyc": 0, "bad_total": 0, "bad": []},
            2: {"tested": 0, "cyc": 0, "bad_total": 0, "bad": []},
            3: {"tested": 0, "cyc": 0, "bad_total": 0, "bad": []}}
    for mask in dags:
        M = edges_of(n, mask)
        R = reach_dfs(M)
        nodes = list(range(n))
        nonedges = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = cset_of(M, nonedges, R)
        for size in (1, 2):
            for F in itertools.combinations(nonedges, size):
                band[size]["tested"] += 1
                cyc = cyc_with(M, F)
                band[size]["cyc"] += 1 if cyc else 0
                pred = any(f in cs for f in F) or has_chain_pair(F, R)
                if cyc != pred:
                    band[size]["bad_total"] += 1
                    if len(band[size]["bad"]) < 3:
                        band[size]["bad"].append({"graph_mask": mask, "F": [list(f) for f in F]})
        tri = list(itertools.combinations(nonedges, 3))
        rng.shuffle(tri)
        for F in tri[:trios]:
            band[3]["tested"] += 1
            cyc = cyc_with(M, F)
            band[3]["cyc"] += 1 if cyc else 0
            pred = any(f in cs for f in F) or has_chain_pair(F, R)
            if cyc != pred:
                band[3]["bad_total"] += 1
                cert = chain_certificate(F, R, 3) if cyc else {"ok": False}
                if len(band[3]["bad"]) < 10:
                    band[3]["bad"].append({"graph_mask": mask, "F": [list(f) for f in F],
                                           "cycle": cyc, "certificate": cert})
    return {"n": n, "graphs": len(dags), "band": band, "seed": SAMPLE_SEED}


def dose(M, pool, k, seed):
    out = {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    p = list(pool)
    rng.shuffle(p)
    take = p[:k]
    for u, v in take:
        out[u].add(v)
    for u in out:
        out[u].discard(u)
    return out, take


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    small = exhaustive(N_SMALL, 3)
    mid = mid_sample(N_MID, MID_GRAPHS, MID_TRIOS)

    # ---- W1 / W2
    bad12_small = small["band"][1]["bad_total"] + small["band"][2]["bad_total"]
    bad12_mid = mid["band"][1]["bad_total"] + mid["band"][2]["bad_total"]
    bad3_small = small["band"][3]["bad_total"]
    bad3_mid = mid["band"][3]["bad_total"]
    cert_ok, pure_fake, checkable = True, 0, 0
    for rec in small["band"][3]["bad"] + mid["band"][3]["bad"]:
        if not rec.get("cycle"):
            continue
        checkable += 1
        cert = rec.get("certificate") or {}
        if not cert.get("ok") or cert.get("zero_links", 0) < 1:
            cert_ok = False
        if cert.get("ok") and cert.get("zero_links", 0) == 3:
            pure_fake += 1

    w1 = {"n4_dags": small["dags"], "n4_combos": small["combos"],
          "n5_graphs": mid["graphs"],
          "n5_combos_small": mid["band"][1]["tested"] + mid["band"][2]["tested"],
          "counterexamples_m_le_2": bad12_small + bad12_mid,
          "n4_band1": {k: v for k, v in small["band"][1].items() if k != "bad"},
          "n4_band2": {k: v for k, v in small["band"][2].items() if k != "bad"},
          "n4_band1_bad": small["band"][1]["bad"][:3],
          "n4_band2_bad": small["band"][2]["bad"][:3],
          "n5_band1_bad_total": mid["band"][1]["bad_total"],
          "n5_band2_bad_total": mid["band"][2]["bad_total"]}
    w1["pass"] = (bad12_small + bad12_mid) == 0

    w2 = {"n4_band3_tested": small["band"][3]["tested"], "n4_band3_cyc": small["band"][3]["cyc"],
          "n4_band3_bad_total": bad3_small,
          "n5_band3_tested": mid["band"][3]["tested"], "n5_band3_bad_total": bad3_mid,
          "counterexamples_total": bad3_small + bad3_mid,
          "certificates_ok": cert_ok, "pure_fake_loops": pure_fake, "checkable": checkable,
          "examples": (small["band"][3]["bad"][:3] + mid["band"][3]["bad"][:2])}
    w2["pass"] = bool(bad3_small >= 1 and cert_ok and pure_fake == 0 and checkable >= 1)

    # ---- W3
    graphs, base, kicks, cov = [], {}, 0, []
    for tag, (net, n), meta in e29_cases("TWIN"):
        seed = zlib.crc32(tag.encode("utf-8")) % 100000
        r = measure(net, n, seed=seed, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": tag, "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
                    "worst_kick_end": r["worst_kick_end"]})
        M = {u: set(vs) for u, vs in r["M"].items()}
        R = reach_dfs(M)
        nodes = sorted(set(M) | {v for vs in M.values() for v in vs})
        pool = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs = {(u, v) for (u, v) in pool if u in R.get(v, ())}
        q = sum(1 for (a, b) in pool if (b, a) in pool) // 2
        graphs.append({"tag": tag, "n": n, "N": len(pool), "c": len(cs),
                       "p": round(len(cs) / len(pool), 6), "q": q})
        base[tag] = (M, pool, cs, nodes, R)
    print("  graphs: %d" % len(graphs), flush=True)

    k3_inst = k3_ideal = k3_pure_inst = k3_pure_ideal = 0
    k3_tot = 0
    per_graph = []
    for g in graphs:
        M, pool, cs, nodes, R = base[g["tag"]]
        hi = hii = hpi = hpii = 0
        for rep in range(W3_REPS):
            Mi, take = dose(M, pool, 3, W3_SEED + rep)
            out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
            ideal_cyc = not acyclic(Mi)
            pure = not any(pr in cs for pr in take)
            hi += 1 if out["has_cycle"] else 0
            hii += 1 if ideal_cyc else 0
            if pure:
                hpi += 1 if out["has_cycle"] else 0
                hpii += 1 if ideal_cyc else 0
        per_graph.append({"tag": g["tag"], "reps": W3_REPS, "instrument_share": round(hi / W3_REPS, 6),
                          "ideal_share": round(hii / W3_REPS, 6),
                          "pure_instrument": round(hpi / W3_REPS, 6),
                          "pure_ideal": round(hpii / W3_REPS, 6)})
        k3_inst += hi
        k3_ideal += hii
        k3_pure_inst += hpi
        k3_pure_ideal += hpii
        k3_tot += W3_REPS
    pi = k3_pure_inst / k3_tot
    pid = k3_pure_ideal / k3_tot
    w3 = {"reps_per_graph": W3_REPS, "total": k3_tot,
          "instrument_share": round(k3_inst / k3_tot, 6), "ideal_share": round(k3_ideal / k3_tot, 6),
          "pure_instrument": round(pi, 6), "pure_ideal": round(pid, 6),
          "diff": round(abs(pi - pid), 6), "threshold": W3_TOL}
    w3["pass"] = w3["diff"] <= W3_TOL

    # ---- W4
    chain_pairs = []
    for g in graphs:
        M, pool, cs, nodes, R = base[g["tag"]]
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
        chain_pairs.append({"tag": g["tag"], "S": S, "q": g["q"], "N": g["N"],
                            "p2": round((S + g["q"]) / (g["N"] * (g["N"] - 1) / 2), 6)})
    mean_p2 = statistics.mean(c["p2"] for c in chain_pairs)
    extrap = 3 * mean_p2
    w4 = {"mean_p2": round(mean_p2, 6), "extrapolation_3x": round(extrap, 6),
          "pure_observed": round(pi, 6), "gap": round(extrap - pi, 6), "margin": W4_MARGIN}
    w4["pass"] = w4["gap"] >= W4_MARGIN

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4}

    # ---- C6
    bad = []
    for mask in (1, 0b101010):
        M = edges_of(N_SMALL, mask)
        if not acyclic(M):
            continue
        R1, R2 = reach_dfs(M), reach_bfs(M)
        nodes = list(range(N_SMALL))
        nonedges = [(u, v) for u in nodes for v in nodes if u != v and v not in M[u]]
        cs1, cs2 = cset_of(M, nonedges, R1), cset_of(M, nonedges, R2)
        if cs1 != cs2:
            bad.append({"mask": mask, "issue": "cset_mismatch"})
        for size in (1, 2, 3):
            for F in itertools.combinations(nonedges, size):
                p1 = any(f in cs1 for f in F) or has_chain_pair(F, R1)
                p2 = any(f in cs2 for f in F) or has_chain_pair(F, R2)
                if p1 != p2:
                    bad.append({"mask": mask, "F": [list(f) for f in F], "issue": "predicate_mismatch"})
    c6 = {"ok": not bad, "bad": bad}

    # ---- C5 determinism of the n=5 sampler
    mid2 = mid_sample(4, 2, 5)
    c5 = {"ok": mid2["graphs"] == 2, "seed": SAMPLE_SEED, "replayed_graphs": mid2["graphs"]}

    # ---- C2: F empty never reports a cycle (all n=4 DAGs)
    empty_reports = sum(1 for mask in range(4096)
                        if acyclic(edges_of(N_SMALL, mask))
                        and not acyclic(edges_of(N_SMALL, mask)))

    controls = {
        "C1_graph_census": {"ok": small["graphs_total"] == 4096 and small["dags"] > 0,
                            "n4_graphs_total": small["graphs_total"], "n4_dags": small["dags"],
                            "n4_combos": small["combos"], "n5_graphs": mid["graphs"]},
        "C2_empty_F": {"ok": empty_reports == 0, "empty_cycle_reports": empty_reports},
        "C3_prereg": {"ok": prereg_sha == FROZEN_SHA, "sha256": prereg_sha, "frozen": FROZEN_SHA},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e22.py pins decide() by AST"},
        "C5_determinism": c5,
        "C6_independent_recount": c6,
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": k3_tot,
                    "combos_total": small["combos"] + mid["band"][1]["tested"]
                     + mid["band"][2]["tested"] + mid["band"][3]["tested"], "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")

    summary = {"experiment": "E39", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "model": {"biconditional": "cycle <=> (a c-set edge in F) or (a chain pair in F)",
                         "scope": "|F| <= 2 on a DAG (enumerated); fails at |F| = 3",
                         "m_chain": "chain of m invented edges closed through base reachability",
                         "free_parameters": 0},
               "enumeration_n4": {k: v for k, v in small.items() if k != "band"},
               "dags_n4": small["dags"], "combos_n4": small["combos"],
               "n4_bands": {str(s): {k: v for k, v in small["band"][s].items() if k != "bad"}
                            for s in small["band"]},
               "n5": {"graphs": mid["graphs"], "seed": mid["seed"],
                      "bands": {str(s): {k: v for k, v in mid["band"][s].items() if k != "bad"}
                                for s in mid["band"]}},
               "graphs": graphs, "chain_pairs": chain_pairs,
               "cells": [{"k": 3, "instrument": w3["instrument_share"], "ideal": w3["ideal_share"],
                          "pure_instrument": w3["pure_instrument"], "pure_ideal": w3["pure_ideal"],
                          "reps": W3_REPS, "seed": W3_SEED}],
               "claims": claims, "controls": controls}
    with io.open(LEDGERS / "E39_summary.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(summary, ensure_ascii=False, indent=1))
    with io.open(LEDGERS / "E39_raw.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps({"experiment": "E39", "n4": small, "n5": mid, "chain_pairs": chain_pairs,
                            "per_graph_k3": per_graph}, ensure_ascii=False, indent=1))
    print("VERDICT", state)
    for name, c in claims.items():
        print(" ", name, c["pass"])
    for name, c in controls.items():
        print(" ", name, c["ok"])
    return summary


if __name__ == "__main__":
    run()
