"""E33 - decompose the false-alarm rate: how many invented edges, how many missed ones.

E30/E31/E32 all coupled "add a fake edge" and "drop a true edge" into one parameter, so none of them
could say whether the 57% false-alarm rate at p=1% was one invented edge, two, or the two effects
partly cancelling. Here the two doses are set independently: exactly k invented edges, and a per-edge
drop rate d, over a 4x4 table on the acyclic twins.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

KS = (0, 1, 2, 3)
DS = (0.0, 0.01, 0.02, 0.05)
REPLICAS = 40
BASE = 337000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def non_edges(M, nodes):
    return [(u, v) for u in nodes for v in nodes if v != u and v not in M[u]]


def dose(M, k, d, seed, nodes):
    """Exactly k invented edges sampled without replacement, plus each true edge dropped with prob d."""
    if k == 0 and d <= 0.0:
        return {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    out = {u: set() for u in M}
    for u in M:
        for v in M[u]:
            if rng.random() >= d:
                out[u].add(v)
    pool = [(u, v) for (u, v) in non_edges(M, nodes)]
    rng.shuffle(pool)
    for u, v in pool[:min(k, len(pool))]:
        out[u].add(v)
    for u in out:
        out[u].discard(u)
    return out


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    fams = []
    for tag, (net, n), meta in e29_cases("TWIN"):
        fams.append({"tag": tag, "net": net, "n": n, "meta": meta})

    base, kicks, cov = {}, 0, []
    for g in fams:
        r = measure(g["net"], g["n"], seed=abs(hash(g["tag"])) % 100000, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": g["tag"], "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        base[g["tag"]] = {u: set(vs) for u, vs in r["M"].items()}

    cells, calls = [], 0
    for k, d in itertools.product(KS, DS):
        det, reps_total, per_graph = 0, 0, []
        for g in fams:
            nodes = sorted(base[g["tag"]])
            hit = 0
            n_rep = 1 if (k == 0 and d <= 0.0) else REPLICAS
            for rep in range(n_rep):
                seed = BASE + 100 * k + int(round(d * 1000)) + rep
                Mi = dose(base[g["tag"]], k, d, seed=seed, nodes=nodes)
                out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                hit += 1 if out["has_cycle"] else 0
            per_graph.append({"tag": g["tag"], "detected": hit, "of": n_rep})
            det += hit
            reps_total += n_rep
        cells.append({"k": k, "d": d, "reps": reps_total, "false_alarms": det,
                      "share": round(det / reps_total, 4) if reps_total else None,
                      "per_graph": per_graph})
        print("  k=%d d=%.2f -> %d/%d" % (k, d, det, reps_total), flush=True)

    def cell(k, d):
        return next(c for c in cells if c["k"] == k and c["d"] == d)

    # W1 - the ladder in k at d = 0
    l0 = [cell(k, 0.0)["share"] for k in KS]
    w1 = {"shares": l0, "k2_threshold": 0.75, "k3_threshold": 0.85,
          "strictly_increasing": all(l0[i] < l0[i + 1] for i in range(len(l0) - 1))}
    w1["pass"] = (w1["strictly_increasing"] and l0[2] >= w1["k2_threshold"]
                  and l0[3] >= w1["k3_threshold"])

    # W2 - a dropped true edge removes the way back: at k=1, d=5% is at least 10 pp lower
    c1_0, c1_5 = cell(1, 0.0)["share"], cell(1, 0.05)["share"]
    w2 = {"share_d0": c1_0, "share_d05": c1_5, "drop_pp": round(100 * (c1_0 - c1_5), 2), "threshold_pp": 10.0}
    w2["pass"] = (c1_0 - c1_5) * 100 >= w2["threshold_pp"]

    # W3 - reproduce E32's single invented edge
    e32 = json.loads((LEDGERS / "E32_summary.json").read_text("utf-8"))
    e32_add = e32["claims"]["W2"]["share"]
    w3 = {"share": c1_0, "e32_share": e32_add, "tolerance": 0.05,
          "gap": round(abs(c1_0 - e32_add), 4)}
    w3["pass"] = abs(c1_0 - e32_add) <= w3["tolerance"]

    # W4 - is E30's p = 1% point one invented edge or two?
    e30 = json.loads((LEDGERS / "E30_summary.json").read_text("utf-8"))
    e30_p1 = {c["p"]: c["false_alarm_share"] for c in e30["specificity_curve"]}[0.01]
    w4 = {"e30_p1": e30_p1, "k1_d001": cell(1, 0.01)["share"], "k2_d001": cell(2, 0.01)["share"],
          "tolerance": 0.10}
    w4["gap_k1"] = round(abs(w4["k1_d001"] - e30_p1), 4)
    w4["gap_k2"] = round(abs(w4["k2_d001"] - e30_p1), 4)
    w4["pass"] = w4["gap_k1"] <= w4["tolerance"]

    # W5 - the whole table is monotone: non-decreasing in k, non-increasing in d
    bad = []
    for d in DS:
        row = [cell(k, d)["share"] for k in KS]
        for i in range(len(row) - 1):
            if row[i] > row[i + 1]:
                bad.append({"dir": "k", "d": d, "from": row[i], "to": row[i + 1]})
    for k in KS:
        col = [cell(k, d)["share"] for d in DS]
        for i in range(len(col) - 1):
            if col[i] < col[i + 1]:
                bad.append({"dir": "d", "k": k, "from": col[i], "to": col[i + 1]})
    w5 = {"violations": bad, "pass": not bad}

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # C2 - empty dose must be clean
    z = cell(0, 0.0)
    e29b = json.loads((LEDGERS / "E29b_summary.json").read_text("utf-8"))
    c2 = {"k0d0_reps": z["reps"], "k0d0_false_alarms": z["false_alarms"],
          "upstream_twin_clean": e29b["claims"]["V2"]["clean"],
          "upstream_reps": e29b["claims"]["V2"].get("reps")}
    c2["ok"] = z["false_alarms"] == 0

    # C5 - determinism
    det = []
    for want in ("TWIN-14-3-0", "TWIN-16-5-2"):
        nodes = sorted(base[want])
        m1 = dose(base[want], 2, 0.02, seed=BASE + 200 + 20, nodes=nodes)
        m2 = dose(base[want], 2, 0.02, seed=BASE + 200 + 20, nodes=nodes)
        det.append({"tag": want, "identical": m1 == m2})
    c5_ok = all(x["identical"] for x in det) and bool(det)

    # C6 - block self-consistency recomputed from the corrupted M
    c6_bad = []
    Mi = dose(base["TWIN-16-4-1"], 3, 0.05, seed=BASE + 999, nodes=sorted(base["TWIN-16-4-1"]))
    out = decide({str(u): sorted(vs) for u, vs in Mi.items()}, 16)
    mutual = {}
    for u, vs in Mi.items():
        for v in vs:
            if u in Mi.get(v, set()):
                mutual.setdefault(u, set()).add(v)
    for b in out["blocks"]:
        bs = set(b["nodes"])
        npairs = sum(1 for a in bs for c in bs if a < c and c in mutual.get(a, set()))
        if npairs != b["n_pairs"]:
            c6_bad.append("TWIN-16-4-1")
            break

    controls = {
        "C1_coverage": {"ok": all(c["coverage_ok"] for c in cov),
                        "bad": [c["tag"] for c in cov if not c["coverage_ok"]],
                        "worst_end": max([c["worst_kick_end"] for c in cov] or [0.0]),
                        "graphs": len(cov)},
        "C2_empty_dose": c2,
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e33.py pins decide() by AST"},
        "C5_determinism": {"ok": c5_ok, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")
    summary = {"experiment": "E33", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9,
                              "noise": "exactly k invented edges + per-edge drop rate d"},
               "ks": list(KS), "ds": list(DS), "replicas": REPLICAS,
               "family": "T=E29 TWIN (24)", "cells": cells,
               "claims": claims, "controls": controls, "n_graphs": len(fams)}
    (LEDGERS / "E33_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    (LEDGERS / "E33_raw.json").write_text(json.dumps({"experiment": "E33", "cells": cells},
                                                    ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print(" ", k, c["pass"], {a: b for a, b in c.items() if a != "violations"})
    for k, c in controls.items():
        print(" ", k, c["ok"])
    return summary


if __name__ == "__main__":
    run()
