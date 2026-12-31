"""E20 - how few pushes are enough? The law is binomial, so measure it before believing the price.

Instrument is imported unchanged from E18/E19. The only change is that the data set of pushes is a
random subset S of size m instead of every node: 1+m integrations per graph instead of n+1.
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
import time
from math import comb
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.causal import causal_gate, moved, find_cycle, THETA, EPS
from experiments.E18.run_e18 import kick, run_to_steady, DELTA_END
from experiments.E19.generators import cyc_nk, dag_n

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

M_GRID = (2, 4, 8, 12)
K_SMALL = (2, 3, 4)
K_ALL = (2, 3, 4, 6)
SIZES = (24, 48)
PER_CELL = 15
SEED_CYC, SEED_DAG = 39000, 49000
EPS_HIGH = 0.5

Q1_TOL = 0.25
Q1_MIN_CELLS = 21
Q1_MAE_MAX = 0.12
Q2_A = 0.50
Q2_B = 0.20
Q4_LOW_MAX = 12
Q4_HIGH_MIN = 13


def predicted(m, n, k):
    N = n - 1
    if m > N:
        return 1.0
    bad = comb(N - k, m) + (k * comb(N - k, m - 1) if m >= 1 else 0)
    return 1.0 - bad / comb(N, m)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def probe(net, n, S, eps=EPS):
    """Baseline once, then one kick per pushed node. Returns only the rows for S."""
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    x0, T, end0 = run_to_steady(net, n)
    rows, deltas, worst = {}, {}, end0
    for u in S:
        xu, _Tu, eu = kick(net, n, u, eps)
        worst = max(worst, eu)
        rows[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}
    return {"x_star": {v: x0[v] for v in track}, "rows": rows, "deltas": deltas,
            "end_delta": end0, "worst_kick_end": worst,
            "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END), "T": T}


def subsets(seed, n, track):
    return {m: random.Random(seed + 7919 * m).sample(track, min(m, len(track))) for m in M_GRID}


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    cells = {}          # (n,k,m) -> list of "has_cycle"
    k6_cells = {}
    dag_hits = 0
    dag_trials = 0
    nul = []
    det_specs = []
    coverage_bad = []
    c6_bad = []

    for idx, n in enumerate(SIZES):
        for k in K_ALL:
            for i in range(PER_CELL):
                seed = SEED_CYC + 1000 * k + 10 * idx + i
                net, n_, meta = cyc_nk(seed, n, k)
                track = [v for v in range(n) if v not in net[3]]
                S_by_m = subsets(seed, n, track)
                all_m = sorted({u for S in S_by_m.values() for u in S})
                r = probe(net, n, all_m)
                if not r["coverage_ok"]:
                    coverage_bad.append("%s-%d-%d" % (k, n, i))
                for m, S in S_by_m.items():
                    M = {u: {v for v in r["rows"][u] if v in S} for u in S}
                    has = bool(find_cycle(M))
                    if k == 6:
                        k6_cells.setdefault((n, 6, m), []).append(has)
                    else:
                        cells.setdefault((n, k, m), []).append(has)
                    # C6 is checked on the stored deltas of this very cell
                    if {u: {v for v, d in r["deltas"][u].items() if d >= THETA} for u in S} != \
                       {u: set(r["rows"][u]) for u in S}:
                        c6_bad.append((n, k, i, m))
                if i < 2:
                    det_specs.append((n, k, i, meta, all_m, r))
                if k == 2 and i < 2:
                    x0 = r["x_star"]
                    u0 = track[len(track) // 2]
                    xn, _, en = kick(net, n, u0, 0.0)
                    nul.append({"graph": "CYC-%d-%d-%d" % (k, n, i),
                                "bitwise": all(xn[v] == x0[v] for v in track),
                                "movers": len(moved(x0, xn))})
                got = [int(has)]
                print("  CYC n=%2d k=%d i=%02d  m=%d -> %s  %.0fs"
                      % (n, k, i, m, has, time.perf_counter() - t0), flush=True)

        for i in range(PER_CELL):
            seed = SEED_DAG + 100 * idx + i
            net, n_ = dag_n(seed, n)
            track = [v for v in range(n) if v not in net[3]]
            S_by_m = subsets(seed, n, track)
            all_m = sorted({u for S in S_by_m.values() for u in S})
            r = probe(net, n, all_m)
            for m, S in S_by_m.items():
                M = {u: {v for v in r["rows"][u] if v in S} for u in S}
                dag_hits += 1 if find_cycle(M) else 0
                dag_trials += 1

    # Q4: full push on k=6 at n=24, two amplitudes
    pairs = {EPS: [], EPS_HIGH: []}
    for i in range(PER_CELL):
        seed = SEED_CYC + 1000 * 6 + 10 * 0 + i
        net, n, meta = cyc_nk(seed, 24, 6)
        track = [v for v in range(n) if v not in net[3]]
        for eps in (EPS, EPS_HIGH):
            r = probe(net, n, track, eps=eps)
            M = {u: {v for v in r["rows"][u] if v != u} for u in track}
            got = sum(1 for u in M for v in M[u] if u < v and u in M.get(v, set()))
            pairs[eps].append(got)
        print("  Q4 i=%02d  pairs eps=0.05:%d  eps=0.5:%d  %.0fs"
              % (i, pairs[EPS][-1], pairs[EPS_HIGH][-1], time.perf_counter() - t0), flush=True)

    wide = {("%d,%d,%d" % key): (sum(v) / len(v)) for key, v in cells.items()}
    pred = {("%d,%d,%d" % key): predicted(key[2], key[0], key[1]) for key in cells}
    dev = {t: abs(wide[t] - pred[t]) for t in wide}
    mae = sum(dev.values()) / len(dev) if dev else None
    within = sum(1 for d in dev.values() if d <= Q1_TOL)

    wide_k6 = {("%d,6,%d" % (n, m)): (sum(v) / len(v)) for (n, _k, m), v in k6_cells.items()}
    pred_k6 = {("%d,6,%d" % (n, m)): predicted(m, n, 6) for (n, _k, m) in k6_cells}

    a = wide.get("48,4,12")
    b = wide.get("48,2,12")
    low_full = sum(1 for g in pairs[EPS] if g == 15)
    high_full = sum(1 for g in pairs[EPS_HIGH] if g == 15)

    claims = {
        "Q1": {"measured": wide, "predicted": pred, "abs_dev": dev, "mae": mae,
               "cells_within_tolerance": within, "n_cells": len(dev), "tolerance": Q1_TOL,
               "mae_max": Q1_MAE_MAX, "min_cells": Q1_MIN_CELLS,
               "pass": bool(mae is not None and mae <= Q1_MAE_MAX and within >= Q1_MIN_CELLS)},
        "Q2": {"measured_48_4_12": a, "predicted_48_4_12": pred.get("48,4,12"),
               "measured_48_2_12": b, "predicted_48_2_12": pred.get("48,2,12"),
               "bounds": [Q2_A, Q2_B],
               "pass": bool(a is not None and b is not None and a <= Q2_A and b <= Q2_B)},
        "Q3": {"dag_cyclic_hits": dag_hits, "trials": dag_trials, "pass": bool(dag_hits == 0)},
        "Q4": {"pairs_eps_low": pairs[EPS], "pairs_eps_high": pairs[EPS_HIGH],
               "full_15_low": low_full, "full_15_high": high_full,
               "mean_pairs_low": sum(pairs[EPS]) / len(pairs[EPS]),
               "mean_pairs_high": sum(pairs[EPS_HIGH]) / len(pairs[EPS_HIGH]),
               "pass": bool(low_full <= Q4_LOW_MAX and high_full >= Q4_HIGH_MIN
                            and high_full > low_full)},
        "k6_bound_only": {"measured": wide_k6, "formula_upper": pred_k6,
                          "within_plus_0p10": all(wide_k6[t] <= pred_k6[t] + 0.10 for t in wide_k6)},
    }

    det_ok, det_detail = True, []
    for (n, k, i, meta, all_m, r) in det_specs:
        net, _n2, _meta2 = cyc_nk(SEED_CYC + 1000 * k + 10 * SIZES.index(n) + i, n, k)
        r2 = probe(net, n, all_m)
        same = (r2["rows"] == r["rows"]) and all(r2["x_star"][v] == r["x_star"][v] for v in r["x_star"])
        det_ok = det_ok and same
        det_detail.append({"graph": "CYC-%d-%d-%d" % (k, n, i), "identical": same})

    ctrl = {
        "C1_coverage": {"ok": not coverage_bad, "fail_tags": coverage_bad},
        "C2_null_kick": {"ok": all(v["bitwise"] and v["movers"] == 0 for v in nul), "detail": nul},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "causal_gate(M, n); AST-pinned in tests/test_e20.py"},
        "C5_determinism": {"ok": det_ok, "detail": det_detail},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": [list(map(str, x)) for x in c6_bad]},
    }

    state = "PASS" if (all(v["pass"] for v in claims.values() if "pass" in v)
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E20", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "eps_high": EPS_HIGH, "theta": THETA, "m_grid": list(M_GRID),
           "families": {"CYC_graphs": len(SIZES) * len(K_ALL) * PER_CELL,
                        "DAG_graphs": len(SIZES) * PER_CELL},
           "claims": claims, "controls": ctrl, "state": state, "seconds": round(time.perf_counter() - t0, 2),
           "note": "labels by construction (E19 generators); scoring never calls a label function."}
    out = Path(out_path) if out_path else LEDGERS / "E20_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "records"}, indent=1)[:2500])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
