"""E15 - which coefficient does a node's tail show when it has two parents, or sits in a loop?

E14b established, on a chain (in-degree 1, pinned source), that a driven node's tail is its own
local relaxation coefficient b_v = w*sum_{u in Pa(v)} x*_u + lam, and never the coupled root kappa.
Three questions are left open by that protocol and all are cheap:

  * in-degree 2, slow merge node - does the tail follow the SUM of the settled parents (the same law
    with s = a + b), and is it distinguishable from the min and max rules? (MERGE_SLOW)
  * in-degree 2, fast merge node - the same node, same parents, same instrument, only w and lam
    changed. Which coefficient does the window read when the node relaxes faster than its slowest
    parent? (MERGE_FAST)
  * a loop - with one back edge the forward sweep no longer gives the steady state; does the tail
    then collapse to a single number shared by every node, i.e. does a global rate finally appear?
    (LOOP)

The structural discriminant the paper rests on is the last one: a per-node rate tracking b_v means a
pinned-source DAG; one number shared across depths means a cycle or an unpinned source.

Every prediction is computed from the equation alone (steady recursion + linearised delayed
recursion) in `predict()` before any nonlinear run, and is frozen in PREREGISTRATION.md.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03"):
    sys.path.insert(0, str(_p))

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = ROOT / "evidence" / "ledgers"

M = 256
W_LO, W_HI = 1e-4, 1e-2        # the tail window, identical to E14 / E14b
REL_TAIL = 0.10                # H1, H2, H4
FAR = 0.50                     # H2: the alternative coefficient must be this far away
SUM_VS_MIN = 1.50              # H1: sum rule and min rule must be separated by this factor
SPREAD_LOCAL = 0.05            # H4: node-to-node spread of the reading inside the loop
SPREAD_NULL = 0.20             # H4: the local formula must predict a spread wider than this
SWEEP_TEETH = 0.05             # H3: the forward sweep must miss the loop steady state by this much
COVER = 1e-6
T_SLOW, T_FAST, T_LOOP = 48, 32, 64
T_STEP, T_CAP = 8, 160      # PREREG 2: grow T until every judged node sits on its asymptote

WA, LA = 6.345, 0.05           # fast parent chain (A0..A5)
WB, LB = 0.900, 0.10           # slow parent chain (B0..B5)
WM_S, LM_S = 0.300, 0.020      # MERGE_SLOW: the merged node relaxes slower than both parents
WM_F, LM_F = 3.000, 0.200      # MERGE_FAST: same topology, node relaxes faster than one parent
WQ, LQ = 0.350, 0.30           # LOOP cell
W_FB = 0.80                    # the back edge Q4 -> Q2


def merge_net(wm, lm):
    """A0..A5 (fast) + B0..B5 (slow) -> M1 (in-degree 2) -> M2..M6 (in-degree 1)."""
    par, w, lam, src = {}, {}, {}, {}
    for k in range(6):
        w[k], lam[k] = WA, LA
        if k:
            par[k] = [(k - 1, 1.0)]
        else:
            src[k] = 1.0
    for k in range(6):
        v = 6 + k
        w[v], lam[v] = WB, LB
        if k:
            par[v] = [(6 + k - 1, 1.0)]
        else:
            src[v] = 1.0
    for k in range(6):
        v = 12 + k
        w[v], lam[v] = wm, lm
        par[v] = [(5, 1.0), (11, 1.0)] if k == 0 else [(11 + k, 1.0)]
    return par, w, lam, src


def loop_net(with_back=True):
    """Q0 pinned -> Q1 -> Q2 -> Q3 -> Q4, plus the back edge Q4 -> Q2."""
    par = {1: [(0, 1.0)], 2: [(1, 1.0)], 3: [(2, 1.0)], 4: [(3, 1.0)]}
    if with_back:
        par[2] = [(1, 1.0), (4, W_FB)]
    w = {0: WQ, 1: WQ, 2: WQ, 3: WQ, 4: WQ}
    lam = {0: LQ, 1: LQ, 2: LQ, 3: LQ, 4: LQ}
    return par, w, lam, {0: 1.0}


def topo(par, src, n):
    order, seen = [], set(src)
    left = [v for v in range(n) if v not in src]
    while left:
        moved = False
        for v in list(left):
            if all(u in seen for u, _ in par.get(v, [])):
                order.append(v); seen.add(v); left.remove(v); moved = True
        if not moved:
            break
    return order, len(left) == 0


def sweep(par, w, lam, src, n):
    order, acyclic = topo(par, src, n)
    if not acyclic:
        raise ValueError("cyclic graph: no forward sweep")
    x = {v: 0.0 for v in range(n)}
    x.update(src)
    for v in order:
        s = sum(f * x[u] for u, f in par.get(v, []))
        x[v] = w[v] * s / (w[v] * s + lam[v])
    return x


def fixpoint(par, w, lam, src, n, iters=400000, tol=1e-15):
    x = {v: 0.0 for v in range(n)}
    x.update(src)
    for _ in range(iters):
        new = dict(x)
        for v in range(n):
            if v in src:
                continue
            s = sum(f * x[u] for u, f in par.get(v, []))
            new[v] = w[v] * s / (w[v] * s + lam[v])
        d = max(abs(new[v] - x[v]) for v in range(n))
        x = new
        if d < tol:
            break
    return x


def b_of(par, w, lam, x, v):
    return w[v] * sum(f * x[u] for u, f in par.get(v, [])) + lam[v]


def linear_root(par, w, lam, x, n, m=M, buckets=60):
    """Dominant decay rate of the linearised delayed system about x, by iterating the recursion.

    d(delta_v)/dt = w_v (1 - x_v) sum_u f_uv delta_u(t-1) - (w_v s_v + lam_v) delta_v,
    read as -log(||delta(t+m)||/||delta(t)||) on the last bucket. No fitting, no transcendental
    solving: the same estimator family as E13f's kappa_root.
    """
    ds = 1.0 / m
    a = {v: b_of(par, w, lam, x, v) for v in range(n)}
    d = {v: 1e-6 * (1 + (v % 3)) for v in range(n)}
    hist = [dict(d) for _ in range(m + 1)]
    norms = []
    for step in range(buckets * m):
        lag = hist[0]
        nd = {}
        for v in range(n):
            s = sum(f * lag[u] for u, f in par.get(v, []))
            nd[v] = d[v] + ds * (w[v] * (1.0 - x[v]) * s - a[v] * d[v])
        d = nd
        hist.append(dict(d)); hist.pop(0)
        if (step + 1) % m == 0:
            norms.append(math.sqrt(sum(t * t for t in d.values())))
    return -math.log(norms[-1] / norms[-2])


def rate_window(series, m, lo=W_LO, hi=W_HI):
    peak = max(series)
    if peak <= 0.0:
        return None
    dist = [peak - s for s in series]
    idx = [i for i, v in enumerate(dist) if hi >= v / peak >= lo]
    if len(idx) < 2:
        return None
    i, j = idx[0], idx[-1]
    if dist[j] <= 0 or dist[i] <= 0:
        return None
    return {"steps": len(idx), "span": j - i,
            "rate": -m * math.log(dist[j] / dist[i]) / (j - i)}


def integrate(net, T, m=M, track=None):
    par, w, lam, src = net
    n = max(w) + 1
    x = {v: 0.0 for v in range(n)}
    x.update(src)
    ds = 1.0 / m
    hist = [dict(x) for _ in range(m + 1)]
    track = track or [v for v in range(n) if v not in src]
    series = {v: [] for v in track}
    for _ in range(T * m):
        lag = hist[0]
        nxt = dict(x)
        for v in range(n):
            if v in src:
                continue
            s = sum(f * lag[u] for u, f in par.get(v, []))
            nv = x[v] + ds * (w[v] * s * (1.0 - x[v]) - lam[v] * x[v])
            nxt[v] = 0.0 if nv < 0.0 else (1.0 if nv > 1.0 else nv)
        for v, pv in src.items():
            nxt[v] = pv
        x = nxt
        hist.append(dict(x)); hist.pop(0)
        for v in track:
            series[v].append(x[v])
    return x, series, n


def predict():
    out = {}
    xs_par = sweep(*merge_net(WM_S, LM_S), 18)
    xf_par = sweep(*merge_net(WM_F, LM_F), 18)
    s1 = xs_par[5] + xs_par[11]
    out["slow"] = {"x_star": xs_par, "s_M1": s1,
                   "b_M1": WM_S * s1 + LM_S,
                   "b_min": WM_S * min(xs_par[5], xs_par[11]) + LM_S,
                   "b_max": WM_S * max(xs_par[5], xs_par[11]) + LM_S,
                   "b_A5": b_of(*merge_net(WM_S, LM_S)[:3], xs_par, 5),
                   "b_B5": b_of(*merge_net(WM_S, LM_S)[:3], xs_par, 11)}
    out["slow"]["sum_over_min"] = out["slow"]["b_M1"] / out["slow"]["b_min"]
    out["fast"] = {"x_star": xf_par,
                   "b_M1": WM_F * (xf_par[5] + xf_par[11]) + LM_F,
                   "b_A5": b_of(*merge_net(WM_F, LM_F)[:3], xf_par, 5),
                   "b_B5": b_of(*merge_net(WM_F, LM_F)[:3], xf_par, 11)}
    out["fast"]["b_slave"] = min(out["fast"]["b_A5"], out["fast"]["b_B5"])
    lp, lw, ll, ls = loop_net(True)
    dp, dw, dl, ds_ = loop_net(False)
    xl = fixpoint(lp, lw, ll, ls, 5)
    xsw = sweep(dp, dw, dl, ds_, 5)
    out["loop"] = {"x_loop": xl, "x_sweep": xsw,
                   "b_local": {v: b_of(lp, lw, ll, xl, v) for v in (2, 3, 4)},
                   "root": linear_root(lp, lw, ll, xl, 5),
                   "dev_sweep": {v: abs(xl[v] - xsw[v]) / xl[v] for v in (2, 3, 4)}}
    out["loop"]["spread_local"] = (max(out["loop"]["b_local"].values())
                                  / min(out["loop"]["b_local"].values()) - 1.0)
    return out


def run():
    t0 = time.perf_counter()
    pred = predict()
    cells, ctrl = {}, []

    def cell(net, T0, track, label_map, x_star):
        T = T0
        while True:
            xf, ser, _ = integrate(net, T, track=track)
            cov = max(abs(xf[v] - x_star[v]) / x_star[v] for v in x_star)
            if cov <= COVER or T >= T_CAP:
                break
            T += T_STEP
        rows = {}
        for v, name in label_map.items():
            s = ser[v]
            rows[name] = {"node": v, "final": round(xf[v], 12), "peak": round(max(s), 12),
                          "rate": rate_window(s, M)}
        return {"T": T, "T_start": T0, "m": M, "rows": rows, "coverage_worst": cov,
                "coverage_ok": cov <= COVER}, xf, ser

    names = {5: "A5", 11: "B5", 12: "M1", 13: "M2", 14: "M3", 15: "M4", 16: "M5", 17: "M6"}
    cS, xS, _ = cell(merge_net(WM_S, LM_S), T_SLOW, list(names), names, pred["slow"]["x_star"])
    cells["MERGE_SLOW"] = dict(cS, in_degree={"M1": 2, "M2-M6": 1}, w_M=WM_S, lam_M=LM_S)
    cF, xF, _ = cell(merge_net(WM_F, LM_F), T_FAST, list(names), names, pred["fast"]["x_star"])
    cells["MERGE_FAST"] = dict(cF, in_degree={"M1": 2, "M2-M6": 1}, w_M=WM_F, lam_M=LM_F)
    cL, xL, _ = cell(loop_net(True), T_LOOP, [1, 2, 3, 4],
                     {1: "Q1", 2: "Q2", 3: "Q3", 4: "Q4"}, pred["loop"]["x_loop"])
    cells["LOOP"] = dict(cL, in_degree={"Q2": 2, "Q3": 1, "Q4": 1}, w_back=W_FB)

    # ---- controls: none of them is a claim ----
    rA, rB = cells["MERGE_SLOW"]["rows"]["A5"]["rate"], cells["MERGE_SLOW"]["rows"]["B5"]["rate"]
    ctrl.append({"name": "the_two_parent_chains_read_different_rates",
                 "observed": {"A5": rA, "B5": rB},
                 "ok": bool(rA and rB and rA["rate"] / rB["rate"] > 3.0)})
    ctrl.append({"name": "the_pinned_sources_do_not_move",
                 "observed": {"A0": round(xS[0], 12), "B0": round(xS[6], 12), "Q0": round(xL[0], 12)},
                 "ok": xS[0] == 1.0 and xS[6] == 1.0 and xL[0] == 1.0})
    xS128, serS128, _ = integrate(merge_net(WM_S, LM_S), T_SLOW, m=128, track=[12])
    r128 = rate_window(serS128[12], 128)
    ctrl.append({"name": "the_reading_is_integrator_insensitive",
                 "observed": {"m256": cells["MERGE_SLOW"]["rows"]["M1"]["rate"]["rate"],
                              "m128": r128["rate"] if r128 else None},
                 "ok": bool(r128 and abs(r128["rate"]
                                        - cells["MERGE_SLOW"]["rows"]["M1"]["rate"]["rate"])
                            / cells["MERGE_SLOW"]["rows"]["M1"]["rate"]["rate"] <= 0.02)})
    ctrl.append({"name": "every_tail_window_is_fully_interior",
                 "observed": {c: {k: (v["rate"]["steps"] if v["rate"] else 0)
                                  for k, v in cells[c]["rows"].items()}
                              for c in cells},
                 "ok": all(v["rate"] and v["rate"]["steps"] >= 20
                           for c in cells for v in cells[c]["rows"].values())})
    ctrl.append({"name": "no_node_overshoots",
                 "observed": {c: max(abs(v["peak"] - v["final"]) / v["final"]
                                     for v in cells[c]["rows"].values()) for c in cells},
                 "ok": all(abs(v["peak"] - v["final"]) / v["final"] <= 1e-9
                           for c in cells for v in cells[c]["rows"].values())})
    ctrl.append({"name": "every_cell_covers_its_own_steady_state",
                 "observed": {c: cells[c]["coverage_worst"] for c in cells},
                 "ok": all(cells[c]["coverage_ok"] for c in cells)})

    # ---- judging ----
    m1s = cells["MERGE_SLOW"]["rows"]["M1"]["rate"]
    m1f = cells["MERGE_FAST"]["rows"]["M1"]["rate"]
    h1 = bool(m1s and abs(m1s["rate"] - pred["slow"]["b_M1"]) / pred["slow"]["b_M1"] <= REL_TAIL
              and pred["slow"]["sum_over_min"] >= SUM_VS_MIN)
    h2 = bool(m1f and abs(m1f["rate"] - pred["fast"]["b_slave"]) / pred["fast"]["b_slave"] <= REL_TAIL
              and abs(m1f["rate"] - pred["fast"]["b_M1"]) / pred["fast"]["b_M1"] >= FAR)
    dev = max(pred["loop"]["dev_sweep"].values())
    h3 = dev >= SWEEP_TEETH
    tails = [cells["LOOP"]["rows"]["Q%d" % v]["rate"]["rate"] for v in (2, 3, 4)
             if cells["LOOP"]["rows"]["Q%d" % v]["rate"]]
    spread = (max(tails) / min(tails) - 1.0) if len(tails) == 3 else None
    h4 = bool(spread is not None and spread <= SPREAD_LOCAL
              and pred["loop"]["spread_local"] >= SPREAD_NULL
              and all(abs(t - pred["loop"]["root"]) / pred["loop"]["root"] <= REL_TAIL for t in tails))
    verdict = {
        "H1": {"pass": h1, "cell": "MERGE_SLOW",
               "observed": m1s["rate"] if m1s else None,
               "predicted": pred["slow"]["b_M1"], "bar": REL_TAIL,
               "min_rule": pred["slow"]["b_min"], "sum_over_min": pred["slow"]["sum_over_min"],
               "err_sum": abs(m1s["rate"] - pred["slow"]["b_M1"]) / pred["slow"]["b_M1"] if m1s else None,
               "err_min": abs(m1s["rate"] - pred["slow"]["b_min"]) / pred["slow"]["b_min"] if m1s else None},
        "H2": {"pass": h2, "cell": "MERGE_FAST",
               "observed": m1f["rate"] if m1f else None,
               "predicted_slave": pred["fast"]["b_slave"], "own_b": pred["fast"]["b_M1"],
               "err_slave": abs(m1f["rate"] - pred["fast"]["b_slave"]) / pred["fast"]["b_slave"] if m1f else None,
               "err_own": abs(m1f["rate"] - pred["fast"]["b_M1"]) / pred["fast"]["b_M1"] if m1f else None},
        "H3": {"pass": h3, "worst_sweep_gap": dev, "bar": SWEEP_TEETH,
               "per_node": pred["loop"]["dev_sweep"]},
        "H4": {"pass": h4, "tails": tails, "spread": spread, "bar": SPREAD_LOCAL,
               "root": pred["loop"]["root"], "null_spread": pred["loop"]["spread_local"],
               "err_root": [abs(t - pred["loop"]["root"]) / pred["loop"]["root"] for t in tails]}}
    state = "PASS" if all(v["pass"] for v in verdict.values()) else "FAIL"
    return {"protocol": "E15", "m": M, "cells": cells, "pred": pred,
            "verdict": verdict, "state": state, "controls": ctrl,
            "controls_ok": all(c["ok"] for c in ctrl),
            "seconds": round(time.perf_counter() - t0, 2)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--predict-only", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.predict_only:
        print(json.dumps({k: (v if k != "x_star" else {kk: vv for kk, vv in v.items()})
                          for k, v in predict().items()}, indent=1, default=str))
        return 0
    res = run()
    print(json.dumps({"state": res["state"], "verdict": res["verdict"],
                      "controls_ok": res["controls_ok"], "seconds": res["seconds"]},
                     indent=1, default=str))
    out = Path(a.out) if a.out else LEDGERS / "E15_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
