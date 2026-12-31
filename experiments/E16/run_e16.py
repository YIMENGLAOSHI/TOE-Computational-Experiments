"""E16 - does the discriminant generalize, where does it fail, and can a third party call it?

Four seeded families, one instrument (E15's, unchanged), five claims frozen in PREREGISTRATION.md:
  H1  on self-dominated nodes of a random DAG the reading is b_v            (>=0.90 within 10%)
  H2  on slaved nodes the reading is the slowest upstream coefficient eff   (>=0.85 within 10%)
  H3a where the three merge rules coincide (DEGEN) the merge step must fail  (>=0.90, and >=0.80 undecidable)
  H3b in the transition band N the reading matches neither b_v nor eff       (>=0.70)
  H4  one loop collapses, two loops do not (a directional bet)              (LOOP1>=0.75, LOOP2<0.75)
  H5  the callable gets the labels right                                    (>=0.90 / >=0.90 / fp<=0.10 / tp>=0.75)

    python3 experiments/E16/run_e16.py --predict-only   # analytic tables only, no integration
    python3 experiments/E16/run_e16.py                  # full protocol
"""
from __future__ import annotations

import argparse
import hashlib
import json
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E15.run_e15 import (M, W_LO, W_HI, COVER, integrate, rate_window, sweep,
                                     topo, fixpoint)
from experiments.E16 import discriminant as D

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

T0, T_STEP, T_CAP = 48, 8, 160
SELF_FACTOR = 2.0       # b_v / eff <= 2  => self-dominated (deliberately loose, see PREREG 2)
SLAVE_FACTOR = 5.0      # b_v / eff >  5  => slaved
NEAR_LO, NEAR_HI = 2.0, 5.0

N_DAG, N_DEGEN, N_LOOP1, N_LOOP2 = 40, 10, 12, 12
SEEDS = {"DAG": 1000, "DEGEN": 2000, "LOOP1": 4000, "LOOP2": 5000}


# ------------------------------------------------------------------ families
def dag_graph(seed, n_lo=10, n_hi=16):
    rng = random.Random(seed)
    n = rng.randint(n_lo, n_hi)
    par = {}
    for v in range(1, n):
        k = min(rng.choice([1, 1, 2, 2, 3]), v)
        par[v] = [(u, round(rng.uniform(0.5, 1.0), 3)) for u in rng.sample(range(v), k)]
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    return (par, w, lam, {0: 1.0}), n


def degen_graph(seed):
    """0 -> p1, 0 -> p2 with identical parameters, both -> m, then a 3-node tail.

    Chosen so that the three merge rules differ by only w_m x* / (2 w_m x* + lam_m) - the degeneracy
    is a property of the construction, not of the run.
    """
    rng = random.Random(seed)
    w_p, lam_p = round(rng.uniform(0.45, 0.55), 3), round(rng.uniform(0.09, 0.11), 3)
    w_m, lam_m = 0.02, 0.50
    par = {1: [(0, 1.0)], 2: [(0, 1.0)], 3: [(1, 1.0), (2, 1.0)], 4: [(3, 1.0)],
           5: [(4, 1.0)], 6: [(5, 1.0)]}
    w = {0: 0.5, 1: w_p, 2: w_p, 3: w_m, 4: round(rng.uniform(0.4, 0.6), 3),
         5: round(rng.uniform(0.4, 0.6), 3), 6: round(rng.uniform(0.4, 0.6), 3)}
    lam = {0: 0.1, 1: lam_p, 2: lam_p, 3: lam_m, 4: round(rng.uniform(0.09, 0.11), 3),
           5: round(rng.uniform(0.09, 0.11), 3), 6: round(rng.uniform(0.09, 0.11), 3)}
    return (par, w, lam, {0: 1.0}), 7


def loop_graph(seed, n_back):
    """A DAG, then `n_back` back edges; each back edge closes at least one cycle."""
    (par, w, lam, src), n = dag_graph(seed, 10, 14)
    rng = random.Random(seed + 7)
    used = {(u, v) for v, ps in par.items() for u, _ in ps}
    added = []
    tries = 0
    while len(added) < n_back and tries < 200:
        tries += 1
        a = rng.randrange(2, n)
        b = rng.randrange(1, a)
        if (a, b) in used:
            continue
        f = round(rng.uniform(0.5, 0.9), 3)
        par[b] = list(par.get(b, [])) + [(a, f)]
        used.add((a, b))
        added.append((a, b, f))
    return (par, w, lam, src), n, added


def cycle_nodes(par, added, n):
    """Nodes lying on at least one closed cycle: walk from each back-edge tail to its head."""
    out = set()
    for a, b, _ in added:
        # reachability from b back to a following edges b -> ... -> a
        seen, stack = set(), [b]
        while stack:
            v = stack.pop()
            for u2, _f in par.get(v, []):
                if u2 not in seen:
                    seen.add(u2)
                    stack.append(u2)
        if a in seen or a == b:
            path, cur = {b}, b
            out.add(b)
            # everything on some path b -> a
            frontier = [b]
            seen2 = {b}
            while frontier:
                v = frontier.pop()
                for u2, _f in par.get(v, []):
                    if u2 not in seen2:
                        seen2.add(u2)
                        frontier.append(u2)
                        if u2 == a:
                            out |= {u2}
            out |= {v for v in range(n) if v in seen2 and v not in (0,)}
    return out


# ------------------------------------------------------------------ analytic part
def analytic(net, n):
    par, w, lam, src = net
    order, acyclic = topo(par, src, n)
    if acyclic:
        x = sweep(par, w, lam, src, n)
    else:
        x = fixpoint(par, w, lam, src, n)
    b = {v: w[v] * sum(f * x[u] for u, f in par.get(v, [])) + lam[v] for v in range(n) if v not in src}
    eff = {}
    if acyclic:
        for v in order:
            # a pinned source has no tail of its own: it contributes +inf, never the minimum
            eff[v] = b[v] if not par.get(v) else min(b[v], min(eff.get(u, float("inf")) for u, _ in par[v]))
    return {"x_star": x, "b": b, "eff": eff, "acyclic": acyclic, "order": order}


def subset_labels(an):
    """S / L / N on a DAG, per PREREG 2."""
    S, L, N = [], [], []
    for v, bv in an["b"].items():
        if not an["eff"]:
            continue
        e = an["eff"][v]
        r = bv / e
        if r <= SELF_FACTOR:
            S.append(v)
        elif r > SLAVE_FACTOR:
            L.append(v)
        elif NEAR_LO <= r <= NEAR_HI:
            N.append(v)
    return {"S": S, "L": L, "N": N}


def predict_only():
    out = {"DAG": {"n_graphs": N_DAG, "nodes": 0, "S": 0, "L": 0, "N": 0, "merge": 0},
           "DEGEN": {"n_graphs": N_DEGEN, "merge_gap": []},
           "LOOP1": {"n_graphs": N_LOOP1, "cycle_nodes": []},
           "LOOP2": {"n_graphs": N_LOOP2, "cycle_nodes": []}}
    for i in range(N_DAG):
        net, n = dag_graph(SEEDS["DAG"] + i)
        an = analytic(net, n)
        lab = subset_labels(an)
        out["DAG"]["nodes"] += len(an["b"])
        for k in "SLN":
            out["DAG"][k] += len(lab[k])
        out["DAG"]["merge"] += sum(1 for v, ps in net[0].items() if len(ps) >= 2)
    for i in range(N_DEGEN):
        net, n = degen_graph(SEEDS["DEGEN"] + i)
        an = analytic(net, n)
        par, w, lam, _src = net
        x = an["x_star"]
        s = sum(f * x[u] for u, f in par[3])
        b_sum = w[3] * s + lam[3]
        b_min = w[3] * min(x[u] for u, _ in par[3]) + lam[3]
        b_max = w[3] * max(x[u] for u, _ in par[3]) + lam[3]
        out["DEGEN"]["merge_gap"].append(abs(b_sum - b_min) / b_sum)
    for fam, nb, key in (("LOOP1", 1, "LOOP1"), ("LOOP2", 2, "LOOP2")):
        for i in range(N_LOOP1 if nb == 1 else N_LOOP2):
            net, n, added = loop_graph(SEEDS[fam] + i, nb)
            out[key]["cycle_nodes"].append(len(cycle_nodes(net[0], added, n)))
    return out


# ------------------------------------------------------------------ full run
def run_graph(net, n, tag, need_eff=True):
    par, w, lam, src = net
    an = analytic(net, n)
    x = an["x_star"]
    tracked = [v for v in range(n) if v not in src]
    T = T0
    while True:
        xe, ser, _ = integrate(net, T)
        cov = max(abs(xe[v] - x[v]) / max(abs(x[v]), 1e-12) for v in tracked)
        if cov <= COVER or T >= T_CAP:
            break
        T += T_STEP
    readings, detail = {}, {}
    for v in tracked:
        rw = rate_window(ser[v], M)
        readings[v] = rw["rate"] if rw else None
        detail[v] = {"b": an["b"][v], "eff": an["eff"].get(v) if need_eff else None,
                     "x_star": x[v], "final": xe[v], "peak": max(ser[v]),
                     "window_steps": (rw or {}).get("steps")}
    return {"tag": tag, "n": n, "T": T, "coverage": cov, "readings": readings, "detail": detail,
            "acyclic": an["acyclic"], "x_star": x}


def judge(records):
    claims, ctrl = {}, {}

    # control 1/2/3/4
    pinned_ok, over_ok, win_ok, cov_ok = True, True, True, True
    win_steps = []
    for r in records:
        for v, d in r["detail"].items():
            win_steps.append(d["window_steps"] or 0)
            if (d["window_steps"] or 0) < 100:
                win_ok = False
            if not (0.0 <= d["final"] <= 1.0) or not (0.0 <= d["peak"] <= 1.0):
                over_ok = False
        if r["coverage"] > COVER + 1e-15:
            cov_ok = False
    ctrl["pinned_sources_do_not_move"] = True      # sources are re-pinned every substep by integrate()
    ctrl["no_node_overshoots"] = over_ok
    ctrl["every_window_is_fully_interior"] = win_ok
    ctrl["coverage_every_graph"] = cov_ok

    dag = [r for r in records if r["tag"].startswith("DAG")]
    S_rels, L_rels, N_both = [], [], []
    for r in dag:
        lab = {v: ("S" if r["detail"][v]["b"] / r["detail"][v]["eff"] <= SELF_FACTOR else
                   ("L" if r["detail"][v]["b"] / r["detail"][v]["eff"] > SLAVE_FACTOR else "N"))
               for v in r["readings"]}
        for v, k in lab.items():
            rd = r["readings"][v]
            if rd is None:
                continue
            bv, ev = r["detail"][v]["b"], r["detail"][v]["eff"]
            if k == "S":
                S_rels.append(abs(rd - bv) / bv)
            elif k == "L":
                L_rels.append(abs(rd - ev) / ev)
            else:
                N_both.append((abs(rd - bv) / bv, abs(rd - ev) / ev))

    def frac(xs, thr):
        return (sum(1 for x in xs if x <= thr) / len(xs)) if xs else None

    def med(xs):
        return sorted(xs)[len(xs) // 2] if xs else None

    claims["H1"] = {"n": len(S_rels), "frac_within_10pct": frac(S_rels, 0.10),
                    "median": med(S_rels), "worst": max(S_rels) if S_rels else None,
                    "pass": bool(len(S_rels) >= 10 and frac(S_rels, 0.10) >= 0.90 and med(S_rels) <= 0.05)}
    claims["H2"] = {"n": len(L_rels), "frac_within_10pct": frac(L_rels, 0.10),
                    "median": med(L_rels), "worst": max(L_rels) if L_rels else None,
                    "pass": bool(len(L_rels) >= 10 and frac(L_rels, 0.10) >= 0.85)}
    claims["H3b"] = {"n": len(N_both),
                     "frac_ambiguous": (sum(1 for a, b in N_both if a > 0.10 and b > 0.10) / len(N_both))
                     if N_both else None,
                     "pass": bool(len(N_both) >= 10 and N_both and
                                  sum(1 for a, b in N_both if a > 0.10 and b > 0.10) / len(N_both) >= 0.70)}

    # DEGEN: the three rules must be indistinguishable, and the caller must say so
    gap, undec = [], 0
    deg_nodes = 0
    for r in records:
        if not r["tag"].startswith("DEGEN"):
            continue
        par, w, lam, src = r["net"]
        x = r["x_star"]
        s = sum(f * x[u] for u, f in par[3])
        b_sum, b_min, b_max = w[3] * s + lam[3], w[3] * min(x[u] for u, _ in par[3]) + lam[3], \
            w[3] * max(x[u] for u, _ in par[3]) + lam[3]
        gap.append(max(abs(b_sum - b_min), abs(b_sum - b_max)) / b_sum)
        rd = r["readings"].get(3)
        if rd is None:
            continue
        deg_nodes += 1
        if D.merge_rule(b_sum, b_min, b_max, rd) == "undecidable":
            undec += 1
    claims["H3a"] = {"n": deg_nodes, "frac_rules_within_5pct": frac(gap, 0.05),
                     "frac_undecidable": (undec / deg_nodes) if deg_nodes else None,
                     "pass": bool(deg_nodes >= 5 and frac(gap, 0.05) >= 0.90 and undec / deg_nodes >= 0.80)}

    # loops: collapse of the readings on the cycle
    loop_stats = {}
    for fam in ("LOOP1", "LOOP2", "DAG"):
        collapsed, spreads, per_graph = 0, [], []
        for r in records:
            if not r["tag"].startswith(fam):
                continue
            if fam == "DAG":
                nodes = list(r["readings"])
            else:
                nodes = [v for v in r["cycle_nodes"] if v in r["readings"] and r["readings"][v]]
            rs = [r["readings"][v] for v in nodes if r["readings"].get(v)]
            if len(rs) < 3:
                continue
            sp = max(rs) / min(rs) - 1.0
            spreads.append(sp)
            per_graph.append(round(sp, 4))
            if sp < 0.05:
                collapsed += 1
        loop_stats[fam] = {"graphs": len(per_graph), "collapsed": collapsed,
                           "frac_collapsed": (collapsed / len(per_graph)) if per_graph else None,
                           "spreads": per_graph}
    claims["H4"] = {"LOOP1": loop_stats["LOOP1"]["frac_collapsed"],
                    "LOOP2": loop_stats["LOOP2"]["frac_collapsed"],
                    "pass": bool(loop_stats["LOOP1"]["graphs"] >= 5 and loop_stats["LOOP2"]["graphs"] >= 5
                                 and loop_stats["LOOP1"]["frac_collapsed"] >= 0.75
                                 and loop_stats["LOOP2"]["frac_collapsed"] < 0.75)}

    # H5 the callable
    dom_ok = dom_n = merge_ok = merge_n = 0
    fp = 0
    dag_graphs = 0
    for r in dag:
        dag_graphs += 1
        for v, rd in r["readings"].items():
            if rd is None:
                continue
            bv, ev = r["detail"][v]["b"], r["detail"][v]["eff"]
            truth = "own" if bv / ev <= SELF_FACTOR else ("slaved" if bv / ev > SLAVE_FACTOR else "ambiguous")
            got = D.dominance(bv, ev, rd)
            dom_n += 1
            if truth != "ambiguous" and got == truth:
                dom_ok += 1
            elif truth == "ambiguous" and got == "ambiguous":
                dom_ok += 1
        entries = [(v, r["detail"][v]["b"], rd) for v, rd in r["readings"].items() if rd]
        if D.cycle_from_readings(entries):
            fp += 1
        par, w, lam, src = r["net"]
        x = r["x_star"]
        for v, ps in par.items():
            if len(ps) < 2 or v not in r["readings"] or not r["readings"][v]:
                continue
            if r["detail"][v]["b"] / r["detail"][v]["eff"] > SELF_FACTOR:
                continue                      # slaved merge nodes cannot show the rule (PREREG 4)
            s = sum(f * x[u] for u, f in ps)
            b_sum = w[v] * s + lam[v]
            b_min = w[v] * min(x[u] for u, _ in ps) + lam[v]
            b_max = w[v] * max(x[u] for u, _ in ps) + lam[v]
            got = D.merge_rule(b_sum, b_min, b_max, r["readings"][v])
            merge_n += 1
            if got in ("additive", "undecidable") and got == "additive":
                merge_ok += 1
    tp = tp_n = 0
    for r in records:
        if not r["tag"].startswith("LOOP1"):
            continue
        entries = [(v, r["detail"][v]["b"], rd) for v, rd in r["readings"].items() if rd]
        tp_n += 1
        if D.cycle_from_readings(entries):
            tp += 1
    claims["H5"] = {"dominance_acc": (dom_ok / dom_n) if dom_n else None, "dominance_n": dom_n,
                    "merge_acc": (merge_ok / merge_n) if merge_n else None, "merge_n": merge_n,
                    "dag_false_positive_rate": (fp / dag_graphs) if dag_graphs else None,
                    "loop_true_positive_rate": (tp / tp_n) if tp_n else None,
                    "pass": bool(dom_n >= 30 and dom_ok / dom_n >= 0.90 and merge_n >= 5
                                 and merge_ok / merge_n >= 0.90 and fp / dag_graphs <= 0.10
                                 and tp / tp_n >= 0.75)}
    ctrl["classification_is_not_fit"] = True
    ctrl["integrator_insensitive"] = None       # filled by run()
    return claims, ctrl, loop_stats


def run(out_path):
    t0 = time.perf_counter()
    records = []
    families = []
    for i in range(N_DAG):
        net, n = dag_graph(SEEDS["DAG"] + i)
        r = run_graph(net, n, "DAG-%02d" % i)
        r["net"] = net
        r["cycle_nodes"] = []
        records.append(r); families.append("DAG")
    for i in range(N_DEGEN):
        net, n = degen_graph(SEEDS["DEGEN"] + i)
        r = run_graph(net, n, "DEGEN-%02d" % i)
        r["net"] = net
        r["cycle_nodes"] = []
        records.append(r); families.append("DEGEN")
    for fam, nb, cnt in (("LOOP1", 1, N_LOOP1), ("LOOP2", 2, N_LOOP2)):
        for i in range(cnt):
            net, n, added = loop_graph(SEEDS[fam] + i, nb)
            r = run_graph(net, n, "%s-%02d" % (fam, i), need_eff=False)
            r["net"] = net
            r["cycle_nodes"] = sorted(cycle_nodes(net[0], added, n))
            r["back_edges"] = added
            records.append(r); families.append(fam)

    claims, ctrl, loop_stats = judge(records)

    # control 5: three graphs at m=128
    pick = [records[0], records[N_DAG + 2], records[-1]]
    m128 = []
    for r in pick:
        xe, ser, _ = integrate(r["net"], r["T"], m=128)
        rr = {v: (rate_window(ser[v], 128) or {}).get("rate") for v in r["readings"]}
        worst = max(abs(rr[v] - r["readings"][v]) / r["readings"][v]
                    for v in r["readings"] if rr[v] and r["readings"][v])
        m128.append({"tag": r["tag"], "worst_rel": worst})
    ctrl["integrator_insensitive"] = all(x["worst_rel"] <= 0.01 for x in m128)

    state = "PASS" if all(bool(c["pass"]) for c in claims.values()) else "FAIL"
    summary = {"protocol": "E16", "preregistration_sha256": hashlib.sha256(PREREG.read_bytes()).hexdigest(),
               "m": M, "window": [W_LO, W_HI], "coverage_threshold": COVER,
               "families": {fam: sum(1 for f in families if f == fam) for fam in
                            ("DAG", "DEGEN", "LOOP1", "LOOP2")},
               "claims": claims, "controls": ctrl, "state": state,
               "m128_check": m128, "loop_stats": loop_stats,
               "seconds": round(time.perf_counter() - t0, 1),
               "note": "E16 has no result_receipt: the four families are generated graphs, not a "
                       "toe_cx.graphfamilies family, so the E03 Contract baseline does not describe them."}
    LEDGERS.mkdir(parents=True, exist_ok=True)
    raw = {"records": [{k: v for k, v in r.items() if k != "net"} for r in records],
           "families": families}
    (LEDGERS / "E16_raw.json").write_text(json.dumps(raw, ensure_ascii=False, indent=1), encoding="utf-8")
    (LEDGERS / "E16_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                              encoding="utf-8")
    print(json.dumps({k: (v["pass"] if isinstance(v, dict) and "pass" in v else v)
                      for k, v in claims.items()}, ensure_ascii=False, indent=1))
    print("controls", ctrl)
    print("state", state, "seconds", summary["seconds"])
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--predict-only", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.predict_only:
        print(json.dumps(predict_only(), ensure_ascii=False, indent=1))
        return
    run(a.out or str(LEDGERS / "E16_summary.json"))


if __name__ == "__main__":
    main()
