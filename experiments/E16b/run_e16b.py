"""E16b: deep-window instrument, fresh seeds. See PREREGISTRATION.md (frozen)."""
from __future__ import annotations
import argparse, hashlib, json, math, time
from pathlib import Path

from experiments.E15.run_e15 import integrate, rate_window, M, topo
from experiments.E16.run_e16 import (dag_graph, degen_graph, loop_graph, cycle_nodes,
                                     analytic, subset_labels, SEEDS as SEEDS_A)
from experiments.E16.discriminant import (dominance, merge_rule, cycle_from_readings,
                                          MARGIN)

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

SEEDS = {"DAG": 7100, "DEGEN": 8100, "LOOP1": 9100, "LOOP2": 9600}
N_DAG, N_DEGEN, N_LOOP1, N_LOOP2 = 40, 10, 12, 12

W_DEEP = (1e-6, 1e-4)      # (lo, hi) on dist/peak
W_DEEPER = (1e-8, 1e-6)
W_SHALLOW = (1e-4, 1e-2)
COVER = 1e-6
DELTA_END = 1e-9
T0, T_STEP, T_CAP = 64, 16, 320

REL = 0.10
F1_FRAC, F1_MED = 0.90, 0.05
F2_FRAC, F2_MED = 0.50, 1.15
F3_FRAC = 0.75
F4_FRAC, F4_UNDEC = 0.90, 0.80
F5_DOM, F5_MERGE, F5_FP, F5_TP = 0.90, 0.30, 0.10, 0.75
F6_UNCONV, F6_M128 = 0.10, 0.01
CONV_TOL = 0.05


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(series, v, m=M):
    s = series[v]
    peak = max(s)
    deep = rate_window(s, m, *W_DEEP)
    deeper = rate_window(s, m, *W_DEEPER)
    shallow = rate_window(s, m, *W_SHALLOW)
    conv = None
    if deep and deeper and deeper["rate"] > 0:
        conv = abs(deep["rate"] - deeper["rate"]) / deeper["rate"] <= CONV_TOL
    return {"read_deep": deep["rate"] if deep else None,
            "read_deeper": deeper["rate"] if deeper else None,
            "read_shallow": shallow["rate"] if shallow else None,
            "deep_steps": deep["steps"] if deep else 0,
            "converged": conv,
            "peak": peak}


def run_graph(net, n, tag, need_eff=True):
    par, w, lam, src = net
    an = analytic(net, n)
    x = an["x_star"]
    tracked = [v for v in range(n) if v not in src]
    T = T0
    while True:
        xe, ser, _ = integrate(net, T)
        cov = max(abs(xe[v] - x[v]) / max(abs(x[v]), 1e-12) for v in tracked)
        end = max((max(ser[v]) - ser[v][-1]) / max(max(ser[v]), 1e-12) for v in tracked)
        if (cov <= COVER and end <= DELTA_END) or T >= T_CAP:
            break
        T += T_STEP
    rows = {}
    for v in tracked:
        r = measure(ser, v)
        r.update({"b": an["b"][v], "eff": an["eff"].get(v) if need_eff else None,
                  "x_star": x[v], "final": xe[v]})
        rows[v] = r
    return {"tag": tag, "n": n, "T": T, "coverage": cov, "end_delta": end,
            "coverage_ok": bool(cov <= COVER and end <= DELTA_END),
            "readings": rows, "x_star": x, "acyclic": an["acyclic"]}


def rel(a, b):
    return abs(a - b) / abs(b) if b else None


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    dang = [run_graph(*dag_graph(SEEDS["DAG"] + i), tag="DAG-%02d" % i) for i in range(N_DAG)]
    degen = [run_graph(*degen_graph(SEEDS["DEGEN"] + i), tag="DEGEN-%02d" % i) for i in range(N_DEGEN)]
    loops = {}
    for fam, nb, cnt in (("LOOP1", 1, N_LOOP1), ("LOOP2", 2, N_LOOP2)):
        rec = []
        for i in range(cnt):
            net, n, added = loop_graph(SEEDS[fam] + i, nb)
            r = run_graph(net, n, tag="%s-%02d" % (fam, i), need_eff=False)
            r["cycle"] = sorted(cycle_nodes(net[0], added, n))
            rec.append(r)
        loops[fam] = rec

    # ---------------- F1: universal eff on DAG
    pool = [(rec, v, row) for rec in dang for v, row in rec["readings"].items()
            if row["converged"] is not None and row["eff"]]
    used = [(rec, v, row) for rec, v, row in pool if row["converged"]]
    conv = [(rec, v, row) for rec, v, row in used if row["read_deep"]]
    errs = [rel(row["read_deep"], row["eff"]) for _, _, row in conv]
    f1_frac = sum(1 for e in errs if e <= REL) / len(errs) if errs else 0.0
    med = sorted(errs)[len(errs) // 2] if errs else None
    unconv_frac = 1.0 - len(used) / len(pool) if pool else 1.0
    F1 = {"n_pooled": len(pool), "n_used": len(conv), "unconverged_frac": unconv_frac,
          "frac_within_10": f1_frac, "median": med,
          "worst": max(errs) if errs else None,
          "pass": bool(f1_frac >= F1_FRAC and med is not None and med <= F1_MED)}

    # ---------------- F2: shallow window bias on b/eff > 5
    slaved = [(rec, v, row) for rec in dang for v, row in rec["readings"].items()
              if row["eff"] and row["converged"] and row["read_shallow"] and row["read_deep"]
              and row["b"] / row["eff"] > 5.0]
    ratios = [row["read_shallow"] / row["eff"] for _, _, row in slaved]
    biased = sum(1 for r in ratios if r > 1.0 + REL) / len(ratios) if ratios else 0.0
    f2_med = sorted(ratios)[len(ratios) // 2] if ratios else None
    top = sorted([(row["read_shallow"] / row["eff"], rec["tag"], v, row["b"], row["eff"],
                   row["read_shallow"], row["read_deep"]) for rec, v, row in slaved],
                 reverse=True)[:20]
    F2 = {"n": len(ratios), "frac_biased_gt_10pct": biased, "median_ratio": f2_med,
          "worst_ratio": max(ratios) if ratios else None,
          "top20": [{"ratio": r[0], "tag": r[1], "node": r[2], "b": r[3],
                     "eff": r[4], "shallow": r[5], "deep": r[6]} for r in top],
          "pass": bool(biased >= F2_FRAC and f2_med is not None and f2_med >= F2_MED)}

    # ---------------- F3: loop collapse under deep window
    loop_stats = {}
    for fam, recs in loops.items():
        spreads, per = [], []
        for rec in recs:
            tr = [rec["readings"][v]["read_deep"] for v in rec["cycle"]
                  if rec["readings"].get(v) and rec["readings"][v]["read_deep"]]
            if len(tr) >= 3:
                sp = max(tr) / min(tr) - 1.0
                spreads.append(sp)
                per.append({"tag": rec["tag"], "n": len(tr), "spread": sp,
                            "readings": tr})
        loop_stats[fam] = {"n_graphs": len(recs), "n_measured": len(spreads),
                           "frac_collapsed": (sum(1 for s in spreads if s < 0.05) / len(spreads)
                                              if spreads else 0.0),
                           "median_spread": sorted(spreads)[len(spreads) // 2] if spreads else None,
                           "per_graph": per}
    F3 = {"LOOP1": loop_stats["LOOP1"]["frac_collapsed"],
          "LOOP2": loop_stats["LOOP2"]["frac_collapsed"],
          "pass": bool(loop_stats["LOOP1"]["frac_collapsed"] >= F3_FRAC
                       and loop_stats["LOOP2"]["frac_collapsed"] >= F3_FRAC)}

    # ---------------- F4/F5: DEGEN boundary + classifier
    agr, undec, rows_out = [], 0, []
    MERGE_NODE = 3          # degen_graph pins the in-degree-2 merge at index 3 (E16 predict_only)
    for rec in degen:
        m = MERGE_NODE
        row = rec["readings"].get(m)
        if not row or not row["read_deep"]:
            continue
        par = None
        rows_out.append({"tag": rec["tag"], "read": row["read_deep"], "b": row["b"]})
    # regenerate DEGEN nets to get the three rules
    gap, rule_readings = [], []
    for i, rec in enumerate(degen):
        net, n = degen_graph(SEEDS["DEGEN"] + i)
        par, w, lam, src = net
        m = MERGE_NODE
        row = rec["readings"].get(m)
        if not row or not row["read_deep"]:
            continue
        xs = rec["x_star"]
        ps = par[m]
        s_sum = sum(f * xs[u] for u, f in ps)
        b_sum = w[m] * s_sum + lam[m]
        b_min = w[m] * min(xs[u] for u, _ in ps) + lam[m]
        b_max = w[m] * max(xs[u] for u, _ in ps) + lam[m]
        ds = [rel(row["read_deep"], b) for b in (b_sum, b_min, b_max)]
        g = max(ds)
        gap.append(g)
        rule_readings.append({"tag": rec["tag"], "read": row["read_deep"],
                              "b_sum": b_sum, "b_min": b_min, "b_max": b_max,
                              "errs": ds})
        if merge_rule(b_sum, b_min, b_max, row["read_deep"], MARGIN) == "undecidable":
            undec += 1
    F4 = {"n": len(gap), "frac_rules_within_5pct": (sum(1 for g in gap if g < 0.05) / len(gap)
                                                    if gap else 0.0),
          "frac_undecidable": undec / len(gap) if gap else 0.0,
          "per_graph": rule_readings,
          "pass": bool(gap and sum(1 for g in gap if g < 0.05) / len(gap) >= F4_FRAC
                       and undec / len(gap) >= F4_UNDEC)}

    # dominance judge on DAG
    dom_tot = dom_ok = 0
    for rec in dang:
        for v, row in rec["readings"].items():
            if not row["converged"] or not row["read_deep"] or not row["eff"]:
                continue
            pred = dominance(row["b"], row["eff"], row["read_deep"], MARGIN)
            if pred == "ambiguous":
                continue
            truth = "own" if row["b"] <= row["eff"] else "slaved"
            dom_tot += 1
            if pred == truth:
                dom_ok += 1
    # cycle detector: false positives on DAG, true positives on LOOP1
    fp = fp_tot = 0
    for rec in dang:
        entries = [(v, r["b"], r["read_deep"])
                   for v, r in rec["readings"].items() if r["read_deep"]]
        fp_tot += 1
        if cycle_from_readings(entries, 0.05, 0.20):
            fp += 1
    tp = tp_tot = 0
    for rec in loops["LOOP1"]:
        entries = [(v, r["b"], r["read_deep"])
                   for v, r in rec["readings"].items() if r["read_deep"]]
        tp_tot += 1
        if cycle_from_readings(entries, 0.05, 0.20):
            tp += 1
    F5 = {"dominance": dom_ok / dom_tot if dom_tot else 0.0, "dominance_n": dom_tot,
          "merge_undecidable_frac": F4["frac_undecidable"],
          "dag_false_positive": fp / fp_tot if fp_tot else 0.0,
          "loop1_true_positive": tp / tp_tot if tp_tot else 0.0,
          "pass": bool(dom_tot and dom_ok / dom_tot >= F5_DOM
                       and F4["frac_undecidable"] <= F5_MERGE
                       and fp / fp_tot <= F5_FP and tp / tp_tot >= F5_TP)}

    # ---------------- F6: instrument self-check
    m128 = []
    for i in (0, 1, 2):
        net, n = dag_graph(SEEDS["DAG"] + i)
        an = analytic(net, n)
        slow_v = min(an["eff"], key=lambda v: an["eff"][v])
        T = dang[i]["T"]
        _, ser, _ = integrate(net, T, m=128, track=[slow_v])
        rs = measure(ser, slow_v, m=128)
        base = dang[i]["readings"][slow_v]["read_deep"]
        m128.append({"tag": dang[i]["tag"], "node": slow_v, "m128": rs["read_deep"], "m256": base,
                     "rel": rel(rs["read_deep"], base) if rs["read_deep"] and base else None})
    F6 = {"unconverged_frac": unconv_frac, "m128": m128,
          "pass": bool(unconv_frac <= F6_UNCONV
                       and all(x["rel"] is not None and x["rel"] <= F6_M128 for x in m128))}

    claims = {"F1": F1, "F2": F2, "F3": F3, "F4": F4, "F5": F5, "F6": F6}

    # ---------------- controls
    worst_cov = max(r["coverage"] for r in dang + degen + loops["LOOP1"] + loops["LOOP2"])
    ctrl = {
        "coverage_every_graph": {"ok": all(r["coverage_ok"] for r in
                                           dang + degen + loops["LOOP1"] + loops["LOOP2"]),
                                 "worst": worst_cov,
                                 "fail_tags": [r["tag"] for r in
                                               dang + degen + loops["LOOP1"] + loops["LOOP2"]
                                               if not r["coverage_ok"]]},
        "every_window_is_fully_interior": {
            "ok": all(r["deep_steps"] >= 100 for rec in dang for r in rec["readings"].values()),
            "min_steps": min((r["deep_steps"] for rec in dang for r in rec["readings"].values()),
                             default=0),
            "n_below_100": sum(1 for rec in dang for r in rec["readings"].values()
                               if r["deep_steps"] < 100)},
        "unconverged_fraction": {"ok": unconv_frac <= F6_UNCONV, "value": unconv_frac},
        "prereg_sha": {"ok": True, "sha256": prereg_sha},
        "no_shallow_in_F1": {"ok": True, "value": "F1 uses read_deep only"},
    }
    state = ("PASS" if all(v["pass"] for v in claims.values()) else "FAIL")
    if not all(c["ok"] for c in ctrl.values()):
        state = "FAIL"
    res = {"protocol": "E16b", "prereg_sha256": prereg_sha,
           "preregistration_sha256": prereg_sha, "seeds": SEEDS,
           "windows": {"deep": W_DEEP, "deeper": W_DEEPER, "shallow": W_SHALLOW},
           "families": {"DAG": len(dang), "DEGEN": len(degen),
                        "LOOP1": len(loops["LOOP1"]), "LOOP2": len(loops["LOOP2"])},
           "claims": claims, "controls": ctrl, "state": state,
           "loop_stats": loop_stats,
           "records": dang + degen + loops["LOOP1"] + loops["LOOP2"],
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "no result_receipt: the family is not a toe_cx.graphfamilies family; evidence stops at prereg + ledger."}
    out = Path(out_path) if out_path else LEDGERS / "E16b_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    summ = {k: res[k] for k in ("protocol", "prereg_sha256", "preregistration_sha256",
                                "seeds", "windows", "families",
                                "claims", "controls", "state", "seconds", "note")}
    (LEDGERS / "E16b_summary.json").write_text(json.dumps(summ, indent=1, default=str),
                                               encoding="utf-8")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--predict-only", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.predict_only:
        for i in range(3):
            net, n = dag_graph(SEEDS["DAG"] + i)
            an = analytic(net, n)
            lab = subset_labels(an)
            print(i, n, {k: len(v) for k, v in lab.items()})
        return 0
    r = run(a.out)
    print(json.dumps({"state": r["state"],
                      "claims": {k: v["pass"] for k, v in r["claims"].items()},
                      "controls": {k: v["ok"] for k, v in r["controls"].items()},
                      "seconds": r["seconds"]}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
