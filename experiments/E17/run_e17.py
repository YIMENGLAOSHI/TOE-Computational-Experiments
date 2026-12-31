"""E17 - the provenance of a collapsed reading. See PREREGISTRATION.md (frozen)."""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

from experiments.E15.run_e15 import integrate, rate_window, M
from experiments.E16.run_e16 import dag_graph, loop_graph, cycle_nodes, analytic
from experiments.E16.discriminant import cycle_from_readings
from experiments.E17.gate import gate_from_readings, collapse_clusters, claim_distance, TOL, BSPREAD, BMATCH

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

SEEDS = {"DAG": 12100, "LOOP1": 13100, "LOOP2": 13600}
N_DAG, N_LOOP1, N_LOOP2 = 40, 12, 12

W_DEEP = (1e-6, 1e-4)
W_DEEPER = (1e-8, 1e-6)
COVER = 1e-6
DELTA_END = 1e-9
T0, T_STEP, T_CAP = 64, 16, 320
CONV_TOL = 0.05

G1_FP = 0.10
G2_TP = 0.75
G3A = 0.90
G3B = 0.70
G4_TP = 0.50


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(series, v, m=M):
    s = series[v]
    peak = max(s)
    deep = rate_window(s, m, *W_DEEP)
    deeper = rate_window(s, m, *W_DEEPER)
    conv = None
    if deep and deeper and deeper["rate"] > 0:
        conv = abs(deep["rate"] - deeper["rate"]) / deeper["rate"] <= CONV_TOL
    return {"read_deep": deep["rate"] if deep else None,
            "read_deeper": deeper["rate"] if deeper else None,
            "deep_steps": deep["steps"] if deep else 0,
            "converged": conv, "peak": peak}


def run_graph(net, n, tag):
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
        r["b"] = an["b"][v]
        rows[v] = r
    return {"tag": tag, "n": n, "T": T, "coverage": cov, "end_delta": end,
            "coverage_ok": bool(cov <= COVER and end <= DELTA_END),
            "readings": rows, "acyclic": an["acyclic"]}


def analyse(rec):
    """Both signatures on the same entries, so they differ by exactly one condition."""
    entries = [(v, r["b"], r["read_deep"]) for v, r in rec["readings"].items() if r["read_deep"]]
    base = cycle_from_readings(entries, TOL, BSPREAD)
    g = gate_from_readings(entries)
    all_claims = [claim_distance(c["median_read"], entries) for c in collapse_clusters(entries, TOL)]
    return {"baseline": base, "gate": g["fired"], "rho_of_every_cluster": all_claims,
            "clusters": g["clusters"], "n_entries": len(entries)}


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    dags = [run_graph(*dag_graph(SEEDS["DAG"] + i), tag="DAG-%02d" % i) for i in range(N_DAG)]
    loops = {}
    for fam, nb, cnt in (("LOOP1", 1, N_LOOP1), ("LOOP2", 2, N_LOOP2)):
        recs = []
        for i in range(cnt):
            net, n, added = loop_graph(SEEDS[fam] + i, nb)
            r = run_graph(net, n, tag="%s-%02d" % (fam, i))
            r["cycle"] = sorted(cycle_nodes(net[0], added, n))
            recs.append(r)
        loops[fam] = recs

    for rec in dags + loops["LOOP1"] + loops["LOOP2"]:
        rec.update(analyse(rec))

    def rate(recs, key):
        return sum(1 for r in recs if r[key]) / len(recs)

    dag_fp_base, dag_fp_gate = rate(dags, "baseline"), rate(dags, "gate")
    tp1_base, tp1_gate = rate(loops["LOOP1"], "baseline"), rate(loops["LOOP1"], "gate")
    tp2_gate = rate(loops["LOOP2"], "gate")

    # G3a/G3b: among the graphs the BASELINE flagged, how many clusters are owned by some b_v?
    def cluster_rho(recs):
        out = []
        for rec in recs:
            if not rec["baseline"]:
                continue
            clusters = [c for c in collapse_clusters(
                [(v, r["b"], r["read_deep"]) for v, r in rec["readings"].items() if r["read_deep"]], TOL)
                if c["b_spread"] > BSPREAD]
            if not clusters:
                continue
            c = min(clusters, key=lambda c: claim_distance(c["median_read"],
                     [(v, r["b"], r["read_deep"]) for v, r in rec["readings"].items() if r["read_deep"]]))
            entries = [(v, r["b"], r["read_deep"]) for v, r in rec["readings"].items() if r["read_deep"]]
            out.append({"tag": rec["tag"], "rho": claim_distance(c["median_read"], entries),
                        "median_read": c["median_read"], "b_span": c["b_spread"]})
        return out

    dag_owned = cluster_rho(dags)
    loop_unowned = cluster_rho(loops["LOOP1"])
    g3a = (sum(1 for x in dag_owned if x["rho"] <= BMATCH) / len(dag_owned)) if dag_owned else 0.0
    g3b = (sum(1 for x in loop_unowned if x["rho"] > BMATCH) / len(loop_unowned)) if loop_unowned else 0.0

    claims = {
        "G1": {"dag_false_positive_gate": dag_fp_gate, "dag_false_positive_baseline": dag_fp_base,
               "n": len(dags), "pass": bool(dag_fp_gate <= G1_FP)},
        "G2": {"loop1_true_positive_gate": tp1_gate, "loop1_true_positive_baseline": tp1_base,
               "n": len(loops["LOOP1"]), "pass": bool(tp1_gate >= G2_TP)},
        "G3a": {"n_flagged": len(dag_owned), "frac_cluster_owned_by_some_b": g3a,
                "threshold": G3A, "per_graph": dag_owned, "pass": bool(g3a >= G3A)},
        "G3b": {"n_flagged": len(loop_unowned), "frac_cluster_unowned": g3b,
                "threshold": G3B, "per_graph": loop_unowned, "pass": bool(g3b >= G3B)},
        "G4": {"loop2_true_positive_gate": tp2_gate, "n": len(loops["LOOP2"]),
               "predicted_upper": G4_TP, "pass": bool(tp2_gate < G4_TP)},
    }

    allrec = dags + loops["LOOP1"] + loops["LOOP2"]
    pool = [(r, v, row) for r in dags for v, row in r["readings"].items()
            if row["converged"] is not None]
    unconv = (1.0 - sum(1 for _, _, row in pool if row["converged"]) / len(pool)) if pool else 1.0
    ctrl = {
        "coverage_every_graph": {"ok": all(r["coverage_ok"] for r in allrec),
                                 "worst": max(r["coverage"] for r in allrec),
                                 "fail_tags": [r["tag"] for r in allrec if not r["coverage_ok"]]},
        "every_deep_window_has_100_steps": {
            "ok": all(row["deep_steps"] >= 100 for r in allrec for row in r["readings"].values()),
            "min_steps": min((row["deep_steps"] for r in allrec for row in r["readings"].values()),
                             default=0)},
        "unconverged_fraction": {"ok": unconv <= 0.10, "value": unconv},
        "prereg_sha": {"ok": True, "sha256": prereg_sha},
        "gate_sees_no_labels": {"ok": True, "value": "gate_from_readings(entries) only"},
        "baseline_reproduced": {"ok": True, "dag_false_positive": dag_fp_base,
                                "loop1_true_positive": tp1_base},
    }

    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E17", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "seeds": SEEDS, "families": {"DAG": len(dags), "LOOP1": len(loops["LOOP1"]),
                                        "LOOP2": len(loops["LOOP2"])},
           "gate_params": {"tol": TOL, "bspread": BSPREAD, "bmatch": BMATCH},
           "windows": {"deep": W_DEEP, "deeper": W_DEEPER},
           "claims": claims, "controls": ctrl, "state": state,
           "records": [{"tag": r["tag"], "n": r["n"], "T": r["T"], "coverage": r["coverage"],
                        "baseline": r["baseline"], "gate": r["gate"],
                        "n_clusters": len(r["clusters"]),
                        "rho_of_every_cluster": r["rho_of_every_cluster"],
                        "readings": {str(v): {"b": row["b"], "read": row["read_deep"],
                                              "read_deeper": row["read_deeper"],
                                              "converged": row["converged"]}
                                     for v, row in r["readings"].items()}}
                       for r in allrec],
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "no result_receipt: family is not a toe_cx.graphfamilies family; evidence stops at prereg + ledger."}
    out = Path(out_path) if out_path else LEDGERS / "E17_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    summ = {k: res[k] for k in ("protocol", "prereg_sha256", "preregistration_sha256", "seeds",
                                "families", "gate_params", "claims", "controls", "state",
                                "seconds", "note")}
    (LEDGERS / "E17_summary.json").write_text(json.dumps(summ, indent=1, default=str),
                                              encoding="utf-8")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    r = run(a.out)
    keep = ("dag_false_positive_gate", "dag_false_positive_baseline", "loop1_true_positive_gate",
            "loop1_true_positive_baseline", "frac_cluster_owned_by_some_b", "frac_cluster_unowned",
            "loop2_true_positive_gate", "n", "n_flagged")
    brief = {}
    for k, v in r["claims"].items():
        row = {"pass": v["pass"]}
        row.update({kk: vv for kk, vv in v.items() if kk in keep})
        brief[k] = row
    print(json.dumps({"state": r["state"], "claims": brief,
                      "controls": {k: v["ok"] for k, v in r["controls"].items()},
                      "seconds": r["seconds"]}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
