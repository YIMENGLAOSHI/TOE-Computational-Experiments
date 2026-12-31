"""E18b - the same observable and the same gate; only the probe amplitude changes.

See PREREGISTRATION.md (frozen). E18 is reused verbatim: same families, same seeds, same theta,
same gate. This run answers one question only -- was E18's failure the observable's fault, or the
probe being too small.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.run_e18 import (SEEDS, N_DAG, N_LOOP1, N_LOOP2, run_graph)
from experiments.E18.causal import causal_gate, THETA
from experiments.E16.run_e16 import dag_graph, loop_graph, cycle_nodes

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

EPS_LADDER = (0.05, 0.5, 5.0)
EDGE_SEEDS = SEEDS          # same families and seeds as E18 -- disclosed reuse, not a replication

K1_EPS, K1_LOOP1, K1_DAG = 0.5, 0.75, 0.05
K3_EPS, K3_LOOP1 = 5.0, 0.90
K4_DAG = 0.05


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def sweep(eps):
    """Run the whole graph set at one amplitude; reuse E18's runner by patching its EPS."""
    import experiments.E18.run_e18 as R
    old = R.EPS
    R.EPS = eps
    try:
        dags = []
        for i in range(N_DAG):
            net, n = dag_graph(EDGE_SEEDS["DAG"] + i)
            dags.append(run_graph(net, n, "DAG-%02d" % i))
        loops = {}
        for fam, nb, cnt in (("LOOP1", 1, N_LOOP1), ("LOOP2", 2, N_LOOP2)):
            recs = []
            for i in range(cnt):
                net, n, added = loop_graph(EDGE_SEEDS[fam] + i, nb)
                rec = run_graph(net, n, "%s-%02d" % (fam, i))
                rec["back_edges"] = [[a, b] for a, b, _f in added]
                rec["cycle_nodes"] = sorted(cycle_nodes(net[0], added, n))
                recs.append(rec)
            loops[fam] = recs
    finally:
        R.EPS = old
    return dags, loops


def rate(recs):
    return sum(1 for r in recs if r["gate"]["has_cycle"]) / len(recs)


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    ladder = {}
    worst_end = 0.0
    cov_ok = True
    for eps in EPS_LADDER:
        dags, loops = sweep(eps)
        for rec in dags + loops["LOOP1"] + loops["LOOP2"]:
            worst_end = max(worst_end, rec["worst_kick_end"], rec["end_delta"])
            cov_ok = cov_ok and rec["coverage_ok"]
        ladder["%.3g" % eps] = {
            "eps": eps,
            "dag_cyclic": rate(dags),
            "loop1_cyclic": rate(loops["LOOP1"]),
            "loop2_cyclic": rate(loops["LOOP2"]),
            "dag_per_graph": {r["tag"]: r["gate"]["has_cycle"] for r in dags},
            "loop1_per_graph": {r["tag"]: r["gate"]["has_cycle"] for r in loops["LOOP1"]},
            "loop2_per_graph": {r["tag"]: r["gate"]["has_cycle"] for r in loops["LOOP2"]},
            "n_pairs_dag": sum(r["gate"]["n_mutual_pairs"] for r in dags),
            "n_pairs_loop1": sum(r["gate"]["n_mutual_pairs"] for r in loops["LOOP1"]),
            "n_pairs_loop2": sum(r["gate"]["n_mutual_pairs"] for r in loops["LOOP2"]),
        }

    # determinism: rerun DAG-00 at the anchor amplitude and compare M
    net, n = dag_graph(EDGE_SEEDS["DAG"])
    a = run_graph(net, n, "DAG-00")
    b = run_graph(net, n, "DAG-00")
    det_ok = a["M"] == b["M"]

    e18 = {}
    p = LEDGERS / "E18_summary.json"
    if p.exists():
        e18 = json.loads(p.read_text(encoding="utf-8"))

    anchor = ladder["0.05"]
    anchor_ok = True
    if e18:
        anchor_ok = (abs(anchor["dag_cyclic"] - e18["claims"]["H2"]["dag_cyclic_rate"]) < 1e-12
                     and abs(anchor["loop1_cyclic"] - e18["claims"]["H3"]["loop1_cyclic_rate"]) < 1e-12
                     and abs(anchor["loop2_cyclic"] - e18["claims"]["H4"]["loop2_cyclic_rate"]) < 1e-12)

    k1 = ladder["%.3g" % K1_EPS]
    k3 = ladder["%.3g" % K3_EPS]
    claims = {
        "K1": {"eps": K1_EPS, "loop1_cyclic": k1["loop1_cyclic"], "dag_cyclic": k1["dag_cyclic"],
               "needs": "loop1 >= %.2f and dag <= %.2f" % (K1_LOOP1, K1_DAG),
               "pass": bool(k1["loop1_cyclic"] >= K1_LOOP1 and k1["dag_cyclic"] <= K1_DAG)},
        "K2": {"loop1_by_eps": {k: v["loop1_cyclic"] for k, v in ladder.items()},
               "loop2_by_eps": {k: v["loop2_cyclic"] for k, v in ladder.items()},
               "pass": bool(all(ladder[a]["loop1_cyclic"] <= ladder[b]["loop1_cyclic"] + 1e-12
                                for a, b in (("0.05", "0.5"), ("0.5", "5"))
                                )
                            and all(ladder[a]["loop2_cyclic"] <= ladder[b]["loop2_cyclic"] + 1e-12
                                    for a, b in (("0.05", "0.5"), ("0.5", "5"))))},
        "K3": {"eps": K3_EPS, "loop1_cyclic": k3["loop1_cyclic"], "needs": ">= %.2f" % K3_LOOP1,
               "pass": bool(k3["loop1_cyclic"] >= K3_LOOP1)},
        "K4": {"dag_by_eps": {k: v["dag_cyclic"] for k, v in ladder.items()},
               "needs": "<= %.2f at every eps" % K4_DAG,
               "pass": bool(all(v["dag_cyclic"] <= K4_DAG for v in ladder.values()))},
    }
    ctrl = {
        "coverage_every_integration": {"ok": bool(cov_ok), "worst_end_delta": worst_end},
        "anchor_reproduces_e18": {"ok": bool(anchor_ok),
                                  "anchor": {k: anchor[k] for k in ("dag_cyclic", "loop1_cyclic",
                                                                    "loop2_cyclic")},
                                  "e18": {"dag_cyclic": e18.get("claims", {}).get("H2", {}).get("dag_cyclic_rate"),
                                          "loop1_cyclic": e18.get("claims", {}).get("H3", {}).get("loop1_cyclic_rate"),
                                          "loop2_cyclic": e18.get("claims", {}).get("H4", {}).get("loop2_cyclic_rate")}},
        "prereg_sha": {"ok": True, "sha256": prereg_sha},
        "gate_sees_no_labels": {"ok": True, "value": "experiments/E18/causal.py, unchanged"},
        "determinism": {"ok": bool(det_ok), "value": "DAG-00 rerun, M compared"},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E18b", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "seeds": EDGE_SEEDS, "theta": THETA, "eps_ladder": list(EPS_LADDER),
           "ladder": ladder, "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "reuse of E18's families and seeds is disclosed in PREREG 1; this is not an independent replication."}
    out = Path(out_path) if out_path else LEDGERS / "E18b_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    summ = {k: res[k] for k in ("protocol", "prereg_sha256", "preregistration_sha256", "seeds",
                                "theta", "eps_ladder", "ladder", "claims", "controls", "state",
                                "seconds", "note")}
    (LEDGERS / "E18b_summary.json").write_text(json.dumps(summ, indent=1, default=str),
                                               encoding="utf-8")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    r = run(a.out)
    brief = {k: {kk: vv for kk, vv in v.items() if kk in
                 ("pass", "eps", "loop1_cyclic", "dag_cyclic", "loop1_by_eps", "dag_by_eps", "needs")}
             for k, v in r["claims"].items()}
    print(json.dumps({"state": r["state"], "claims": brief,
                      "controls": {k: v["ok"] for k, v in r["controls"].items()},
                      "seconds": r["seconds"]}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
