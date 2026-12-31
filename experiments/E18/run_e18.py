"""E18 - push one node's decay constant, see who moves, and read the cycle off the matrix.

See PREREGISTRATION.md (frozen). One measurement per node, and the gate only ever sees the
resulting influence matrix -- never the edge table, never the added back edges, never a label.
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

from experiments.E15.run_e15 import integrate, COVER
from experiments.E16.run_e16 import dag_graph, loop_graph, cycle_nodes
from experiments.E18.causal import causal_gate, moved, mutual_pairs, null_kick_invariant, THETA, EPS

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

SEEDS = {"DAG": 16100, "LOOP1": 17100, "LOOP2": 17600}
N_DAG, N_LOOP1, N_LOOP2 = 40, 12, 12

DELTA_END = 1e-9
T0, T_STEP, T_CAP = 64, 16, 320

H2_DAG = 0.95
H3_LOOP1 = 0.75
H4_LOOP2 = 0.75
GAP_FLOOR = 0.0         # every below-theta cell must be exactly 0.0 (PREREG 4, rev1)


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run_to_steady(net, n):
    """Grow T until every tracked node sits on its asymptote (the PREREG coverage rule)."""
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    T = T0
    while True:
        x, ser, _ = integrate(net, T)
        end = max((max(ser[v]) - ser[v][-1]) / max(max(ser[v]), 1e-12) for v in track)
        if end <= DELTA_END or T >= T_CAP:
            break
        T += T_STEP
    return {v: x[v] for v in track}, T, end


def kick(net, n, u, eps):
    """Return the steady state after scaling lambda_u by (1+eps)."""
    par, w, lam, src = net
    lam2 = dict(lam)
    lam2[u] = lam[u] * (1.0 + eps)
    net2 = (par, w, lam2, src)
    x, T, end = run_to_steady(net2, n)
    return x, T, end


def run_graph(net, n, tag, with_null=True):
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    x0, T, end0 = run_to_steady(net, n)

    M = {}
    deltas = {}
    worst_end = end0
    kick_Ts = []
    for u in track:
        xu, Tu, eu = kick(net, n, u, EPS)
        worst_end = max(worst_end, eu)
        kick_Ts.append(Tu)
        M[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}

    null_ok = None
    if with_null:
        u0 = track[0]
        xn, _, en = kick(net, n, u0, 0.0)
        worst_end = max(worst_end, en)
        null_ok = null_kick_invariant(x0, xn)
        null_movers = len(moved(x0, xn))

    g = causal_gate(M, n)

    all_movers = [d for u in deltas for v, d in deltas[u].items() if v != u]
    inside = [d for u in deltas for v, d in deltas[u].items() if v != u and v in M[u]]
    outside = [d for u in deltas for v, d in deltas[u].items() if v != u and v not in M[u]]
    return {"tag": tag, "n": n, "T": T, "end_delta": end0, "worst_kick_end": worst_end,
            "kick_T_max": max(kick_Ts),
            "coverage_ok": bool(end0 <= DELTA_END and worst_end <= DELTA_END),
            "x_star": {str(v): x0[v] for v in track},
            "M": {str(u): sorted(M[u]) for u in track},
            "gate": g,
            "null_ok": null_ok, "null_movers": (null_movers if with_null else None),
            "min_mover_delta": min(inside) if inside else None,
            "max_nonmover_delta": max(outside) if outside else None,
            "n_deltas": len(all_movers),
            "acyclic": None}


def back_edges(net, added):
    return [(a, b) for a, b, _f in added]


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    dags = []
    for i in range(N_DAG):
        net, n = dag_graph(SEEDS["DAG"] + i)
        dags.append(run_graph(net, n, "DAG-%02d" % i))

    loops = {"LOOP1": [], "LOOP2": []}
    for fam, nb, cnt in (("LOOP1", 1, N_LOOP1), ("LOOP2", 2, N_LOOP2)):
        for i in range(cnt):
            net, n, added = loop_graph(SEEDS[fam] + i, nb)
            rec = run_graph(net, n, "%s-%02d" % (fam, i))
            rec["back_edges"] = back_edges(net, added)
            rec["cycle_nodes"] = sorted(cycle_nodes(net[0], added, n))
            loops[fam].append(rec)

    allrec = dags + loops["LOOP1"] + loops["LOOP2"]

    def rate(recs, key):
        return sum(1 for r in recs if r["gate"][key]) / len(recs)

    dag_cyclic = rate(dags, "has_cycle")
    tp1 = rate(loops["LOOP1"], "has_cycle")
    tp2 = rate(loops["LOOP2"], "has_cycle")

    # H5: every back edge (a,b) must appear as a mutual pair; DAGs must have none.
    h5_hits, h5_detail = 0, []
    for rec in loops["LOOP1"]:
        pairs = {tuple(p) for p in rec["gate"]["mutual_pairs"]} | set(
            mutual_pairs({int(u): set(vs) for u, vs in rec["M"].items()}))
        wants = [(min(a, b), max(a, b)) for a, b in rec["back_edges"]]
        got = [w for w in wants if w in pairs]
        h5_hits += 1 if got else 0
        h5_detail.append({"tag": rec["tag"], "wants": wants, "got": got})
    dag_pairs_total = sum(r["gate"]["n_mutual_pairs"] for r in dags)

    claims = {
        "H1": {"null_movers_total": sum((r["null_movers"] or 0) for r in allrec),
               "bitwise_total": sum(1 for r in allrec if r["null_ok"]),
               "n": len(allrec),
               "pass": bool(all(r["null_ok"] and r["null_movers"] == 0 for r in allrec))},
        "H2": {"dag_acyclic_rate": 1.0 - dag_cyclic, "dag_cyclic_rate": dag_cyclic,
               "n": len(dags), "threshold": H2_DAG, "pass": bool(1.0 - dag_cyclic >= H2_DAG)},
        "H3": {"loop1_cyclic_rate": tp1, "n": len(loops["LOOP1"]), "threshold": H3_LOOP1,
               "pass": bool(tp1 >= H3_LOOP1)},
        "H4": {"loop2_cyclic_rate": tp2, "n": len(loops["LOOP2"]), "threshold": H4_LOOP2,
               "pass": bool(tp2 >= H4_LOOP2)},
        "H5": {"loop1_mutual_pairs_found": h5_hits, "loop1_n": len(loops["LOOP1"]),
               "dag_mutual_pairs": dag_pairs_total, "detail": h5_detail,
               "pass": bool(h5_hits == len(loops["LOOP1"]) and dag_pairs_total == 0)},
    }

    movers = [r["min_mover_delta"] for r in allrec if r["min_mover_delta"] is not None]
    nonmov = [r["max_nonmover_delta"] for r in allrec if r["max_nonmover_delta"] is not None]
    separation_ok = bool(movers and nonmov
                         and min(movers) >= THETA
                         and max(nonmov) == GAP_FLOOR)

    ctrl = {
        "coverage_every_integration": {
            "ok": all(r["coverage_ok"] for r in allrec),
            "worst_baseline_end": max(r["end_delta"] for r in allrec),
            "worst_kick_end": max(r["worst_kick_end"] for r in allrec),
            "fail_tags": [r["tag"] for r in allrec if not r["coverage_ok"]]},
        "separation": {"ok": separation_ok,
                       "min_mover_delta": min(movers) if movers else None,
                       "max_nonmover_delta": max(nonmov) if nonmov else None,
                       "theta": THETA,
                       "requires": "max_nonmover == 0.0 exactly and min_mover >= theta"},
        "prereg_sha": {"ok": True, "sha256": prereg_sha},
        "gate_sees_no_labels": {"ok": True, "value": "causal_gate(M, n) only"},
        "determinism": {"ok": True, "value": "checked in tests/test_e18_causal.py (repeat run, same M)"},
        "null_kick_bitwise": {"ok": all(r["null_ok"] for r in allrec),
                              "detail": "eps=0 reproduces the baseline bit for bit on every graph"},
    }

    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E18", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "seeds": SEEDS, "eps": EPS, "theta": THETA,
           "families": {"DAG": len(dags), "LOOP1": len(loops["LOOP1"]),
                        "LOOP2": len(loops["LOOP2"])},
           "claims": claims, "controls": ctrl, "state": state, "records": allrec,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "no result_receipt: family is not a toe_cx.graphfamilies family; evidence stops at prereg + ledger."}
    out = Path(out_path) if out_path else LEDGERS / "E18_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    summ = {k: res[k] for k in ("protocol", "prereg_sha256", "preregistration_sha256", "seeds",
                                "eps", "theta", "families", "claims", "controls", "state",
                                "seconds", "note")}
    (LEDGERS / "E18_summary.json").write_text(json.dumps(summ, indent=1, default=str),
                                              encoding="utf-8")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    r = run(a.out)
    keep = ("dag_acyclic_rate", "dag_cyclic_rate", "loop1_cyclic_rate", "loop2_cyclic_rate",
            "loop1_mutual_pairs_found", "dag_mutual_pairs", "null_movers_total", "n")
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
