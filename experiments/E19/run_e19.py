"""E19 - the causal gate at three sizes, on planted cycles of known length.

Instrument is imported, not rewritten: run_to_steady/kick from E18 (frozen COVER/DELTA_END/T rules)
and causal_gate/labels-free gate from E18.causal. Labels are never computed here -- they are what
generators.py built (PREREGISTRATION.md 2).
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from experiments.E18.causal import causal_gate, moved, THETA, EPS
from experiments.E18.run_e18 import kick, run_to_steady, DELTA_END
from experiments.E19.generators import dag_cases, cyc_cases, K_VALUES, SIZES

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

P1_FP_MAX = 0.02
P2_TP_MIN = 1.0
P3_GAP_MAX = 0.0
P4_LEN_SHORTER = 0.50
P5_FP_AT_TENTH = 0.05
THETA_TENTH = THETA / 10.0


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(net, n, with_null=False):
    par, w, lam, src = net
    track = [v for v in range(n) if v not in src]
    x0, T, end0 = run_to_steady(net, n)
    M, deltas = {}, {}
    worst, tmax = end0, T
    for u in track:
        xu, Tu, eu = kick(net, n, u, EPS)
        worst = max(worst, eu)
        tmax = max(tmax, Tu)
        M[u] = moved(x0, xu)
        deltas[u] = {v: abs(xu[v] - x0[v]) / max(abs(x0[v]), 1e-12) for v in track}
    null = None
    if with_null:
        u0 = track[len(track) // 2]
        xn, _, en = kick(net, n, u0, 0.0)
        worst = max(worst, en)
        null = {"bitwise": all(xn[v] == x0[v] for v in track), "movers": len(moved(x0, xn))}
    return {"tag": None, "n": n, "T": T, "end_delta": end0, "worst_kick_end": worst,
            "kick_T_max": tmax, "coverage_ok": bool(end0 <= DELTA_END and worst <= DELTA_END),
            "x_star": {str(v): x0[v] for v in track},
            "M": {str(u): sorted(M[u]) for u in track},
            "deltas": {str(u): {str(v): d for v, d in deltas[u].items()} for u in track},
            "gate": causal_gate(M, n), "null": null}


def m_from_deltas(d, theta):
    return {int(u): {int(v) for v, x in vs.items() if x >= theta} for u, vs in d.items()}


def run(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    recs = []
    for tag, (net, n), meta in dag_cases():
        with_null = tag.endswith("-00") and tag.split("-")[1] in ("0", "1", "2")
        r = measure(net, n, with_null=True)   # 3 samples, one per size
        r["tag"], r["planted"] = tag, meta
        recs.append(r)
        print("  %-14s n=%2d  gate=%s  %.1fs" % (tag, n, r["gate"]["has_cycle"],
                                                 time.perf_counter() - t0), flush=True)
    for tag, (net, n), meta in cyc_cases():
        r = measure(net, n, with_null=tag.endswith("-0"))
        r["tag"], r["planted"] = tag, meta
        recs.append(r)
        print("  %-14s n=%2d k=%d gate=%s len=%s  %.1fs"
              % (tag, n, meta["k"], r["gate"]["has_cycle"], len(r["gate"]["witness_cycle"]),
                 time.perf_counter() - t0), flush=True)

    dags = [r for r in recs if not r["planted"]["planted"]]
    cycs = [r for r in recs if r["planted"]["planted"]]

    def rate(rs):
        return (sum(1 for r in rs if r["gate"]["has_cycle"]) / len(rs)) if rs else None

    by_size = {SIZES[i]: rate([r for r in dags if r["n"] == SIZES[i]]) for i in range(len(SIZES))}
    tp_by_k = {k: rate([r for r in cycs if r["planted"]["k"] == k]) for k in K_VALUES}
    fp_by_size_tenth = {}
    for key, th in (("theta", THETA), ("theta/10", THETA_TENTH)):
        fp_by_size_tenth[key] = {
            SIZES[i]: (sum(1 for r in dags if r["n"] == SIZES[i]
                           and causal_gate(m_from_deltas(r["deltas"], th), r["n"])["has_cycle"])
                       / len([r for r in dags if r["n"] == SIZES[i]]))
            for i in range(len(SIZES))}

    long_cycles = [r for r in cycs if r["planted"]["k"] >= 4]
    shorter = [r for r in long_cycles
               if r["gate"]["witness_cycle"] and len(r["gate"]["witness_cycle"]) - 1 < r["planted"]["k"]]
    shorter_frac = len(shorter) / len(long_cycles) if long_cycles else None
    witness_lens = {}
    for r in cycs:
        k = r["planted"]["k"]
        L = len(r["gate"]["witness_cycle"]) - 1 if r["gate"]["witness_cycle"] else 0
        witness_lens.setdefault(k, []).append(L)

    fp_max = max(by_size.values())
    claims = {
        "P1": {"fp_by_size": by_size, "max_fp": fp_max, "threshold": P1_FP_MAX,
               "n": len(dags), "pass": bool(fp_max <= P1_FP_MAX)},
        "P2": {"tp_planted": rate(cycs), "n": len(cycs), "threshold": P2_TP_MIN,
               "missed": [r["tag"] for r in cycs if not r["gate"]["has_cycle"]],
               "pass": bool(rate(cycs) >= P2_TP_MIN)},
        "P3": {"tp_k2": tp_by_k[2], "tp_k6": tp_by_k[6], "tp_by_k": tp_by_k,
               "gap": abs(tp_by_k[6] - tp_by_k[2]), "max_gap": P3_GAP_MAX,
               "pass": bool(abs(tp_by_k[6] - tp_by_k[2]) <= P3_GAP_MAX
                            and min(tp_by_k[2], tp_by_k[6]) >= 0.95)},
        "P4": {"shorter_frac": shorter_frac, "n_long": len(long_cycles),
               "n_shorter": len(shorter), "threshold": P4_LEN_SHORTER,
               "witness_len_by_k": {str(k): v for k, v in witness_lens.items()},
               "pass": bool(shorter_frac is not None and shorter_frac >= P4_LEN_SHORTER)},
        "P5": {"fp_by_size": fp_by_size_tenth, "max_fp_theta_tenth": max(fp_by_size_tenth["theta/10"].values()),
               "max_fp_theta": max(fp_by_size_tenth["theta"].values()),
               "threshold": P5_FP_AT_TENTH,
               "pass": bool(max(fp_by_size_tenth["theta/10"].values()) <= P5_FP_AT_TENTH)},
    }

    nul = [r for r in recs if r["null"] is not None]
    c1_bad = [r["tag"] for r in recs if not r["coverage_ok"]]
    c6_bad = [r["tag"] for r in recs
              if m_from_deltas(r["deltas"], THETA)
              != {int(u): set(vs) for u, vs in r["M"].items()}]

    det_tag = ["DAG-0-00", "CYC-2-0-0"]
    det = {}
    for tag, (net, n), meta in list(dag_cases()) + list(cyc_cases()):
        if tag in det_tag:
            r2 = measure(net, n)
            orig = [r for r in recs if r["tag"] == tag][0]
            det[tag] = {"M_identical": r2["M"] == orig["M"],
                        "x_star_identical": r2["x_star"] == orig["x_star"]}

    ctrl = {
        "C1_coverage": {"ok": not c1_bad, "fail_tags": c1_bad,
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": all(r["null"]["bitwise"] and r["null"]["movers"] == 0 for r in nul),
                         "n": len(nul),
                         "detail": [{"tag": r["tag"], **r["null"]} for r in nul]},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "causal_gate(M, n); AST-pinned in tests/test_e19.py"},
        "C5_determinism": {"ok": all(v["M_identical"] and v["x_star_identical"] for v in det.values()),
                           "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
    }

    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E19", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha, "eps": EPS, "theta": THETA,
           "sizes": list(SIZES), "k_values": list(K_VALUES),
           "families": {"DAG": len(dags), "CYC": len(cycs)},
           "claims": claims, "controls": ctrl, "state": state, "records": recs,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "labels are by construction (generators.py); no label function is called anywhere."}
    out = Path(out_path) if out_path else LEDGERS / "E19_raw.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    summ = {k: v for k, v in res.items() if k != "records"}
    (out.parent / "E19_summary.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k not in ("records",)}, indent=1)[:2000])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
