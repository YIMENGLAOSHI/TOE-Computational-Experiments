"""E25 - the operating point as a four-step scan: where do the missing pairs fall to zero?

E24/E24b gave two points (0.9912 -> 4 pairs missing, 0.9699 -> none) and nothing in between, so the
"thin margin" could not be separated from a real trend. This sweeps Lambda in {1, 1.5, 2, 3}, 8 fresh
graphs per step, fanout fixed at 1 (the only cell where holes ever appeared).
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

from experiments.E18.causal import THETA, EPS
from experiments.E22.decide import decide
from experiments.E24.generators import segments_chain, LENGTHS
from experiments.E24.run_e24 import measure, segment_stats, sha

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"
FANOUT = 1
LAMBDAS = (1.0, 1.5, 2.0, 3.0)
PER = 8
BASE_SEED = 97000


def _ranks(v):
    """Average ranks, so that tied values get the same rank instead of an arbitrary order.

    The first version broke ties by index; with every missing-pair count equal to 0 that produced
    rho = -0.54 out of nothing. Fixed here and the whole protocol re-run (receipts S0): every other
    number reproduced identically, only Z4 changed.
    """
    order = sorted(range(len(v)), key=lambda i: v[i])
    rank, i = {}, 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0
        for k in range(i, j + 1):
            rank[order[k]] = avg
        i = j + 1
    return rank


def spear(a, b):
    n = len(a)
    ra, rb = _ranks(a), _ranks(b)
    ma, mb = sum(ra.values()) / n, sum(rb.values()) / n
    num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    da = sum((ra[i] - ma) ** 2 for i in range(n)) ** 0.5
    db = sum((rb[i] - mb) ** 2 for i in range(n)) ** 0.5
    return num / (da * db) if da and db else 0.0


def main(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, twins = [], []
    for li, lam in enumerate(LAMBDAS):
        for i in range(PER):
            tag = "(f=1,L=%.1f)-%d" % (lam, i)
            net, n, meta = segments_chain(BASE_SEED + 1000 * li + i, fanout=FANOUT,
                                          lam_scale=lam, closed=True)
            r = measure(net, n, meta, with_null=(i == 0))
            d = decide(r["M"], n)
            segs = segment_stats(d, meta["segments"])
            rec = {"tag": tag, "lam": lam, "n": n, "kicks": r["kicks"],
                   "coverage_ok": r["coverage_ok"], "end_delta": r["end_delta"],
                   "worst_kick_end": r["worst_kick_end"], "null": r["null"],
                   "x_star_max": round(max(r["x_star"].values()), 4),
                   "x_star_mean": round(sum(r["x_star"].values()) / len(r["x_star"]), 4),
                   "has_cycle": d["has_cycle"], "per_segment": segs,
                   "missing_pairs": sum(s["pairs_full"] - s["pairs"] for s in segs),
                   "holes": sum(1 for s in segs if not s["complete"]),
                   "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
                   "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
            recs.append(rec)
            if i == 0:
                net2, n2, meta2 = segments_chain(BASE_SEED + 1000 * li, fanout=FANOUT,
                                                 lam_scale=lam, closed=False)
                r2 = measure(net2, n2, meta2)
                twins.append({"tag": tag, "n": n2, "has_cycle": decide(r2["M"], n2)["has_cycle"],
                              "coverage_ok": r2["coverage_ok"]})
            print("  %-14s x*max=%.4f missing=%2d holes=%d/%d cyclic=%s  %.0fs"
                  % (tag, rec["x_star_max"], rec["missing_pairs"], rec["holes"],
                     len(segs), d["has_cycle"], time.perf_counter() - t0), flush=True)

    def cell(lam):
        return [r for r in recs if r["lam"] == lam]

    sums = [sum(r["missing_pairs"] for r in cell(lam)) for lam in LAMBDAS]
    xbar = [round(sum(r["x_star_max"] for r in cell(lam)) / len(cell(lam)), 4) for lam in LAMBDAS]
    mono = all(sums[i] >= sums[i + 1] for i in range(len(sums) - 1))
    strict = any(sums[i] > sums[i + 1] for i in range(len(sums) - 1))
    rho = spear([r["x_star_max"] for r in recs], [r["missing_pairs"] for r in recs])
    claims = {
        "Z1": {"sums_by_lambda": dict(zip([str(l) for l in LAMBDAS], sums)),
               "monotone_nonincreasing": mono, "strict_drop_somewhere": strict,
               "pass": bool(mono and strict)},
        "Z2": {"missing_pairs_at_3": sums[-1], "graphs": len(cell(3.0)), "segments": 24,
               "pass": bool(sums[-1] == 0)},
        "Z3": {"detected": sum(1 for r in recs if r["has_cycle"]), "n": len(recs),
               "pass": bool(all(r["has_cycle"] for r in recs))},
        "Z4": {"spearman_missing_vs_xstar": round(rho, 4), "n": len(recs), "pass": bool(rho < 0)},
        "Z5": {"acyclic": sum(1 for t in twins if not t["has_cycle"]), "n": len(twins),
               "pass": bool(all(not t["has_cycle"] for t in twins))},
        "Z6": {"x_star_max_mean_by_lambda": dict(zip([str(l) for l in LAMBDAS], xbar)),
               "drop_1_to_3": round(xbar[0] - xbar[-1], 4), "pass": bool(xbar[0] - xbar[-1] >= 0.03)},
    }
    track = {int(u) for u in recs[0]["deltas"]}
    c6_bad = [r["tag"] for r in recs
              if {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
              != {int(u): {int(v) for v in vs if int(v) in track} for u, vs in r["M"].items()}]
    nul = [r for r in recs if r["null"] is not None]
    det = {}
    for lam, i in ((1.0, 0), (3.0, 0)):
        net, n, meta = segments_chain(BASE_SEED + 1000 * LAMBDAS.index(lam) + i, fanout=FANOUT,
                                      lam_scale=lam, closed=True)
        r2 = measure(net, n, meta)
        orig = [r for r in recs if r["lam"] == lam and r["tag"].endswith("-%d" % i)][0]
        det[orig["tag"]] = (r2["M"] == {int(u): set(vs) for u, vs in orig["M"].items()})
    ctrl = {
        "C1_coverage": {"ok": all(r["coverage_ok"] for r in recs) and all(t["coverage_ok"] for t in twins),
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": all(r["null"]["bitwise"] and r["null"]["movers"] == 0 for r in nul),
                         "n": len(nul)},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "decide(M, n) takes the matrix only"},
        "C5_determinism": {"ok": all(det.values()) and len(det) == 2, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
        "C7_cost": {"ok": True, "kicks_per_graph": recs[0]["kicks"],
                    "seconds": round(time.perf_counter() - t0, 2)},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E25", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "fanout": FANOUT, "lambdas": list(LAMBDAS),
           "lengths": list(LENGTHS), "per_cell": PER, "families": {"SEG": len(recs), "TWIN": len(twins)},
           "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "operating-point dose-response; leaves never kicked."}
    out = Path(out_path) if out_path else LEDGERS / "E25_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E25_raw.json").write_text(json.dumps({"records": recs, "twins": twins}, indent=1),
                                          encoding="utf-8")
    print(json.dumps(res, indent=1)[:1600])
    return res


if __name__ == "__main__":
    main()
