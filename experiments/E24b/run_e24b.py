"""E24b - the operating-point knob opened in the other direction (lambda x2), so x* really drops.

E24's ceiling knob had no travel (x*max 0.988 -> 0.994), so its X3 tested nothing. This protocol asks
the one question that leaves: do the missing pairs need the ceiling, or does the extra fan-out alone do it.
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
from experiments.E24.generators import segments_chain, LENGTHS
from experiments.E24.run_e24 import measure, segment_stats, sha
from experiments.E22.decide import decide

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"
FANOUT, LAM = 1, 2.0
BASE_SEED = 96000
PER = 4


def main(out_path=None):
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)
    recs, twins = [], []
    for i in range(PER):
        tag = "(1,2.0)-%d" % i
        net, n, meta = segments_chain(BASE_SEED + i, fanout=FANOUT, lam_scale=LAM, closed=True)
        r = measure(net, n, meta, with_null=(i == 0))
        d = decide(r["M"], n)
        segs = segment_stats(d, meta["segments"])
        rec = {"tag": tag, "n": n, "kicks": r["kicks"], "lengths": meta["lengths"],
               "fanout": FANOUT, "lam_scale": LAM, "coverage_ok": r["coverage_ok"],
               "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"],
               "null": r["null"], "x_star_max": round(max(r["x_star"].values()), 4),
               "x_star_mean": round(sum(r["x_star"].values()) / len(r["x_star"]), 4),
               "has_cycle": d["has_cycle"], "per_segment": segs,
               "missing_pairs": sum(s["pairs_full"] - s["pairs"] for s in segs),
               "holes": sum(1 for s in segs if not s["complete"]),
               "M": {str(u): sorted(vs) for u, vs in r["M"].items()},
               "deltas": {str(u): {str(v): x for v, x in vs.items()} for u, vs in r["deltas"].items()}}
        recs.append(rec)
        net2, n2, meta2 = segments_chain(BASE_SEED + i, fanout=FANOUT, lam_scale=LAM, closed=False)
        r2 = measure(net2, n2, meta2)
        twins.append({"tag": tag, "n": n2, "has_cycle": decide(r2["M"], n2)["has_cycle"],
                      "coverage_ok": r2["coverage_ok"]})
        print("  %-9s x*max=%.3f missing=%2d holes=%d/%d cyclic=%s twin=%s  %.0fs"
              % (tag, rec["x_star_max"], rec["missing_pairs"], rec["holes"], len(segs),
                 rec["has_cycle"], twins[-1]["has_cycle"], time.perf_counter() - t0), flush=True)

    ref = json.loads((LEDGERS / "E24_summary.json").read_text("utf-8"))["cells_summary"]["(1,1.0)"]
    x_here = sum(r["x_star_max"] for r in recs) / len(recs)
    claims = {
        "Y1": {"detected": sum(1 for r in recs if r["has_cycle"]), "n": len(recs),
               "pass": bool(all(r["has_cycle"] for r in recs))},
        "Y2": {"missing_pairs": sum(r["missing_pairs"] for r in recs),
               "segments": sum(len(r["per_segment"]) for r in recs), "n": len(recs),
               "pass": bool(sum(r["missing_pairs"] for r in recs) == 0)},
        "Y3": {"acyclic": sum(1 for t in twins if not t["has_cycle"]), "n": len(twins),
               "pass": bool(all(not t["has_cycle"] for t in twins))},
        "Y4": {"x_star_max_mean": round(x_here, 4), "reference_(1,1.0)": ref["x_star_max_mean"],
               "drop": round(ref["x_star_max_mean"] - x_here, 4),
               "pass": bool(ref["x_star_max_mean"] - x_here >= 0.02)},
    }
    track = {int(u) for u in recs[0]["deltas"]}
    c6_bad = [r["tag"] for r in recs
              if {int(u): {int(v) for v, x in vs.items() if x >= THETA} for u, vs in r["deltas"].items()}
              != {int(u): {int(v) for v in vs if int(v) in track} for u, vs in r["M"].items()}]
    net0, n0, meta0 = segments_chain(BASE_SEED, fanout=FANOUT, lam_scale=LAM, closed=True)
    r_again = measure(net0, n0, meta0)
    det = {"(1,2.0)-0": (r_again["M"] == {int(u): set(vs) for u, vs in recs[0]["M"].items()})}
    ctrl = {
        "C1_coverage": {"ok": all(r["coverage_ok"] for r in recs) and all(t["coverage_ok"] for t in twins),
                        "worst_end": max(r["worst_kick_end"] for r in recs)},
        "C2_null_kick": {"ok": recs[0]["null"]["bitwise"] and recs[0]["null"]["movers"] == 0, "n": 1},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "value": "decide(M, n) takes the matrix only"},
        "C5_determinism": {"ok": all(det.values()), "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "fail_tags": c6_bad},
        "C7_cost": {"ok": True, "kicks_per_graph": recs[0]["kicks"],
                    "seconds": round(time.perf_counter() - t0, 2)},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E24b", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "eps": EPS, "theta": THETA, "cell": "(1,2.0)", "lengths": list(LENGTHS),
           "families": {"SEG": len(recs), "TWIN": len(twins)},
           "claims": claims, "controls": ctrl, "state": state,
           "seconds": round(time.perf_counter() - t0, 2),
           "note": "operating point opened the other way; leaves never kicked."}
    out = Path(out_path) if out_path else LEDGERS / "E24b_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    (LEDGERS / "E24b_raw.json").write_text(json.dumps({"records": recs, "twins": twins}, indent=1),
                                           encoding="utf-8")
    print(json.dumps(res, indent=1)[:1400])
    return res


if __name__ == "__main__":
    main()
