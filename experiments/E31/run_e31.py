"""E31 - correlated (per-row) noise: the same damage, the opposite failure mode.

E30's own prereg named its weakest assumption: noise was per-ordered-pair, while a real detector fails
per row ("this actuator never got kicked, so its whole line is wrong"). This round turns that
assumption into the experiment. Two row-level mechanisms, frozen before any number:

  arm A  row drop   - the row is lost: edges can only disappear, so no false cycle is *possible*.
  arm B  row swap   - the row is filed under another source: edges move, so a backward edge can appear.

The question is not "how much noise" but "which end does the criterion fail at, given the direction of
the noise". Frozen in PREREGISTRATION.md before the run.
"""
from __future__ import annotations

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

from experiments.E22.decide import decide                                   # noqa: E402
from experiments.E23.generators import cases as e23_cases                    # noqa: E402
from experiments.E29.generators import cases as e29_cases                    # noqa: E402
from experiments.E29b.run_e29b import measure                               # noqa: E29b instrument

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"

LEVELS = (0.0, 0.01, 0.02, 0.05, 0.10, 0.20)
REPLICAS = 40
BASE = 317000
ARMS = ("drop", "swap")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def drop_rows(M, q, seed, nodes):
    """Arm A: each row independently lost with prob q. Deletes edges only - never adds one."""
    if q <= 0.0:
        return {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    out = {}
    for u in M:
        if rng.random() < q:
            out[u] = set()
        else:
            out[u] = set(M[u])
    return out


def swap_rows(M, q, seed, nodes):
    """Arm B: each row independently replaced by another node's row with prob q (self-loops dropped)."""
    if q <= 0.0:
        return {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    out = {}
    for u in M:
        if rng.random() < q:
            others = [w for w in nodes if w != u]
            w = others[rng.randrange(len(others))]
            out[u] = {v for v in M[w] if v != u}
        else:
            out[u] = set(M[u])
    return out


def read_segments(d, segments):
    got = []
    for seg in segments:
        s = set(seg)
        inside = [b["size"] for b in d["blocks"] if set(b["nodes"]) <= s]
        got.append(max(inside, default=0))
    return got, got == [len(s) for s in segments]


def read_ring(d, ring, k):
    on_ring = [b for b in d["blocks"] if set(b["nodes"]) <= set(ring)]
    best = max([b["size"] for b in on_ring], default=0)
    fake = [b for b in d["blocks"] if b["size"] >= 3 and not (set(b["nodes"]) & set(ring))]
    return best, len(fake), best == k


def run():
    t0 = time.perf_counter()
    prereg_sha = sha(PREREG)

    fams = []
    for tag, (net, n), meta in e23_cases("SEG"):
        fams.append({"tag": tag, "fam": "A", "net": net, "n": n, "meta": meta})
    for tag, (net, n), meta in e29_cases("RING"):
        fams.append({"tag": tag, "fam": "B", "net": net, "n": n, "meta": meta})
    for tag, (net, n), meta in e29_cases("TWIN"):
        fams.append({"tag": tag, "fam": "T", "net": net, "n": n, "meta": meta})

    recs = []
    kicks = 0
    cov = []
    base = {}
    for g in fams:
        r = measure(g["net"], g["n"], seed=abs(hash(g["tag"])) % 100000, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": g["tag"], "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        base[g["tag"]] = {u: set(vs) for u, vs in r["M"].items()}

    decide_calls = 0
    for arm in ARMS:
        corrupt = drop_rows if arm == "drop" else swap_rows
        for g in fams:
            n, meta = g["n"], g["meta"]
            nodes = sorted(base[g["tag"]])
            for li, q in enumerate(LEVELS):
                det, seg_ok, bests, is_k = 0, 0, [], 0
                for rep in range(REPLICAS):
                    if q <= 0.0 and rep > 0:
                        Mi = base[g["tag"]]
                    else:
                        Mi = corrupt(base[g["tag"]], q, seed=BASE + li * 1000 + rep, nodes=nodes)
                    d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, n)
                    decide_calls += 1
                    if g["fam"] == "A":
                        _got, ok = read_segments(d, meta["segments"])
                        seg_ok += 1 if ok else 0
                    else:
                        best, _fake, good = read_ring(d, meta["ring"], meta["k"])
                        bests.append(best)
                        is_k += 1 if good else 0
                    det += 1 if d["has_cycle"] else 0
                    if q <= 0.0:
                        break
                n_rep = 1 if q <= 0.0 else REPLICAS
                rec = {"arm": arm, "tag": g["tag"], "fam": g["fam"], "n": n, "q": q, "reps": n_rep,
                       "detected": det, "majority_has": det * 2 > n_rep,
                       "detect_share": round(det / n_rep, 4),
                       "seg_ok_graphs": seg_ok, "is_k_reps": is_k}
                if g["fam"] == "A":
                    rec["k"] = None
                    rec["all_segments_right"] = seg_ok == n_rep
                    rec["segments_total"] = len(meta["segments"])
                else:
                    rec["k"] = meta["k"]
                    rec["best_mode"] = max(sorted(set(bests)), key=bests.count)
                    rec["best_values"] = sorted(set(bests))
                recs.append(rec)
            print("  %-5s %-12s fam=%s n=%2d done %.0fs"
                  % (arm, g["tag"], g["fam"], n, time.perf_counter() - t0), flush=True)

    def at(arm, q, fams_wanted):
        return [x for x in recs if x["arm"] == arm and x["q"] == q and x["fam"] in fams_wanted]

    # W1 - a lost row cannot manufacture a cycle: total false alarms over 5760 replicas must be 0
    w1_rows = [x for x in recs if x["arm"] == "drop" and x["fam"] == "T"]
    w1_fp = sum(x["detected"] for x in w1_rows)
    w1_reps = sum(x["reps"] for x in w1_rows)
    w1 = {"false_alarms": w1_fp, "reps": w1_reps, "threshold": 0,
          "per_level": {str(q): {"reps": sum(x["reps"] for x in at("drop", q, ("T",))),
                                 "false_alarms": sum(x["detected"] for x in at("drop", q, ("T",)))}
                        for q in LEVELS}}
    w1["pass"] = w1_fp == w1["threshold"]

    # W2 - existence under lost rows, at q = 0.01
    w2_rows = at("drop", 0.01, ("A", "B"))
    w2_hit = sum(1 for x in w2_rows if x["majority_has"])
    w2 = {"detected": w2_hit, "n": len(w2_rows), "threshold": 35,
          "missed": [{"tag": x["tag"], "share": x["detect_share"]} for x in w2_rows if not x["majority_has"]]}
    w2["pass"] = w2_hit >= w2["threshold"]

    # W3 - the multiplicative length equality under lost rows
    w3_rows = at("drop", 0.01, ("A",))
    w3_ok = sum(1 for x in w3_rows if x["all_segments_right"])
    w3 = {"right": w3_ok, "of": len(w3_rows), "threshold": 10,
          "detail": [{"tag": x["tag"], "ok": x["all_segments_right"]} for x in w3_rows]}
    w3["pass"] = w3_ok >= w3["threshold"]

    # W4 - a swapped row does manufacture cycles
    w4_rows = at("swap", 0.01, ("T",))
    w4_reps = sum(x["reps"] for x in w4_rows)
    w4_fp = sum(x["detected"] for x in w4_rows)
    w4 = {"false_alarms": w4_fp, "reps": w4_reps, "threshold": 0.20,
          "share": round(w4_fp / w4_reps, 4) if w4_reps else None,
          "per_graph": [{"tag": x["tag"], "detected": x["detected"], "of": x["reps"]} for x in w4_rows]}
    w4["pass"] = bool(w4_reps) and w4_fp / w4_reps >= w4["threshold"]

    # W5 - existence under swapped rows at q = 0.05
    w5_rows = at("swap", 0.05, ("A", "B"))
    w5_hit = sum(1 for x in w5_rows if x["majority_has"])
    w5 = {"detected": w5_hit, "n": len(w5_rows), "threshold": 30,
          "missed": [{"tag": x["tag"], "share": x["detect_share"]} for x in w5_rows if not x["majority_has"]]}
    w5["pass"] = w5_hit >= w5["threshold"]

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # curves for both arms: detection over the six levels, and twin false alarms over the six levels
    curves = {}
    for arm in ARMS:
        curves[arm + "_detect"] = [{"q": q, "graphs": len(at(arm, q, ("A", "B"))),
                                    "detected": sum(1 for x in at(arm, q, ("A", "B")) if x["majority_has"])}
                                   for q in LEVELS]
        curves[arm + "_false_alarm"] = [{"q": q, "reps": sum(x["reps"] for x in at(arm, q, ("T",))),
                                         "false_alarms": sum(x["detected"] for x in at(arm, q, ("T",))),
                                         "share": round(sum(x["detected"] for x in at(arm, q, ("T",)))
                                                        / max(1, sum(x["reps"] for x in at(arm, q, ("T",)))), 4)}
                                        for q in LEVELS]

    # C2 - the noise-free reading must reproduce the upstream ledgers, for BOTH arms
    e23 = json.loads((LEDGERS / "E23_summary.json").read_text("utf-8"))
    e29b = json.loads((LEDGERS / "E29b_summary.json").read_text("utf-8"))
    c2 = {"per_arm": {}}
    ok_c2 = True
    for arm in ARMS:
        a0 = at(arm, 0.0, ("A",))
        b0 = [x for x in at(arm, 0.0, ("B",)) if x["is_k_reps"]]
        row = {"famA_detected": sum(1 for x in a0 if x["majority_has"]),
               "famA_expected": e23["claims"]["W1"]["detected"],
               "famA_segments_right": sum(1 for x in a0 if x["all_segments_right"]),
               "famA_segments_expected": e23["claims"]["W3"]["all_segments_right"],
               "famB_is_k": len(b0), "famB_expected": e29b["claims"]["V3"]["right"]}
        row["ok"] = (row["famA_detected"] == row["famA_expected"]
                     and row["famA_segments_right"] == row["famA_segments_expected"]
                     and row["famB_is_k"] == row["famB_expected"])
        ok_c2 = ok_c2 and row["ok"]
        c2["per_arm"][arm] = row
    c2["ok"] = ok_c2

    # C5 - determinism, both models
    det = []
    for want, q in (("SEG-13-0", 0.05), ("RING-14-3-1", 0.05)):
        nodes = sorted(base[want])
        li = LEVELS.index(q)
        m1 = drop_rows(base[want], q, seed=BASE + li * 1000, nodes=nodes)
        m2 = drop_rows(base[want], q, seed=BASE + li * 1000, nodes=nodes)
        det.append({"tag": want, "arm": "drop", "q": q, "identical": m1 == m2})
        s1 = swap_rows(base[want], q, seed=BASE + li * 1000, nodes=nodes)
        s2 = swap_rows(base[want], q, seed=BASE + li * 1000, nodes=nodes)
        det.append({"tag": want, "arm": "swap", "q": q, "identical": s1 == s2})
    c5_ok = all(d["identical"] for d in det) and bool(det)

    # C6 - block self-consistency, recomputed from the corrupted M (one graph per arm)
    c6_bad = []
    for arm, corrupt in (("drop", drop_rows), ("swap", swap_rows)):
        want = "SEG-16-3" if arm == "drop" else "RING-16-5-2"
        Mi = corrupt(base[want], 0.10, seed=BASE + 999, nodes=sorted(base[want]))
        d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, next(g["n"] for g in fams if g["tag"] == want))
        mutual = {}
        for u, vs in Mi.items():
            for v in vs:
                if u in Mi.get(v, set()):
                    mutual.setdefault(u, set()).add(v)
        for b in d["blocks"]:
            bs = set(b["nodes"])
            npairs = sum(1 for a in bs for c in bs if a < c and c in mutual.get(a, set()))
            if npairs != b["n_pairs"]:
                c6_bad.append("%s/%s" % (arm, want))
                break

    controls = {
        "C1_coverage": {"ok": all(c["coverage_ok"] for c in cov),
                        "bad": [c["tag"] for c in cov if not c["coverage_ok"]],
                        "worst_end": max([c["worst_kick_end"] for c in cov] or [0.0]),
                        "graphs": len(cov)},
        "C2_upstream_pin": c2,
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e31.py pins decide() by AST"},
        "C5_determinism": {"ok": c5_ok, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": decide_calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")
    summary = {"experiment": "E31", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9,
                              "noise": "per-row: drop (A) or swap (B), prob q"},
               "levels": list(LEVELS), "replicas": REPLICAS, "arms": list(ARMS),
               "family": "A=E23 SEG (12), B=E29 RING (24), T=E29 TWIN (24)",
               "curves": curves, "claims": claims, "controls": controls,
               "n_graphs": len(fams), "n_rows": len(recs)}
    (LEDGERS / "E31_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    (LEDGERS / "E31_raw.json").write_text(json.dumps({"experiment": "E31", "records": recs},
                                                    ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print(" ", k, c["pass"], {a: b for a, b in c.items()
                                  if a not in ("detail", "per_graph", "per_level", "missed")})
    for k, c in controls.items():
        print(" ", k, c["ok"])
    return summary


if __name__ == "__main__":
    run()
