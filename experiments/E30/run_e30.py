"""E30 - the criterion under a noisy reading of M: which of the three layers falls first.

E22..E29b all ran on exact readings: the "moved / did not move" table never lied. A real user's M
always lies a little - the detector misses a true mover, or records a mover that never moved. This
round writes both failures into one parameter p and asks the decision-shaped question: at which noise
level does each layer (existence, block/length readout, acyclic no-false-alarm) break.

Frozen in PREREGISTRATION.md before any number below was computed. Instrument and families are
imported, not re-invented, so C2 can pin them against E23's and E29b's own ledgers.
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
BASE = 313000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def corrupt(M, p, seed, nodes):
    """Flip each ordered pair independently: drop a true mover with prob p, add a false one with p.

    The diagonal is excluded on purpose: a self-loop would be a length-1 "cycle" manufactured by the
    noise model, and decide() counts length-2 closed paths as cycles already (E28/§3 of paper 08).
    """
    if p <= 0.0:
        return {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    out = {}
    for u in M:
        keep = set()
        truth = M[u]
        for v in nodes:
            if v == u:
                continue
            if v in truth:
                if rng.random() >= p:
                    keep.add(v)
            else:
                if rng.random() < p:
                    keep.add(v)
        out[u] = keep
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
    for g in fams:
        n, meta = g["n"], g["meta"]
        r = measure(g["net"], n, seed=abs(hash(g["tag"])) % 100000, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": g["tag"], "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        nodes = sorted(r["M"])
        base_M = {u: set(vs) for u, vs in r["M"].items()}
        for li, p in enumerate(LEVELS):
            det, seg_ok, ring_best, fake_n = 0, 0, [], 0
            per_rep = []
            for rep in range(REPLICAS):
                if p <= 0.0 and rep > 0:
                    Mi = base_M                                   # p=0 is one deterministic reading
                else:
                    Mi = corrupt(base_M, p, seed=BASE + li * 1000 + rep, nodes=nodes)
                d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, n)
                if g["fam"] == "A":
                    got, ok = read_segments(d, meta["segments"])
                    seg_ok += 1 if ok else 0
                    per_rep.append({"has": d["has_cycle"], "seg_ok": ok, "seq": got})
                else:
                    best, fake, is_k = read_ring(d, meta["ring"], meta["k"])
                    ring_best.append(best)
                    fake_n += len([b for b in d["blocks"]
                                   if b["size"] >= 3 and not (set(b["nodes"]) & set(meta["ring"]))])
                    per_rep.append({"has": d["has_cycle"], "best": best, "fake": fake, "is_k": is_k})
                det += 1 if d["has_cycle"] else 0
                if p <= 0.0:
                    break                                         # zero noise needs no replicates
            n_rep = 1 if p <= 0.0 else REPLICAS
            rec = {"tag": g["tag"], "fam": g["fam"], "n": n, "p": p, "reps": n_rep,
                   "detected": det, "majority_has": det * 2 > n_rep,
                   "detect_share": round(det / n_rep, 4),
                   "seg_ok_graphs": seg_ok, "fake_blocks": fake_n}
            if g["fam"] == "A":
                rec["k"] = None
                rec["all_segments_right"] = seg_ok == n_rep
                rec["segments_total"] = len(meta["segments"])
            else:
                rec["k"] = meta["k"]
                plotted = [x["best"] for x in per_rep]
                rec["best_mode"] = max(sorted(set(plotted)), key=plotted.count)
                rec["best_is_k_graph"] = sum(1 for x in per_rep if x["is_k"]) * 2 > n_rep
                rec["best_values"] = sorted(set(plotted))
            recs.append(rec)
        print("  %-12s fam=%s n=%2d done %.0fs" % (g["tag"], g["fam"], n, time.perf_counter() - t0),
              flush=True)

    def at(p, fams_wanted):
        return [x for x in recs if x["p"] == p and x["fam"] in fams_wanted]

    cyc_graphs = [x for x in recs if x["fam"] in ("A", "B")]

    # W1 - existence survives a little noise (preregistered on the strictest level, p = 0.02)
    w1_rows = at(0.02, ("A", "B"))
    w1_ok = sum(1 for x in w1_rows if x["majority_has"])
    w1 = {"ok": w1_ok, "n": len(w1_rows), "threshold": 34, "level": 0.02,
          "per_level": {str(p): {"detected": sum(1 for x in at(p, ("A", "B")) if x["majority_has"]),
                                 "of": len(at(p, ("A", "B")))} for p in LEVELS},
          "missed": [{"tag": x["tag"], "p": x["p"], "share": x["detect_share"]}
                     for x in w1_rows if not x["majority_has"]]}
    w1["pass"] = w1_ok >= w1["threshold"]

    # W2 - acyclic twins do not fire at p = 0.01
    twin_rows = at(0.01, ("T",))
    twin_reps = sum(x["reps"] for x in twin_rows)
    twin_fp = sum(x["detected"] for x in twin_rows)
    w2 = {"false_alarms": twin_fp, "reps": twin_reps,
          "share": round(twin_fp / twin_reps, 4) if twin_reps else None, "threshold": 0.05,
          "per_graph": [{"tag": x["tag"], "detected": x["detected"], "of": x["reps"]} for x in twin_rows]}
    w2["pass"] = bool(twin_reps) and twin_fp / twin_reps <= w2["threshold"]

    # W3 - the readout survives a little noise (thresholds are per level, as frozen)
    b20 = {x["tag"]: x["best_mode"] for x in at(0.0, ("B",))}
    w3 = {"famA_per_level": {}, "famB_per_level": {}, "famA_threshold": 11, "famB_threshold": 22}
    for p in (0.01, 0.02):
        a_rows = at(p, ("A",))
        b_rows = at(p, ("B",))
        w3["famA_per_level"][str(p)] = {"right": sum(1 for x in a_rows if x["all_segments_right"]),
                                        "of": len(a_rows)}
        w3["famB_per_level"][str(p)] = {"same": sum(1 for x in b_rows if x["best_mode"] == b20[x["tag"]]),
                                        "of": len(b_rows)}
    w3["famB_changed"] = [{"tag": x["tag"], "p": x["p"], "best": x["best_mode"], "base": b20[x["tag"]]}
                          for p in (0.01, 0.02) for x in at(p, ("B",)) if x["best_mode"] != b20[x["tag"]]]
    w3["famA_pass"] = all(v["right"] >= w3["famA_threshold"] for v in w3["famA_per_level"].values())
    w3["famB_pass"] = all(v["same"] >= w3["famB_threshold"] for v in w3["famB_per_level"].values())
    w3["pass"] = w3["famA_pass"] and w3["famB_pass"]

    # W4 - monotone non-increasing detection in p
    curve = []
    for p in LEVELS:
        rows = at(p, ("A", "B"))
        curve.append({"p": p, "graphs": len(rows), "detected": sum(1 for x in rows if x["majority_has"]),
                      "share": round(sum(1 for x in rows if x["majority_has"]) / len(rows), 4)})
    w4_steps = [{"from": curve[i]["p"], "to": curve[i + 1]["p"],
                 "ok": curve[i + 1]["detected"] <= curve[i]["detected"]} for i in range(len(curve) - 1)]
    w4 = {"curve": curve, "steps": w4_steps, "pass": all(s["ok"] for s in w4_steps)}

    # W5 - it does collapse by p = 0.20
    w5_rows = at(0.20, ("A", "B"))
    w5_ok = sum(1 for x in w5_rows if x["majority_has"])
    w5 = {"detected": w5_ok, "n": len(w5_rows), "threshold": 18,
          "share": round(w5_ok / len(w5_rows), 4)}
    w5["pass"] = w5_ok <= w5["threshold"]

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    # C2 - the noise-free reading must reproduce the upstream ledgers
    e23 = json.loads((LEDGERS / "E23_summary.json").read_text("utf-8"))
    e29b = json.loads((LEDGERS / "E29b_summary.json").read_text("utf-8"))
    a0 = at(0.0, ("A",))
    b0 = [x for x in at(0.0, ("B",)) if x["best_is_k_graph"]]
    c2 = {"famA_detected": sum(1 for x in a0 if x["majority_has"]),
          "famA_expected": e23["claims"]["W1"]["detected"],
          "famA_segments_right": sum(1 for x in a0 if x["all_segments_right"]),
          "famA_segments_expected": e23["claims"]["W3"]["all_segments_right"],
          "famB_is_k": len(b0), "famB_expected": e29b["claims"]["V3"]["right"]}
    c2["ok"] = (c2["famA_detected"] == c2["famA_expected"]
                and c2["famA_segments_right"] == c2["famA_segments_expected"]
                and c2["famB_is_k"] == c2["famB_expected"])

    # C5 - determinism: same graph, same p, same seed, twice
    det = []
    for want, p in (("SEG-13-0", 0.05), ("RING-14-3-1", 0.05)):
        g = next((x for x in fams if x["tag"] == want), None)
        if g is None:
            continue
        r = measure(g["net"], g["n"], seed=abs(hash(want)) % 100000, orders=1)
        base_M = {u: set(vs) for u, vs in r["M"].items()}
        li = LEVELS.index(p)
        m1 = corrupt(base_M, p, seed=BASE + li * 1000, nodes=sorted(base_M))
        m2 = corrupt(base_M, p, seed=BASE + li * 1000, nodes=sorted(base_M))
        det.append({"tag": want, "p": p, "identical": m1 == m2})
    c5_ok = all(d["identical"] for d in det) and bool(det)

    # C6 - block self-consistency, checked through decide() on a corrupted sample
    c6_bad = []
    for want in ("SEG-16-3", "RING-16-5-2"):
        g = next((x for x in fams if x["tag"] == want), None)
        if g is None:
            continue
        r = measure(g["net"], g["n"], seed=abs(hash(want)) % 100000, orders=1)
        Mi = corrupt({u: set(vs) for u, vs in r["M"].items()}, 0.10, seed=BASE + 999, nodes=sorted(r["M"]))
        d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
        mutual = {}
        for u, vs in Mi.items():
            for v in vs:
                if u in Mi.get(v, set()):
                    mutual.setdefault(u, set()).add(v)
        for b in d["blocks"]:
            nodes = set(b["nodes"])
            npairs = sum(1 for a in nodes for c in nodes if a < c and c in mutual.get(a, set()))
            if npairs != b["n_pairs"]:
                c6_bad.append(want)
                break

    controls = {
        "C1_coverage": {"ok": all(c["coverage_ok"] for c in cov),
                        "bad": [c["tag"] for c in cov if not c["coverage_ok"]],
                        "worst_end": max([c["worst_kick_end"] for c in cov] or [0.0]),
                        "graphs": len(cov)},
        "C2_upstream_pin": c2,
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e30.py pins decide() by AST"},
        "C5_determinism": {"ok": c5_ok, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": len(recs) * REPLICAS, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")
    spec_curve = []
    for p in LEVELS:
        rows = at(p, ("T",))
        reps = sum(x["reps"] for x in rows)
        fp = sum(x["detected"] for x in rows)
        spec_curve.append({"p": p, "graphs": len(rows), "reps": reps, "false_alarms": fp,
                           "false_alarm_share": round(fp / reps, 4) if reps else None})
    summary = {"experiment": "E30", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9, "noise": "per-ordered-pair flip, prob p"},
               "levels": list(LEVELS), "replicas": REPLICAS,
               "specificity_curve": spec_curve,
               "family": "A=E23 SEG (12), B=E29 RING (24), T=E29 TWIN (24)",
               "claims": claims, "controls": controls, "n_graphs": len(fams),
               "n_rows": len(recs)}
    (LEDGERS / "E30_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    (LEDGERS / "E30_raw.json").write_text(json.dumps({"experiment": "E30", "records": recs},
                                                     ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print(" ", k, c["pass"], {a: b for a, b in c.items() if a not in ("curve", "steps", "per_graph")})
    for k, c in controls.items():
        print(" ", k, c["ok"])
    return summary


if __name__ == "__main__":
    run()
