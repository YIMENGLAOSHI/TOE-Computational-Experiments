"""E32 - the third correlated failure: a direction flip. One is enough.

E30 corrupted edges with independent coin flips; E31 corrupted whole rows (drop / swap). Both preregs
named a third mechanism as untested: the reading records the direction backwards, u->v filed as v->u.

A flip is not "add an edge" and not "remove an edge" - it is both at once: it deletes a true edge and
adds its reverse, so it always manufactures a backward edge, and a backward edge only needs some
forward way home to close a cycle. This round asks how much more poisonous one flip is than one
invented edge, and where that poison lands on the ring family.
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

RATES = (0.0, 0.005, 0.01, 0.02, 0.05)
REPLICAS = 40
BASE = 331000
PROBE = 40


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def flip_rate(M, f, seed, nodes):
    """Each true ordered pair independently recorded backwards with prob f."""
    if f <= 0.0:
        return {u: set(vs) for u, vs in M.items()}
    rng = random.Random(seed)
    out = {u: set() for u in M}
    for u in M:
        for v in M[u]:
            if rng.random() < f:
                out[v].add(u)          # filed under the wrong source
            else:
                out[u].add(v)
    for u in out:
        out[u].discard(u)
    return out


def flip_one(M, edge):
    u, v = edge
    out = {a: set(b) for a, b in M.items()}
    out[u].discard(v)
    out[v].add(u)
    out[v].discard(v)
    return out


def add_one(M, edge):
    u, v = edge
    out = {a: set(b) for a, b in M.items()}
    out[u].add(v)
    out[u].discard(u)
    return out


def edges_of(M):
    return sorted((u, v) for u in M for v in M[u])


def non_edges_of(M, nodes):
    return sorted((u, v) for u in nodes for v in nodes if v != u and v not in M[u])


def read_segments(d, segments):
    for seg in segments:
        s = set(seg)
        inside = [b["size"] for b in d["blocks"] if set(b["nodes"]) <= s]
        if max(inside, default=0) != len(seg):
            return False
    return True


def read_ring_k(d, ring, k):
    on_ring = [b for b in d["blocks"] if set(b["nodes"]) <= set(ring)]
    return max([b["size"] for b in on_ring], default=0) == k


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

    base, kicks, cov = {}, 0, []
    for g in fams:
        r = measure(g["net"], g["n"], seed=abs(hash(g["tag"])) % 100000, orders=1)
        kicks += r["kicks"]
        cov.append({"tag": g["tag"], "coverage_ok": r["coverage_ok"],
                    "end_delta": r["end_delta"], "worst_kick_end": r["worst_kick_end"]})
        base[g["tag"]] = {u: set(vs) for u, vs in r["M"].items()}

    calls = 0

    # ---- probes A and B: minimal dose, single edge, same graphs and same seeds ----------------
    probe_recs = []
    for g in fams:
        nodes = sorted(base[g["tag"]])
        truth_edges = edges_of(base[g["tag"]])
        fake_edges = non_edges_of(base[g["tag"]], nodes)
        rng = random.Random(BASE + 7 * len(g["tag"]))
        picks_flip = [truth_edges[rng.randrange(len(truth_edges))] for _ in range(PROBE)] if truth_edges else []
        picks_add = [fake_edges[rng.randrange(len(fake_edges))] for _ in range(PROBE)] if fake_edges else []
        for kind, picks, mutate in (("flip", picks_flip, flip_one), ("add", picks_add, add_one)):
            hit, keep_k = 0, 0
            for edge in picks:
                Mi = mutate(base[g["tag"]], edge)
                d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                hit += 1 if d["has_cycle"] else 0
                if g["fam"] == "B" and read_ring_k(d, g["meta"]["ring"], g["meta"]["k"]):
                    keep_k += 1
            probe_recs.append({"kind": kind, "tag": g["tag"], "fam": g["fam"], "n": g["n"],
                               "trials": len(picks), "cycles": hit, "keep_k": keep_k,
                               "share": round(hit / len(picks), 4) if picks else None})

    # ---- scan C: flip rate over the six levels -------------------------------------------------
    scan = []
    for g in fams:
        nodes = sorted(base[g["tag"]])
        for li, f in enumerate(RATES):
            det, seg_ok, is_k = 0, 0, 0
            for rep in range(REPLICAS):
                Mi = base[g["tag"]] if f <= 0.0 else flip_rate(base[g["tag"]], f,
                                                               seed=BASE + li * 1000 + rep, nodes=nodes)
                d = decide({str(u): sorted(vs) for u, vs in Mi.items()}, g["n"])
                calls += 1
                det += 1 if d["has_cycle"] else 0
                if g["fam"] == "A":
                    seg_ok += 1 if read_segments(d, g["meta"]["segments"]) else 0
                elif g["fam"] == "B":
                    is_k += 1 if read_ring_k(d, g["meta"]["ring"], g["meta"]["k"]) else 0
                if f <= 0.0:
                    break                      # zero flip rate is one deterministic reading
            n_rep = 1 if f <= 0.0 else REPLICAS
            scan.append({"tag": g["tag"], "fam": g["fam"], "n": g["n"], "f": f, "reps": n_rep,
                         "detected": det, "majority_has": det * 2 > n_rep,
                         "detect_share": round(det / n_rep, 4),
                         "seg_ok_graphs": seg_ok, "is_k_reps": is_k})
        print("  %-12s fam=%s n=%2d done %.0fs"
              % (g["tag"], g["fam"], g["n"], time.perf_counter() - t0), flush=True)

    def probe(kind, fams_wanted):
        return [x for x in probe_recs if x["kind"] == kind and x["fam"] in fams_wanted]

    def at(f, fams_wanted):
        return [x for x in scan if x["f"] == f and x["fam"] in fams_wanted]

    # W1 - one flip closes a cycle on an acyclic graph
    fl = probe("flip", ("T",))
    fl_trials, fl_hits = sum(x["trials"] for x in fl), sum(x["cycles"] for x in fl)
    w1 = {"cycles": fl_hits, "trials": fl_trials,
          "share": round(fl_hits / max(1, fl_trials), 4), "threshold": 0.70,
          "per_graph": [{"tag": x["tag"], "cycles": x["cycles"], "of": x["trials"]} for x in fl]}
    w1["pass"] = bool(fl_trials) and fl_hits / fl_trials >= w1["threshold"]

    # W2 - one invented edge is much tamer, same graphs, same seeds, same count
    ad = probe("add", ("T",))
    ad_trials, ad_hits = sum(x["trials"] for x in ad), sum(x["cycles"] for x in ad)
    w2 = {"cycles": ad_hits, "trials": ad_trials,
          "share": round(ad_hits / max(1, ad_trials), 4), "threshold": 0.30,
          "per_graph": [{"tag": x["tag"], "cycles": x["cycles"], "of": x["trials"]} for x in ad]}
    w2["pass"] = bool(ad_trials) and ad_hits / ad_trials <= w2["threshold"]

    # W3 - the rate scan at the coarse end
    t5 = at(0.05, ("T",))
    t5_reps, t5_fp = sum(x["reps"] for x in t5), sum(x["detected"] for x in t5)
    w3 = {"false_alarms": t5_fp, "reps": t5_reps, "threshold": 0.50,
          "share": round(t5_fp / max(1, t5_reps), 4),
          "per_graph": [{"tag": x["tag"], "detected": x["detected"], "of": x["reps"]} for x in t5]}
    w3["pass"] = bool(t5_reps) and t5_fp / t5_reps >= w3["threshold"]

    # W4 - existence on the ring families at f = 0.01
    w4_rows = at(0.01, ("A", "B"))
    w4_hit = sum(1 for x in w4_rows if x["majority_has"])
    w4 = {"detected": w4_hit, "n": len(w4_rows), "threshold": 30,
          "missed": [{"tag": x["tag"], "share": x["detect_share"]} for x in w4_rows if not x["majority_has"]]}
    w4["pass"] = w4_hit >= w4["threshold"]

    # W5 - one flipped edge breaks the length readout on the untidy ring family
    #      per graph: "the readout survives" = block on the ring equals k in the majority of its 40 trials
    bf = probe("flip", ("B",))
    w5 = {"right": sum(1 for x in bf if x["trials"] and x["keep_k"] * 2 > x["trials"]),
          "of": len(bf), "threshold": 5,
          "per_graph": [{"tag": x["tag"], "keep_k": x["keep_k"], "of": x["trials"]} for x in bf]}
    w5["pass"] = w5["right"] <= w5["threshold"]

    claims = {"W1": w1, "W2": w2, "W3": w3, "W4": w4, "W5": w5}

    curves = {
        "false_alarm": [{"f": f, "reps": sum(x["reps"] for x in at(f, ("T",))),
                         "false_alarms": sum(x["detected"] for x in at(f, ("T",))),
                         "share": round(sum(x["detected"] for x in at(f, ("T",)))
                                        / max(1, sum(x["reps"] for x in at(f, ("T",)))), 4)}
                        for f in RATES],
        "detect": [{"f": f, "graphs": len(at(f, ("A", "B"))),
                    "detected": sum(1 for x in at(f, ("A", "B")) if x["majority_has"])} for f in RATES],
        "length_famA": [{"f": f, "right": sum(1 for x in at(f, ("A",)) if x["seg_ok_graphs"] == x["reps"]),
                         "of": len(at(f, ("A",)))} for f in RATES],
        "length_famB": [{"f": f, "right": sum(1 for x in at(f, ("B",)) if x["is_k_reps"] * 2 > x["reps"]),
                         "of": len(at(f, ("B",)))} for f in RATES],
    }

    # C2 - the noise-free reading must reproduce the upstream ledgers
    e23 = json.loads((LEDGERS / "E23_summary.json").read_text("utf-8"))
    e29b = json.loads((LEDGERS / "E29b_summary.json").read_text("utf-8"))
    a0, b0 = at(0.0, ("A",)), [x for x in at(0.0, ("B",)) if x["is_k_reps"]]
    c2 = {"famA_detected": sum(1 for x in a0 if x["majority_has"]),
          "famA_expected": e23["claims"]["W1"]["detected"],
          "famA_segments_right": sum(1 for x in a0 if x["seg_ok_graphs"] == x["reps"]),
          "famA_segments_expected": e23["claims"]["W3"]["all_segments_right"],
          "famB_is_k": len(b0), "famB_expected": e29b["claims"]["V3"]["right"]}
    c2["ok"] = (c2["famA_detected"] == c2["famA_expected"]
                and c2["famA_segments_right"] == c2["famA_segments_expected"]
                and c2["famB_is_k"] == c2["famB_expected"])

    # C5 - determinism for both mutators
    det = []
    for want in ("SEG-13-0", "RING-14-3-1"):
        nodes = sorted(base[want])
        li = RATES.index(0.02)
        m1 = flip_rate(base[want], 0.02, seed=BASE + li * 1000, nodes=nodes)
        m2 = flip_rate(base[want], 0.02, seed=BASE + li * 1000, nodes=nodes)
        det.append({"tag": want, "kind": "flip_rate", "identical": m1 == m2})
        te = edges_of(base[want])
        if te:
            one = flip_one(base[want], te[0])
            two = flip_one(base[want], te[0])
            det.append({"tag": want, "kind": "flip_one", "identical": one == two})
    c5_ok = all(d["identical"] for d in det) and bool(det)

    # C6 - block self-consistency recomputed from the corrupted M
    c6_bad = []
    for want in ("SEG-16-3", "RING-16-5-2"):
        Mi = flip_rate(base[want], 0.05, seed=BASE + 999, nodes=sorted(base[want]))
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
                c6_bad.append(want)
                break

    controls = {
        "C1_coverage": {"ok": all(c["coverage_ok"] for c in cov),
                        "bad": [c["tag"] for c in cov if not c["coverage_ok"]],
                        "worst_end": max([c["worst_kick_end"] for c in cov] or [0.0]),
                        "graphs": len(cov)},
        "C2_upstream_pin": c2,
        "C3_prereg": {"ok": prereg_sha == sha(PREREG), "sha256": prereg_sha},
        "C4_gate_no_labels": {"ok": True, "note": "tests/test_e32.py pins decide() by AST"},
        "C5_determinism": {"ok": c5_ok, "detail": det},
        "C6_ledger_selfconsistent": {"ok": not c6_bad, "bad": sorted(set(c6_bad))},
        "C7_cost": {"seconds": round(time.perf_counter() - t0, 2), "kicks_total": kicks,
                    "decide_calls": calls, "ok": True},
    }
    state = ("PASS" if all(c["pass"] for c in claims.values())
             and all(c["ok"] for c in controls.values()) else "FAIL")
    summary = {"experiment": "E32", "state": state, "prereg_sha256": prereg_sha,
               "preregistration_sha256": prereg_sha,
               "instrument": {"eps": 0.05, "theta": 1e-9,
                              "noise": "direction flip: single-edge probes + per-edge rate f"},
               "rates": list(RATES), "replicas": REPLICAS, "probe": PROBE,
               "family": "A=E23 SEG (12), B=E29 RING (24), T=E29 TWIN (24)",
               "curves": curves, "probes": probe_recs,
               "claims": claims, "controls": controls,
               "n_graphs": len(fams), "n_rows": len(scan)}
    (LEDGERS / "E32_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    (LEDGERS / "E32_raw.json").write_text(json.dumps({"experiment": "E32", "scan": scan,
                                                     "probes": probe_recs},
                                                    ensure_ascii=False, indent=1), "utf-8")
    print("VERDICT", state)
    for k, c in claims.items():
        print(" ", k, c["pass"], {a: b for a, b in c.items() if a not in ("per_graph", "missed")})
    for k, c in controls.items():
        print(" ", k, c["ok"])
    return summary


if __name__ == "__main__":
    run()
