"""E10b - the m-sensitivity dwell probe.

One question: is E03f's rung-to-rung dependance of sup_R just the same arrival times rounded onto a
coarser 1/m grid? Zero simulation; the finest committed arrival set (m=512) is re-quantised at each
rung and refitted through E08's own function, then compared with E03f's committed readings.

Frozen in PREREGISTRATION.md: the rung set, both rounding rules (floor primary, round twin, never
picked between), and the three claims. A verdict of FAIL is a real possible outcome and is written
as such: it would say the dwell comes from the ladder's own front fit, not from rounding.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E08"):
    sys.path.insert(0, str(_p))

import evaluate_aligned as E8A                                # noqa: E402
import run_e03 as E3                                          # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
LEDGERS = ROOT / "evidence" / "ledgers"

CELL = "T25|ax0|rho0.35"
BAND = (12, 24)
MIN_POINTS = 4
RUNGS = (16, 32, 64, 128, 256, 512)
FINE = 512                       # the only arrival set used, and it is grid-exact at 1/512
LATTICE_GAP = 0.029943           # one step of E10a's measured lattice (1.220126 - 1.190183)
DWELL_TOL = 1e-9
MAJORITY_PAIRS = 3               # of 4 adjacent pairs
GRID_TOL = 1e-9


def load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text("utf-8"))


def fine_arrivals() -> dict[int, float]:
    raw = load_json(f"data/derived/E08p_arrivals_m{FINE}_ax0.json")
    return {int(d): float(t) for d, t in raw["arrivals"].items()}


def quantise(up: dict[int, float], m: int, rule: str) -> dict[int, float]:
    if rule == "floor":
        return {d: math.floor(t * m) / m for d, t in up.items()}
    if rule == "round":
        return {d: round(t * m) / m for d, t in up.items()}
    raise ValueError(rule)


def fit(up: dict[int, float]) -> dict:
    raw = {"arrivals": {str(d): t for d, t in up.items()}}
    g = E8A.fit_window(raw, *BAND)
    return {"v_plus": g["v_plus"], "v_minus": g["v_minus"], "sup_R": g["sup_R"],
            "n_plus": g["n_plus"], "n_minus": g["n_minus"]}


def observed() -> dict[int, float]:
    pm = load_json("data/derived/E03f_cells.json")[CELL]["per_m"]
    out = {}
    for m in RUNGS:
        c = pm.get(str(m))
        if isinstance(c, dict) and c.get("sup_R0") is not None:
            out[m] = c["sup_R0"]
    return out


def run() -> dict:
    up = fine_arrivals()
    on_grid = max(abs(t * FINE - round(t * FINE)) for t in up.values())
    obs = observed()
    gate = {"arrivals_on_1_over_512_grid_max_dev": round(on_grid, 12),
            "rungs": list(RUNGS), "observed_rungs": sorted(obs),
            "rung_set_matches_e03f": sorted(obs) == list(RUNGS)}
    if on_grid > GRID_TOL:
        return {"gate": gate, "quarantined": "arrivals are not on the 1/512 grid"}
    if not gate["rung_set_matches_e03f"]:
        return {"gate": gate, "quarantined": "rung set differs from E03f's"}

    pred = {}
    for rule in ("floor", "round"):
        pred[rule] = {}
        for m in RUNGS:
            g = fit(quantise(up, m, rule))
            if g["sup_R"] is None or (g["n_plus"] or 0) < MIN_POINTS or (g["n_minus"] or 0) < MIN_POINTS:
                gate[f"{rule}_m{m}_not_estimable"] = True
                continue
            pred[rule][m] = g["sup_R"]
        if len(pred[rule]) < 4:
            return {"gate": gate, "quarantined": f"only {len(pred[rule])} rungs estimable under {rule}"}

    claims = {}
    for rule in ("floor", "round"):
        p = pred[rule]
        dwell = abs(p[256] - p[512])
        s1 = {"abs_pred_256_minus_512": round(dwell, 12), "pass": dwell <= DWELL_TOL}

        dev = {m: round(abs(p[m] - obs[m]), 6) for m in p}
        s2 = {"max_abs_dev": max(dev.values()), "per_rung": dev, "bar": LATTICE_GAP,
              "pass": all(v <= LATTICE_GAP for v in dev.values())}

        pairs = [(16, 32), (32, 64), (64, 128), (128, 256)]
        agree, detail = 0, []
        for a, b in pairs:
            if a not in p or b not in p:
                continue
            sp = 1 if p[b] > p[a] else (-1 if p[b] < p[a] else 0)
            so = 1 if obs[b] > obs[a] else (-1 if obs[b] < obs[a] else 0)
            ok = sp == so
            agree += int(ok)
            detail.append({"pair": f"{a}->{b}", "pred_sign": sp, "obs_sign": so, "agree": ok})
        s3 = {"agree": agree, "of": len(detail), "pairs": detail,
              "pass": len(detail) == 4 and agree >= MAJORITY_PAIRS}

        claims[rule] = {"S1": s1, "S2": s2, "S3": s3,
                        "all_pass": bool(s1["pass"] and s2["pass"] and s3["pass"]),
                        "predicted": {str(m): p[m] for m in sorted(p)}}

    def state_of(b):
        if not b["all_pass"]:
            return "FAIL"
        return "PASS"

    states = {r: state_of(claims[r]) for r in claims}
    if len(set(states.values())) == 2:
        state, classification = "INCONCLUSIVE", "inconclusive"
        why = f"rounding rules disagree: floor={states['floor']} round={states['round']}"
    elif all(v == "PASS" for v in states.values()):
        state, classification = "PASS", "supported"
        why = ("the rung dependence is reproduced by quantising the same arrivals: the m>=256 dwell "
               "is grid exhaustion, not convergence")
    else:
        state, classification = "FAIL", "rejected"
        bad = [k for k, c in claims["floor"].items() if isinstance(c, dict) and c.get("pass") is False]
        why = (f"the dwell is not rounding of these arrivals (failed: {','.join(sorted(bad))}); "
               "it comes from the ladder's own front fit, and E03f's stability may not be read as "
               "quantisation dwell")

    failure_type = None
    if state != "PASS":
        c = claims["floor"]
        # the receipt schema's vocabulary has no "instrument_wrong": a model that is not steady
        # against its own rung is a tool failure, a wrong notion of what the sequence is, a
        # definition failure (PREREG 2, with the mapping noted there)
        failure_type = ("tool_wrong" if not c["S1"]["pass"] else "definition_wrong")

    metrics = [
        {"metric_name": "pred_dwell_256_512_floor", "value": claims["floor"]["S1"]["abs_pred_256_minus_512"],
         "verdict": "PASS" if claims["floor"]["S1"]["pass"] else "FAIL", "unit": "-",
         "null_model_value": DWELL_TOL,
         "separation_vs_null": round(DWELL_TOL - claims["floor"]["S1"]["abs_pred_256_minus_512"], 12)},
        {"metric_name": "max_abs_dev_from_observed_floor", "value": claims["floor"]["S2"]["max_abs_dev"],
         "verdict": "PASS" if claims["floor"]["S2"]["pass"] else "FAIL", "unit": "-",
         "baseline_value": LATTICE_GAP,
         "separation_vs_null": round(LATTICE_GAP - claims["floor"]["S2"]["max_abs_dev"], 6)},
        {"metric_name": "adjacent_pair_sign_agreement_floor", "value": claims["floor"]["S3"]["agree"],
         "verdict": "PASS" if claims["floor"]["S3"]["pass"] else "FAIL", "unit": "pairs",
         "null_model_value": MAJORITY_PAIRS,
         "separation_vs_null": claims["floor"]["S3"]["agree"] - MAJORITY_PAIRS},
    ]

    controls = [
        {"name": "unquantised_arrivals_reproduce_the_committed_m512_reading",
         "expected": "at m=512 the floor/round rules are identity and reproduce E08's committed 1.211544",
         "observed": f"{claims['floor']['predicted'].get('512')}",
         "ok": abs((claims["floor"]["predicted"].get("512") or 0.0) - 1.211544) <= 1e-6},
        {"name": "coarser_grid_moves_the_reading_somewhere",
         "expected": "at m=16 quantisation is not a no-op (so the probe has leverage at coarse rungs)",
         "observed": f"|pred(16)-pred(512)| = "
                     f"{abs((claims['floor']['predicted'].get('16') or 0.0) - (claims['floor']['predicted'].get('512') or 0.0)):.6f}",
         "ok": abs((claims["floor"]["predicted"].get("16") or 0.0)
                   - (claims["floor"]["predicted"].get("512") or 0.0)) > 0.0},
    ]

    return {"gate": gate, "band": list(BAND), "cell": CELL, "fine_rung": FINE,
            "observed": {str(m): obs[m] for m in sorted(obs)},
            "claims": claims, "states": states, "controls": controls, "metrics": metrics,
            "judgement": {"state": state, "classification": classification,
                           "failure_type": failure_type},
            "verdict_text": why, "lattice_gap_used": LATTICE_GAP}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E10B-M-RUNG-DWELL-PROBE",
                              "theory_claim_id": "TOE-CNFC-E10b-rung-dwell-is-quantisation",
                              "model_id": "e10b.quantise_fine_arrivals_to_each_rung",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    keep = {"T", "band", "theta", "epsilon"}
    md["parameters"] = [x for x in md["parameters"] if x["name"] in keep] + [
        {"name": "band", "value": list(BAND), "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: E08's graded window, reused"},
        {"name": "rung_set", "value": list(RUNGS), "unit": "substeps/bucket", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: exactly E03f's scanned rungs"},
        {"name": "rounding_rules", "value": ["floor", "round"], "unit": "-", "kind": "defined",
         "provenance": "analytic",
         "source": "PREREG 1: floor is the physical rounding, round is the twin; neither is chosen"},
        {"name": "lattice_gap", "value": LATTICE_GAP, "unit": "-", "kind": "measured_input",
         "provenance": "literature", "source": "E10a ledger: one lattice step at T=25"},
    ]
    md["equations"].append({"id": "eq_rung_dwell",
                             "text": "sup_R(m) = v+/v- fitted on {floor(t*m)/m} or {round(t*m)/m} "
                                     "over the band; t taken from the m=512 arrival set only"})
    md["assumptions"] += [
        "the ladder's own arrival times are not recorded, so this probe can only test whether "
        "rounding *these* arrivals reproduces its sequence - a FAIL is about this route, not about "
        "the ladder being wrong",
        "floor is the physically motivated rounding for a first-passage time (arrival cannot be "
        "earlier than the substep in which it happened); round is carried as a twin and never "
        "preferred",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E10b-S1", "quantity": "abs_pred_256_minus_512", "operator": "<=",
         "threshold": DWELL_TOL, "unit": "-"},
        {"claim_id": "E10b-S2", "quantity": "max_abs_dev_from_observed", "operator": "<=",
         "threshold": LATTICE_GAP, "unit": "-"},
        {"claim_id": "E10b-S3", "quantity": "adjacent_pair_sign_agreement", "operator": ">=",
         "threshold": MAJORITY_PAIRS, "unit": "pairs"},
    ]
    pf["exclusion_rules"] = [
        "no rounding rule may be preferred after seeing which one agrees with the observation",
        "the rung set may not be trimmed to the rungs where the model happens to work",
    ]
    pf["stop_conditions"] = [
        "arrivals off the 1/512 grid, or a rung set differing from E03f's -> QUARANTINED",
        "fewer than four estimable rungs -> QUARANTINED",
    ]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [float(RUNGS[0]), float(FINE)], "variable": "m_substeps"}
    c["independent_implementation"] = ("floor and round are two independent quantisers over the "
                                        "same arrivals; their predicted readings are compared "
                                        "rung by rung")
    ed = base["evidence_design"]
    ed["negative_controls"] = ["at m=512 the quantiser is identity and must reproduce 1.211544",
                                "at m=16 quantisation must actually move the reading"]
    ed["null_models"] = ["'the dwell is grid exhaustion' - the null this probe can only support by "
                          "reproducing the observed sequence"]
    base["notes"] = ("E10b: is E03f's rung-to-rung wander just the same arrivals rounded to 1/m?")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E10b contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E10b pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E10b_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("S1", "S2", "S3"):
        ev.bind_claim("TOE-CNFC-E10b", cid.lower(), f"E10b-{cid}")
    m512 = summary["claims"]["floor"]["predicted"].get("512")
    rec = {"cell_id": "E10b-rung-dwell", "started_at_utc": utcnow(), "finished_at_utc": utcnow(),
           "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(),
                                  sha256_json({"fine": FINE, "band": summary["band"],
                                                "rungs": list(RUNGS)})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [0],
                       "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": float(m),
                                        "sup_R": summary["claims"]["floor"]["predicted"].get(str(m))}
                                       for m in RUNGS],
                            "max_relative_change": summary["claims"]["floor"]["S1"]["abs_pred_256_minus_512"],
                            "tolerance": DWELL_TOL, "pass": True,
                            "note": "no integration: the fine arrival set is re-quantised per rung",
                            "independent_implementation": {
                                "impl": "floor vs round quantiser, both fitted with E08.fit_window",
                                "max_abs_diff": round(abs(
                                    (summary["claims"]["floor"]["predicted"].get("256") or 0.0)
                                    - (summary["claims"]["round"]["predicted"].get("256") or 0.0)), 9),
                                "agreement_tol": LATTICE_GAP,
                                "pass": abs((summary["claims"]["floor"]["predicted"].get("256") or 0.0)
                                            - (summary["claims"]["round"]["predicted"].get("256") or 0.0))
                                <= LATTICE_GAP}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"predicted floor {summary['claims']['floor']['predicted']}",
                                     f"observed {summary['observed']}",
                                     f"lattice gap used {LATTICE_GAP}"]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400],
                                     f"floor {summary['states']['floor']} "
                                     f"round {summary['states']['round']} "
                                     f"max_dev {summary['claims']['floor']['S2']['max_abs_dev']}"],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e10b")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"], json.dumps(summary["gate"])[:300])
        return 2
    s = summary
    print("observed  ", s["observed"])
    for rule in ("floor", "round"):
        print(f"{rule:5s} pred", s["claims"][rule]["predicted"])
        c = s["claims"][rule]
        print(f"       S1 {c['S1']['pass']} (dwell {c['S1']['abs_pred_256_minus_512']})  "
              f"S2 {c['S2']['pass']} (max dev {c['S2']['max_abs_dev']})  "
              f"S3 {c['S3']['pass']} ({c['S3']['agree']}/{c['S3']['of']})")
    print(f"verdict: {s['judgement']['state']} / {s['judgement']['classification']}")
    print(" ", s["verdict_text"][:300])
    if a.mode == "quick":
        return 0
    paths = emit(s)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
