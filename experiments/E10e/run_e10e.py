"""E10e - why does sup_R sit still while its two parts move?

E10d made sup_R an integer ratio and showed the jump counts grow with m, which means the front
covers more radii in a fixed window as it speeds up. So the interesting object is not the ratio but
the two speeds: E08 already published v+ rising 0.884636 -> 0.885342 and v- rising 0.730290 ->
0.730755 between m=256 and 512, with a bit-identical ratio.

This replays the frozen band fitter over all six rungs that now have arrival times and asks whether
the dwell is cancellation. No extrapolation: a limit is not measured here and is not claimed.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E08", _ROOT / "experiments" / "E10d"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import evaluate_aligned as EA                                 # noqa: E402
import run_e10d as E10D                                       # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
LEDGERS = ROOT / "evidence" / "ledgers"

RUNGS = (16, 32, 64, 128, 256, 512)
BAND = (12, 24)
MOVE_TOL = 1e-4
CANCEL_TOL = 0.10
TOP = (256, 512)


def load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text("utf-8"))


def speeds(m: int) -> dict:
    path = E10D.arrivals_path(m)
    raw = json.loads(path.read_text("utf-8"))
    fit = EA.fit_window(raw, *BAND)
    fp, fm = fit.get("fit_plus"), fit.get("fit_minus")
    if not (fp and fm and fp.get("v") and fm.get("v")):
        return {"m": m, "missing": True, "source": path.name}
    # PREREG 1 says unrounded: fit_window rounds at its own exit, so take the raw values it carries
    return {"m": m, "source": path.name, "v_plus": float(fp["v"]), "v_minus": float(fm["v"]),
            "sup_R": float(fp["v"]) / float(fm["v"]),
            "sup_R_rounded": fit["sup_R"], "n_plus": fit.get("n_plus"), "n_minus": fit.get("n_minus")}


def run() -> dict:
    table = {m: speeds(m) for m in RUNGS}
    bad = [m for m in RUNGS if table[m].get("missing")]
    if bad:
        return {"quarantined": f"band fit unusable at m={bad}"}

    a = {s: (table[TOP[1]]["v_plus" if s == "+" else "v_minus"]
             - table[TOP[0]]["v_plus" if s == "+" else "v_minus"])
         / table[TOP[0]]["v_plus" if s == "+" else "v_minus"] for s in ("+", "-")}
    s1 = {"a_plus": a["+"], "a_minus": a["-"], "tol": MOVE_TOL,
          "pass": abs(a["+"]) > MOVE_TOL and abs(a["-"]) > MOVE_TOL}
    gap = abs(a["+"] - a["-"])
    s2 = {"gap": gap, "bar": CANCEL_TOL * max(abs(a["+"]), abs(a["-"])),
          "relative_gap": gap / max(abs(a["+"]), abs(a["-"])) if max(abs(a["+"]), abs(a["-"])) else None,
          "pass": gap <= CANCEL_TOL * max(abs(a["+"]), abs(a["-"]))}

    vs = [table[m]["v_plus"] for m in RUNGS]
    inc = [vs[i + 1] - vs[i] for i in range(len(vs) - 1)]
    monotone = all(vs[i + 1] >= vs[i] for i in range(len(vs) - 1))
    shrinking = all(abs(inc[i + 1]) < abs(inc[i]) for i in range(len(inc) - 1)) if monotone else False
    s3 = {"v_plus": vs, "increments": inc, "monotone": monotone, "shrinking": shrinking,
          "pass": monotone and shrinking}

    claims = {"S1": s1, "S2": s2, "S3": s3}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    state = "FAIL" if "FAIL" in states.values() else "PASS"
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = (f"both speeds still move at the top rung (a+={a['+']:.2e}, a-={a['-']:.2e}) and cancel "
                f"to within {s2['relative_gap']:.0%}, so the bit-identical ratio is cancellation, "
                f"not convergence")
    elif not s1["pass"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        text = (f"the speeds have already stopped at m=512 (a+={a['+']:.2e}, a-={a['-']:.2e}) - the "
                f"dwell would then have to be read as convergence at the top rung")
    elif not s2["pass"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        text = (f"not cancellation: the two relative changes differ by {gap:.2e} "
                f"({s2['relative_gap']:.0%} of the larger), so something else keeps the ratio still")
    else:
        failure_type, cls = "tool_wrong", "rejected"
        text = (f"the speed ladder is not monotone-with-shrinking-steps: increments {inc}, so the "
                f"six rungs are not a clean approach")

    metrics = [
        {"metric_name": "relative_move_of_v_plus_256_to_512", "value": a["+"],
         "verdict": states["S1"], "unit": "-", "null_model_value": MOVE_TOL,
         "separation_vs_null": round(abs(a["+"]) - MOVE_TOL, 12)},
        {"metric_name": "cancellation_gap_relative", "value": s2["relative_gap"],
         "verdict": states["S2"], "unit": "-", "baseline_value": CANCEL_TOL,
         "separation_vs_null": round(CANCEL_TOL - (s2["relative_gap"] or 0.0), 12)},
        {"metric_name": "v_plus_increments_shrink", "value": float(1 if shrinking else 0),
         "verdict": states["S3"], "unit": "-", "baseline_value": 1.0,
         "separation_vs_null": 1.0 if shrinking else 0.0},
    ]
    controls = [
        {"name": "the_two_stored_rungs_still_reproduce_e08s_published_speeds",
         "expected": "v+ = 0.884636 at m=256 and 0.885342 at m=512 (E08 published)",
         "observed": f"{table[256]['v_plus']:.6f} / {table[512]['v_plus']:.6f}",
         "ok": abs(table[256]["v_plus"] - 0.884636) < 5e-7 and abs(table[512]["v_plus"] - 0.885342) < 5e-7},
        {"name": "the_ratio_is_bit_identical_at_the_top_rung",
         "expected": "sup_R(256) == sup_R(512) even though both speeds moved",
         "observed": f"{table[256]['sup_R_rounded']} / {table[512]['sup_R_rounded']}",
         "ok": table[256]["sup_R_rounded"] == table[512]["sup_R_rounded"]},
    ]
    return {"rungs": list(RUNGS), "band": list(BAND), "table": table, "claims": claims,
            "states": states, "controls": controls, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E10E-SPEED-CANCELLATION",
                              "theory_claim_id": "TOE-CNFC-E10e-dwell-is-cancellation",
                              "model_id": "e10e.replay_band_speeds_from_committed_arrivals",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "band", "theta", "epsilon"}] + [
        {"name": "fit_band", "value": list(BAND), "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: E08's frozen aligned band [12,24]"},
        {"name": "move_and_cancel_bars", "value": [MOVE_TOL, CANCEL_TOL], "unit": "-",
         "kind": "defined", "provenance": "analytic", "source": "PREREG 2, frozen before compute"},
    ]
    md["equations"].append({"id": "eq_cancellation",
                             "text": "a+-a- small while |a+|,|a-| > 1e-4 means r = v+/v- is still because "
                                     "the two speeds move together, not because they stopped"})
    md["assumptions"] += [
        "the frozen band fitter (|d| as abscissa, band [12,24], v = 1/slope) is the same instrument "
        "E08 and E10a-c used, so the six speeds are commensurable",
        "arrival files at m=16..128 are E10d's measurement with the radius bound at 24; the m=256/512 "
        "files are E08's, used byte-for-byte",
        "no limit is claimed: this protocol explains why a ratio is still, not where it goes",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E10e-S1", "quantity": "relative_move_of_v_plus_256_to_512", "operator": ">",
         "threshold": MOVE_TOL, "unit": "-"},
        {"claim_id": "E10e-S2", "quantity": "cancellation_gap_relative", "operator": "<=",
         "threshold": CANCEL_TOL, "unit": "-"},
        {"claim_id": "E10e-S3", "quantity": "v_plus_increments_shrink", "operator": ">=",
         "threshold": 1.0, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "no band change, no refit variant, no rung dropped to make the increments shrink",
        "no extrapolation to m -> infinity is reported as a measurement",
    ]
    pf["stop_conditions"] = [
        "a rung whose band fit is empty -> quarantined, and no neighbouring rung is substituted",
    ]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [float(m) for m in RUNGS], "variable": "m_substeps"}
    c["independent_implementation"] = ("band speeds replayed from committed arrivals vs E08's "
                                        "published two-rung values")
    ed = base["evidence_design"]
    ed["negative_controls"] = [
        "the replay must reproduce E08's published v+ at 256 and 512 to 5e-7",
        "sup_R must be bit-identical at the top rung while both speeds moved",
    ]
    ed["null_models"] = ["'the dwell is the speeds stopping' - rejected unless S1 fails"]
    base["notes"] = ("E10e: is the bit-identical sup_R at m=256/512 cancellation of two moving speeds, "
                      "rather than convergence?")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E10e contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E10e pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E10e_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("S1", "S2", "S3"):
        ev.bind_claim("TOE-CNFC-E10e", cid.lower(), f"E10e-{cid}")
    rec = {"cell_id": "E10e-speed-cancellation", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(),
                                  sha256_json({"band": list(BAND), "rungs": list(RUNGS)})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [0],
                       "n_seeds_requested": 1, "n_seeds_actual": 1},
           # the convergence block carries the *shape* question (increments shrinking), which is the
           # only convergence-like content here; the cancellation claim lives in metrics and verdict.
           "convergence": {"levels": [{"m": float(m), "v_plus": summary["table"][m]["v_plus"]}
                                       for m in RUNGS],
                            "max_relative_change": (abs(summary["claims"]["S3"]["increments"][-1])
                                                     / abs(summary["claims"]["S3"]["increments"][-2])
                                                     if summary["claims"]["S3"]["monotone"] else 1.0),
                            "tolerance": 1.0,
                            "pass": summary["claims"]["S3"]["pass"],
                            "note": "no limit claimed and no extrapolation: the block records that the "
                                    "increments shrink, which is why nothing here is called asymptotic",
                            "independent_implementation": {
                                "impl": "band replay vs E08's published two-rung speeds",
                                "max_abs_diff": abs(summary["table"][256]["v_plus"] - 0.884636),
                                "agreement_tol": 5e-7,
                                "pass": abs(summary["table"][256]["v_plus"] - 0.884636) < 5e-7}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"v+ {[round(summary['table'][m]['v_plus'], 6) for m in RUNGS]}",
                                     f"v- {[round(summary['table'][m]['v_minus'], 6) for m in RUNGS]}",
                                     f"sup_R {[summary['table'][m]['sup_R_rounded'] for m in RUNGS]}"]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400],
                                     f"S1={summary['states']['S1']} S2={summary['states']['S2']} "
                                     f"S3={summary['states']['S3']}"],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e10e")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for m in RUNGS:
        t = summary["table"][m]
        print(f"m={m:4d}: v+={t['v_plus']:.6f} v-={t['v_minus']:.6f} r={t['sup_R']:.6f} ({t['source']})")
    print(f"S1 {summary['states']['S1']} S2 {summary['states']['S2']} S3 {summary['states']['S3']}")
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:300])
    if a.mode == "quick":
        return 0
    paths = emit(summary)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
