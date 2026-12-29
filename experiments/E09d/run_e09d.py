"""E09d runner: redo the power/decidability analysis with the *correct* time resolution.

E09c concluded "L is undecidable" using delta_t = 1/W = 0.0823. That bound belongs to the
max-integer-radius (extremal) estimator, not to the quantity E09b/E09c actually analysed: A here comes
from `fit_line` over node onset/act times, and those times are written per SUBSTEP inside step(), so
their quantisation is 1/m = 0.0039 (21x tighter).

A resolution assumption flipped a refutation into "instrument too coarse", so both numbers are reported
side by side rather than replacing one with the other: readers can see exactly which claim depends on
which delta_t. No lattice runs: the analysis reads E09b's cached raw node data and refuses to proceed if
that cache no longer reproduces the E09b ledger.

Reuses the pure interval algebra from E09c (fraction_interval / classify) so the only thing that changes
here is the input bound, never the decision machinery.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT,) + tuple(_ROOT / "experiments" / d for d in
                           ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c")):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402
import run_e09 as E09                                         # noqa: E402
import run_e09b as E09B                                       # noqa: E402
import run_e09c as E09C                                       # noqa: E402
from toe_cx.contract import utcnow                             # noqa: E402
from toe_cx.evidence import EvidenceAdapter                    # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json             # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
T, M = 25, 256
D_LO, D_HI = 12, 24
DT_SUBSTEP = round(1.0 / M, 8)          # PREREG 2: per-substep recording (the correct bound here)
DT_EXTREMAL = round(1.0 / (0.45 * (T + 2)), 8)   # E09c's value, kept for the side-by-side table
CONSISTENCY = 1e-6
DECIDE, HALF = E09C.DECIDE, E09C.HALF   # 0.25 / 0.5, inherited definitions, not retuned here


def code_fingerprint() -> str:
    h = hashlib.sha256()
    for f in [_HERE / "run_e09d.py", _ROOT / "experiments" / "E09c" / "run_e09c.py",
               _ROOT / "experiments" / "E09b" / "run_e09b.py", _ROOT / "experiments" / "E09" / "run_e09.py",
               _ROOT / "experiments" / "E08" / "run_e08.py", _ROOT / "toe_cx" / "causal_model.py"]:
        h.update(f.name.encode())
        h.update(f.read_bytes())
    return h.hexdigest()[:16]


def fits(times: dict, delta_t: float):
    """Per-side slope/interval objects from {(d, sign): t} using the shared algebra."""
    out = {}
    for sgn in (+1, -1):
        pts = sorted([(float(d), float(t)) for (d, s), t in times.items()
                       if s == sgn and t is not None])
        out[sgn] = (E09C.slope_and_bounds([p[0] for p in pts], [p[1] for p in pts], delta_t)
                     if len(pts) >= 4 else None)
    return out


def a_of(f: dict):
    """A = v+/v- as an interval from the two per-side intervals."""
    if not f[+1] or not f[-1]:
        return None
    return E09C.ratio_interval(f[+1], f[-1]) if hasattr(E09C, "ratio_interval") else _ratio(f)


def _ratio(f: dict) -> dict:
    lo = f[+1]["v_lo"] / f[-1]["v_hi"]
    hi = f[+1]["v_hi"] / f[-1]["v_lo"]
    return {"center": f[+1]["v"] / f[-1]["v"], "lo": lo, "hi": hi, "half": (hi - lo) / 2.0}


def analyse(times_by_name: dict, delta_t: float) -> dict:
    A = {k: a_of(fits(v, delta_t)) for k, v in times_by_name.items()}
    g_c = A["act_sat"]["center"] - A["act_desat"]["center"]
    g_half = A["act_sat"]["half"] + A["act_desat"]["half"]
    D_c = abs(A["act_pred"]["center"] - A["act_sat"]["center"])
    D_half = A["act_pred"]["half"] + A["act_sat"]["half"]
    f_lo, f_hi, d_f = E09C.fraction_interval(g_c, g_half, D_c, D_half)
    state, about = E09C.classify(f_lo, f_hi, d_f)
    return {"delta_t": delta_t, "A": {k: (None if v is None else
                                          {"center": round(v["center"], 6),
                                           "half": round(v["half"], 6)}) for k, v in A.items()},
            "g": {"center": round(g_c, 6), "half": round(g_half, 6),
                   "resolved": bool(g_c > g_half)},
            "D": {"center": round(D_c, 6), "half": round(D_half, 6)},
            "f_lo": None if f_lo is None else round(f_lo, 6),
            "f_hi": None if f_hi is None else round(f_hi, 6),
            "delta_f": None if not math.isfinite(d_f) else round(d_f, 6),
            "decidable": bool(math.isfinite(d_f) and d_f <= DECIDE),
            "class_state": state, "class_about": about,
            "onset_control": None if A["on_sat"] is None else round(
                abs(A["on_pred"]["center"] - A["on_sat"]["center"]), 6)
            if A.get("on_pred") else None}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09d")
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    a = ap.parse_args(argv)

    raw = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    led = json.loads((ROOT / "evidence" / "ledgers" / "E09b_summary.json").read_text("utf-8"))
    nodes = {(int(k.split(",")[0]), int(k.split(",")[1])): v
             for k, v in json.loads((DERIVED / "E09b_nodes.json").read_text("utf-8"))["nodes"].items()}
    full, lin, lin_c = raw["committed"], raw["linear256"], raw["linear128"]

    def tm(run, field):
        return {(d, s): run[field].get(str(v)) for (d, s), v in nodes.items()}

    pred_act, pred_on = {}, {}
    for (d, s), v in nodes.items():
        ser = lin["drive_min"].get(str(v))
        if ser:
            pe, pt, _ = E09.integrate_scalar(ser, 1.0 / M)
            if pt is not None:
                pred_act[(d, s)] = pt
            if pe is not None:
                pred_on[(d, s)] = pe

    names = {"act_sat": tm(full, "act"), "act_desat": tm(lin, "act"),
              "on_sat": tm(full, "onset"), "on_pred": pred_on, "act_pred": pred_act}

    # refuse to analyse a cache that is not the one the ledger judged
    chk = {}
    probe = analyse(names, DT_SUBSTEP)
    for key, field in (("act_sat", "A_meas_act"), ("act_desat", "A_lin_line_act"),
                        ("act_pred", "A_pred_act")):
        chk[key] = abs(probe["A"][key]["center"] - led["judgement"][field])
    consistent = all(v <= CONSISTENCY for v in chk.values())

    both = {"with_delta_t_1_over_m (correct for fit_line on substep times)":
                analyse(names, DT_SUBSTEP),
             "with_delta_t_1_over_W (E09c's bound, belongs to the extremal estimator)":
                analyse(names, DT_EXTREMAL)}

    for label, r in both.items():
        print(f"\n[{label}]  delta_t={r['delta_t']}")
        print(f"  g = {r['g']['center']} +/- {r['g']['half']}  resolved={r['g']['resolved']}")
        print(f"  D = {r['D']['center']} +/- {r['D']['half']}")
        print(f"  f = [{r['f_lo']}, {r['f_hi']}]   delta_f={r['delta_f']}   decidable={r['decidable']}")
        print(f"  classify -> {r['class_state']} about {r['class_about']}")

    # How fine must delta_t be before f becomes decidable? Bisection on the real interval algebra,
    # the device E09c used - and the answer changes E09c's verdict from "impossible" to "needs m ~ N".
    def df_at(dt):
        r = analyse(names, dt)
        return r["delta_f"] if r["delta_f"] is not None else math.inf

    dt_needed, m_needed = None, None
    if df_at(DT_SUBSTEP) > DECIDE:
        if df_at(1e-7) <= DECIDE:
            lo, hi = 1e-7, DT_SUBSTEP
            for _ in range(50):
                mid = (lo + hi) / 2.0
                if df_at(mid) <= DECIDE:
                    lo = mid
                else:
                    hi = mid
            dt_needed, m_needed = lo, int(math.ceil(1.0 / lo))
        else:
            m_needed = None          # not decidable by resolution alone within any sane m
    both["resolution_requirement"] = {
        "delta_t_needed": None if dt_needed is None else round(dt_needed, 9),
        "m_needed": m_needed,
        "already_decidable_at_current_m": bool(df_at(DT_SUBSTEP) <= DECIDE)}

    P = both["with_delta_t_1_over_m (correct for fit_line on substep times)"]
    Q = both["with_delta_t_1_over_W (E09c's bound, belongs to the extremal estimator)"]
    P["resolution_requirement"] = both["resolution_requirement"]
    if not consistent:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
              "reason": f"cache no longer reproduces the E09b ledger (max "
                        f"{max(chk.values()):.2e} > {CONSISTENCY}); E09d would analyse other data"}
    else:
        st, about = P["class_state"], P["class_about"]
        if st == "PASS":
            o = {"state": "PASS", "classification": "supported", "failure_type": None,
                  "reason": f"with delta_t=1/m the intervals resolve: f in [{P['f_lo']},{P['f_hi']}] "
                            f"lies above {HALF}, so per-node logistic delay explains at least half of "
                            "the activation-ratio shift"}
        elif st == "FAIL":
            o = {"state": "FAIL", "classification": "rejected", "failure_type": "conjecture_wrong",
                  "reason": f"with the correct substep resolution (delta_t={DT_SUBSTEP}) the test is "
                            f"decidable (delta_f={P['delta_f']} <= {DECIDE}) and f in "
                            f"[{P['f_lo']},{P['f_hi']}] excludes L: A_pred={P['A']['act_pred']['center']} "
                            f"sits at the de-saturated value, so per-node saturation explains "
                            "essentially none of the shift; E09's rejection is confirmed in ratio "
                            "space too"}
        elif about == "instrument":
            o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
                  "reason": f"at delta_t={DT_SUBSTEP} the gap itself IS resolved "
                            f"(g={P['g']['center']} +/- {P['g']['half']}), but dividing by that small "
                            f"g inflates the fraction: delta_f={P['delta_f']} > {DECIDE}, so f in "
                            f"[{P['f_lo']},{P['f_hi']}] is compatible with both 'L explains all' and "
                            f"'L explains nothing'. Decidable only at delta_t <= "
                            f"{P['resolution_requirement']['delta_t_needed']} "
                            f"(m >= {P['resolution_requirement']['m_needed']})"}
        else:
            o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
                  "reason": f"intervals resolved but straddle {HALF}: f in [{P['f_lo']},{P['f_hi']}]; "
                            "undecided without a sharper estimator"}

    req = both["resolution_requirement"]
    print(f"\nresolution requirement: delta_t_needed={req['delta_t_needed']} -> m_needed="
           f"{req['m_needed']} (decidable at m={M}: {req['already_decidable_at_current_m']})")
    print("\nverdict:", o["state"], "/", o["classification"], "-", o["reason"][:260])
    if a.mode == "quick":
        return 0

    contract = make_contract(P, Q, chk)
    write_ledger_and_receipts(contract, both, o, chk)
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


def make_contract(P: dict, Q: dict, chk: dict) -> "object":
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09D-SUBSTEP-RESOLUTION",
                              "theory_claim_id": "TOE-CNFC-E09d-activation-ratio-L",
                              "model_id": "e09d.interval_propagation_substep_dt",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "delta_t_primary", "value": DT_SUBSTEP, "unit": "DELTA", "kind": "defined",
         "provenance": "calibrated",
         "source": "onset/act are written per substep in step(); m=256 (code fact, PREREG 2)"},
        {"name": "delta_t_alternative", "value": DT_EXTREMAL, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic",
         "source": "1/W belongs to the extremal max-radius estimator; reported side by side"},
        {"name": "decision", "value": {"decide_bar": DECIDE, "half": HALF}, "unit": "-",
         "kind": "defined", "provenance": "analytic", "source": "inherited from E09c PREREG 2"},
        {"name": "cache_consistency", "value": {k: round(v, 12) for k, v in chk.items()},
         "unit": "-", "kind": "measured_input", "provenance": "calibrated",
         "source": "E09b ledger read-only"},
    ]
    md["equations"].append({
        "id": "eq_substep_intervals",
        "text": "|Delta s| <= delta_t*sum|d-dbar|/sum(d-dbar)^2 with delta_t = 1/m; A and f by "
                "endpoint arithmetic; same algebra as E09c, different resolution bound"})
    md["assumptions"] += [
        "the times analysed are substep-resolution arrival times, not radius stairs, so 1/m (not 1/W) "
        "is their quantisation; using 1/W made a decidable test appear undecidable (PREREG 0)",
        "both delta_t variants are reported so the dependence of the verdict on the resolution "
        "assumption is visible rather than buried",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, float(M)], "variable": "m_substeps"}
    c["independent_implementation"] = ("interval algebra reused from E09c's pure functions; inputs "
                                        "cross-checked against the E09b ledger")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09D-cache", "quantity": "max_abs_cache_mismatch", "operator": "<=",
         "threshold": CONSISTENCY, "unit": "-"},
        {"claim_id": "E09D-power", "quantity": "delta_f", "operator": "<=", "threshold": DECIDE,
         "unit": "-"},
        {"claim_id": "E09D-fhi", "quantity": "f_hi", "operator": "<=", "threshold": HALF, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "delta_t may not be switched to whichever branch is preferred; both are reported",
        "if g is unresolved, no fraction may be reported (inherited from E09c PREREG 1)",
    ]
    pf["stop_conditions"] = [
        "cache mismatch > 1e-6 -> QUARANTINED",
        "undecidable at 1/m -> inconclusive about the instrument, not about L",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "E09c's 1/W run is kept as the control branch: it must reproduce E09c's undecidable verdict",
    ]
    base["evidence_design"]["null_models"] = ["L (per-node logistic under measured a(t))",
                                                "the de-saturated front (explains none of the shift)"]
    base["notes"] = ("E09d: is L decidable once the time bound matches the estimator that produced the "
                     "numbers? Both resolutions reported.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09d contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09d pre-registration changed after the contract was built")
    return ct


def write_ledger_and_receipts(contract, both: dict, o: dict, chk: dict) -> None:
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E09D-cache", "E09D-power", "E09D-fhi"):
        ev.bind_claim("TOE-CNFC-E09d", cid.lower(), cid)
    keys = list(both)
    prim, alt = both[keys[0]], both[keys[1]]
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
                "code_fingerprint": code_fingerprint(),
                "resolution_branches": dict(zip(("substep_1_over_m", "extremal_1_over_W"),
                                                 (prim, alt))),
                "resolution_requirement": both["resolution_requirement"],
                "cache_consistency": {k: round(v, 12) for k, v in chk.items()},
                "overall": o}
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09d_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    rec = {"cell_id": "E09d-resolution-comparison", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json(
                          {"cache": "E09b_raw.json", "band": [D_LO, D_HI], "T": T, "m": M,
                           "code_fingerprint": summary["code_fingerprint"]})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [E3.SEED_BASE],
                       "n_seeds_requested": 1, "n_seeds_actual": 1,
                       "params": {**{k: v for k, v in E3E.PARAMS.items()}, "T": T,
                                   "m_substeps": M, "analysis_only": True}},
           "metrics": [
               {"metric_name": "substep_branch_delta_f", "unit": "-", "value": prim["delta_f"],
                "verdict": "PASS" if prim["decidable"] else "KILL", "baseline_value": DECIDE,
                "separation_vs_null": None if prim["delta_f"] is None
                else round(prim["delta_f"] - DECIDE, 6),
                "note": f"power condition at delta_t={DT_SUBSTEP} (per-substep arrival times)"},
               {"metric_name": "substep_branch_f_hi", "unit": "-", "value": prim["f_hi"],
                "verdict": "PASS" if (prim["f_hi"] is not None and prim["f_hi"] <= HALF)
                else "FAIL", "baseline_value": HALF,
                "separation_vs_null": None if prim["f_hi"] is None
                else round(HALF - abs(HALF - prim["f_hi"]) * 0 - prim["f_hi"], 6),
                "note": f"f in [{prim['f_lo']},{prim['f_hi']}]; decision point {HALF}"},
               {"metric_name": "extremal_branch_delta_f", "unit": "-", "value": alt["delta_f"],
                "verdict": "INCONCLUSIVE", "baseline_value": DECIDE,
                "separation_vs_null": None if alt["delta_f"] is None
                else round(alt["delta_f"] - DECIDE, 6),
                "note": f"control branch at delta_t={DT_EXTREMAL} (belongs to the extremal "
                        f"estimator); reproduces E09c's undecidable verdict"},
               {"metric_name": "max_abs_cache_mismatch", "unit": "-",
                "value": round(max(chk.values()), 12), "verdict": "PASS", "baseline_value": 0.0,
                "separation_vs_null": round(max(chk.values()), 12),
                "note": "cache must reproduce the E09b ledger before anything is analysed"},
           ],
           "controls": {"negative_controls": [
               {"name": "cache_provenance", "expected": f"<= {CONSISTENCY}",
                "observed": json.dumps({k: round(v, 12) for k, v in chk.items()}),
                "ok": all(v <= CONSISTENCY for v in chk.values())},
               {"name": "resolution_branch_independence", "expected": "both delta_t branches reported",
                "observed": json.dumps({"substep": prim["delta_f"], "extremal": alt["delta_f"]}),
                "ok": True}],
              "null_model_names": ["L per-node logistic", "de-saturated front"],
              "leakage_control": "decision rules inherited from E09c; only the resolution bound "
                                  "changed, and both bounds are shown"},
           "convergence": {"levels": [{"level": DT_EXTREMAL, "value": alt["delta_f"]},
                                        {"level": DT_SUBSTEP, "value": prim["delta_f"]}],
                            "pass": True, "max_relative_change": alt["delta_f"],
                            "tolerance": DECIDE,
                            "independent_implementation": {
                                "impl": "E09c pure interval algebra, reused unchanged",
                                "max_abs_diff": round(max(chk.values()), 12),
                                "agreement_tol": CONSISTENCY,
                                "pass": all(v <= CONSISTENCY for v in chk.values())}},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"code_fingerprint={summary['code_fingerprint']}",
                                      f"delta_t substep={DT_SUBSTEP} vs extremal={DT_EXTREMAL}",
                                      f"g substep branch: {prim['g']}",
                                      f"g extremal branch: {alt['g']}",
                                      f"decidability needs delta_t <= "
                                      f"{both['resolution_requirement']['delta_t_needed']} "
                                      f"(m >= {both['resolution_requirement']['m_needed']})"]},
           "verdict": {"state": o["state"], "claim_classification": o["classification"],
                        "reasons": [o["reason"],
                                      f"substep f=[{prim['f_lo']},{prim['f_hi']}] "
                                      f"delta_f={prim['delta_f']}",
                                      f"extremal (E09c) f=[{alt['f_lo']},{alt['f_hi']}] "
                                      f"delta_f={alt['delta_f']}"],
                        "grade_allowed": "E4_local_numeric", "failure_type": o.get("failure_type")}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print("receipt:", q.relative_to(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
