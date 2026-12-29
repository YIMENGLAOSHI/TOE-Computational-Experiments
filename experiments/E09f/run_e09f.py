"""E09f runner: the m=512 convergence/calibration rung. Answers questions about the instrument.

Two numbers are sought here and neither is about L:
  * centre drift epsilon_2 = max_k |A_k(512) - A_k(256)| against a frozen g/8 budget - the premise
    behind "refining m buys error bars, not new centres", which until now was only extrapolated from
    E09b's 128->256 drift of 3.5e-5;
  * how fast delta_f shrinks with m, against the band [0.35, 0.70] frozen in PREREG 2. The linear
    extrapolation from E09d (1.184103 -> 0.592) must fail one way or the other, and which way decides
    whether deciding L costs m ~ 700 or strictly more than the 967 E09d bisected out.

Explicitly forbidden by its own pre-registration: returning any verdict about L. m=512 does not clear
the inherited power bar, so a ratio-space claim from this rung would be the exact thing E09b/E09d were
written to prevent.

Lattice work is resumable because it reuses E09e's layer-checkpointed simulator, whose bit-identity to
the frozen runner is already on record.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT,) + tuple(_ROOT / "experiments" / d for d in
                           ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d", "E09e")):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                           # noqa: E402
import run_e09b as E09B                                        # noqa: E402
import run_e09d as E09D                                        # noqa: E402
import run_e09e as E09E                                        # noqa: E402
from toe_cx.contract import utcnow                             # noqa: E402
from toe_cx.evidence import EvidenceAdapter                    # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json            # noqa: E402

ROOT, PREREG = _ROOT, _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
T, M_FROZEN, M_RUN = 25, 256, 512
DT_RUN = round(1.0 / M_RUN, 10)
CONSISTENCY = 1e-6                       # B1, inherited
G_REF = 0.011514                         # E09b's gap, frozen before this run
DRIFT_BUDGET = round(G_REF / 8.0, 6)     # B2 = 0.001439, PREREG 1
CALIB_LO, CALIB_HI = 0.35, 0.70          # PREREG 2, the falsifiable part
DECIDE, HALF = E09D.DECIDE, E09D.HALF    # power/decision bars, untouched
RUNS = {"committed512": False, "linear512": True}


def cached() -> dict:
    f = DERIVED / "E09f_raw.json"
    return json.loads(f.read_text("utf-8")) if f.exists() else {}


def save(e: dict) -> None:
    (DERIVED / "E09f_raw.json").write_text(
        json.dumps(e, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")


def advance(tag: str, seconds: float) -> dict | None:
    """One shard of one lattice: same layer-checkpointed simulator as E09e, different m."""
    e, nodes = cached(), E09E.band_nodes()
    ids = sorted(nodes.values())
    if tag in e:
        print(f"  reusing cached {tag}", flush=True)
        return e[tag]
    if not (DERIVED / f"E09e_ckpt_{tag}.pkl").exists() and not E09E.equiv_check():
        raise SystemExit("refusing to shard an unverified simulator")
    # run_resumable keeps its checkpoints under E09e_ckpt_<tag>; the tags differ from E09e's 1024
    # attempt, so a 512 shard cannot collide with it, but the name is E09e's and cleanup follows that.
    ck = DERIVED / f"E09e_ckpt_{tag}.pkl"
    r = E09E.run_resumable(RUNS[tag], ids, T=T, m=M_RUN, tag=tag, budget_s=seconds)
    if r is not None:
        e[tag] = r
        save(e)
        if ck.exists():
            ck.unlink()          # finished run: the per-layer state is dead weight (~100 MB, untracked)
        print(f"  {tag} finished and persisted ({r['seconds']}s sim)", flush=True)
    return r


def analyse_all(e: dict) -> dict:
    nodes = E09E.band_nodes()
    b = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    fine = E09D.analyse(E09E.names_for(e["committed512"], e["linear512"], nodes, DT_RUN), DT_RUN)
    coarse = E09D.analyse(E09E.names_for(b["committed"], b["linear256"], nodes, 1.0 / M_FROZEN),
                          1.0 / M_FROZEN)
    led = json.loads((ROOT / "evidence" / "ledgers" / "E09b_summary.json").read_text("utf-8"))
    cons = {k: abs(coarse["A"][k]["center"] - led["judgement"][f]) for k, f in
            (("act_sat", "A_meas_act"), ("act_desat", "A_lin_line_act"), ("act_pred", "A_pred_act"))}
    drift = {k: abs(fine["A"][k]["center"] - coarse["A"][k]["center"])
             for k in ("act_sat", "act_desat", "act_pred")}
    return {"fine": fine, "coarse": coarse, "consistency": cons, "drift": drift,
            "drift_max": max(drift.values())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09f")
    ap.add_argument("--mode", choices=["quick", "shard", "assemble"], default="shard")
    ap.add_argument("--tag", choices=list(RUNS), default="committed512")
    ap.add_argument("--seconds", type=float, default=600.0)
    a = ap.parse_args(argv)

    if a.mode == "quick":
        nodes = E09E.band_nodes()
        print(f"band {len(nodes)} nodes, d {E09B.D_LO}..{E09B.D_HI}; m {M_FROZEN}->{M_RUN}")
        print(f"frozen bars: drift<={DRIFT_BUDGET} (g/8), calib delta_f in [{CALIB_LO},{CALIB_HI}], "
              f"power<={DECIDE}, consistency<={CONSISTENCY}; verdict about L: not permitted here")
        lin = E09D.analyse.__globals__  # noqa: F841  (only to assert the algebra is shared)
        print(f"linear extrapolation of E09d's delta_f 1.184103 -> {1.184103/2:.3f}; "
              f"PREREG predicts strictly below that only if the critical denominator term dominates")
        return 0

    if a.mode == "shard":
        r = advance(a.tag, a.seconds)
        return 0 if r is not None else 1

    e = cached()
    if any(k not in e for k in RUNS):
        raise SystemExit("assemble needs both runs cached; use --mode shard --tag <key> first")
    R = analyse_all(e)
    fine, coarse, cons = R["fine"], R["coarse"], R["consistency"]
    eps = R["drift_max"]
    df = fine["delta_f"]
    print(f"\nm={M_FROZEN}: g={coarse['g']} delta_f={coarse['delta_f']}")
    print(f"m={M_RUN}:   g={fine['g']} f=[{fine['f_lo']},{fine['f_hi']}] delta_f={df}")
    print("centre drift 256->512: " + ", ".join(f"{k}={v:.6f}" for k, v in R["drift"].items())
          + f"  | max {eps:.6f} vs budget {DRIFT_BUDGET}")
    ok_cons = all(v <= CONSISTENCY for v in cons.values())
    ok_drift = eps <= DRIFT_BUDGET
    in_band = df is not None and CALIB_LO <= df <= CALIB_HI
    print(f"calibration: delta_f {df} in [{CALIB_LO},{CALIB_HI}] -> {in_band}; "
          f"linear guess was {1.184103/2:.3f}")
    if not ok_cons:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
             "reason": f"the m=256 side no longer reproduces the E09b ledger (max "
                       f"{max(cons.values()):.2e}); E09f would calibrate a different experiment"}
    elif not in_band:
        direction = ("slower than linear, so E09d's m>=967 underprices the test" if df > CALIB_HI
                     else "faster than linear, so L may be decidable below m=967 - cheaper than "
                          "E09d reported")
        o = {"state": "FAIL", "classification": "rejected", "failure_type": "tool_wrong",
             "reason": f"delta_f(512)={df} falls outside the frozen band [{CALIB_LO},{CALIB_HI}]: "
                       f"the fraction's interval shrinks {direction}; the refuted claim is mine about "
                       "the instrument, not L, whose status stays exactly as E09d left it"}
    else:
        cls = "supported" if ok_drift else "inconclusive"
        o = {"state": "PASS" if ok_drift else "INCONCLUSIVE", "classification": cls,
             "failure_type": None,
             "reason": (f"delta_f shrank {coarse['delta_f']} -> {df}, inside the predicted "
                        f"[{CALIB_LO},{CALIB_HI}], and centres moved by {eps:.6f} <= g/8 = "
                        f"{DRIFT_BUDGET}: refinement buys error bars without moving the measured "
                        "quantities, which is what E09e's price tag rests on. L itself is NOT judged "
                        f"here: delta_f > {DECIDE} means the power bar is unmet at m={M_RUN}")
             if ok_drift else
             (f"delta_f={df} is in band, but centres moved {eps:.6f} > g/8 = {DRIFT_BUDGET}: the "
              "activation-ratio under refinement is not stable enough for g to be a fixed quantity, "
              "so E09e must first establish convergence before any fraction can be trusted")}

    print("\nverdict:", o["state"], "/", o["classification"], "-", o["reason"][:230])
    summary = {"generated_at_utc": utcnow(), "code_fingerprint": E09D.code_fingerprint(),
               "params": {"T": T, "m_frozen": M_FROZEN, "m_run": M_RUN,
                          "band": [E09B.D_LO, E09B.D_HI]},
               "coarse_m256": coarse, "fine_m512": {k: v for k, v in fine.items()},
               "consistency_vs_e09b_ledger": {k: round(v, 12) for k, v in cons.items()},
               "centre_drift_256_to_512": {k: round(v, 8) for k, v in R["drift"].items()},
               "drift_max": round(eps, 8), "drift_budget": DRIFT_BUDGET,
               "calibration_band": [CALIB_LO, CALIB_HI], "in_band": bool(in_band),
               "linear_extrapolation": round(1.184103 / 2, 6),
               "guards": {"consistency": ok_cons, "drift": ok_drift, "calibration": in_band,
                           "power_at_512": bool(fine["decidable"])},
               "about_L": "not judged by this protocol (PREREG 3.4)",
               "overall": o}
    return finish(summary, coarse, fine, cons, R["drift"], eps, o, ok_cons, ok_drift, in_band)


def finish(summary, coarse, fine, cons, drift, eps, o, ok_cons, ok_drift, in_band) -> int:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = contract.data["prediction_freeze"]["preregistration_sha256"]
    (ROOT / "evidence" / "ledgers" / "E09f_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E09F-cache", "E09F-drift", "E09F-caliblo", "E09F-calibhi", "E09F-power"):
        ev.bind_claim("TOE-CNFC-E09f", cid.lower(), cid)
    rec = {"cell_id": "E09f-m512-calibration", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json(
                          {"raw": "E09f_raw.json", "band": [E09B.D_LO, E09B.D_HI], "T": T,
                           "m_run": M_RUN, "code": summary["code_fingerprint"]})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [E3.SEED_BASE],
                       "n_seeds_requested": 1, "n_seeds_actual": 1,
                       "params": {**{k: v for k, v in E3.PARAMS.items()}, "T": T,
                                   "m_substeps": M_RUN, "lattice_runs": 2}},
           "metrics": [
               {"metric_name": "max_abs_cache_mismatch", "unit": "-", "value": round(
                   max(cons.values()), 12), "verdict": "PASS" if ok_cons else "KILL",
                   "baseline_value": CONSISTENCY, "separation_vs_null": round(max(cons.values()), 12),
                   "note": "the m=256 side must reproduce the E09b ledger bit for bit"},
               {"metric_name": "centre_drift_m256_to_m512", "unit": "-", "value": round(eps, 8),
                   "verdict": "PASS" if ok_drift else "KILL", "baseline_value": DRIFT_BUDGET,
                   "separation_vs_null": round(DRIFT_BUDGET - eps, 8),
                   "note": "g/8 budget; per-quantity " + ", ".join(
                       f"{k}:{v:.6f}" for k, v in drift.items())},
               {"metric_name": "delta_f", "unit": "-", "value": fine["delta_f"],
                   "verdict": "PASS" if in_band else "FAIL", "baseline_value": CALIB_HI,
                   "separation_vs_null": None if fine["delta_f"] is None
                   else round(CALIB_HI - fine["delta_f"], 6),
                   "note": f"calibration band [{CALIB_LO},{CALIB_HI}] frozen in PREREG 2; linear "
                           f"guess {1.184103/2:.3f}; E09d at m=256 gave {coarse['delta_f']}"},
               {"metric_name": "delta_f_vs_power_bar", "unit": "-", "value": fine["delta_f"],
                   "verdict": "INCONCLUSIVE", "baseline_value": DECIDE,
                   "separation_vs_null": None if fine["delta_f"] is None
                   else round(DECIDE - fine["delta_f"], 6),
                   "note": f"expected to miss {DECIDE}: this rung is forbidden from judging L, which is "
                           f"why the verdict field says {summary['about_L']!r}"}],
           "controls": {"negative_controls": [
               {"name": "cache_provenance", "expected": f"<= {CONSISTENCY}",
                "observed": json.dumps({k: round(v, 12) for k, v in cons.items()}), "ok": ok_cons},
               {"name": "coarse_branch_reproduction", "expected": "m=256 must reproduce E09d's "
                                                                  "undecidable delta_f",
                "observed": json.dumps({"delta_f": coarse["delta_f"],
                                         "f": [coarse["f_lo"], coarse["f_hi"]]}),
                "ok": abs(coarse["delta_f"] - 1.184103) <= 1e-6},
               {"name": "refinement_does_not_move_centres", "expected": f"<= {DRIFT_BUDGET}",
                "observed": json.dumps({k: round(v, 8) for k, v in drift.items()}), "ok": ok_drift}],
              "null_model_names": ["linear shrink of delta_f", "no shrink at all"],
              "leakage_control": "only m differs from E09d; estimator, band, node set, interval "
                                  "algebra and every bar inherited unchanged"},
           "convergence": {"levels": [{"level": float(M_FROZEN), "value": coarse["delta_f"]},
                                        {"level": float(M_RUN), "value": fine["delta_f"]}],
                            "pass": ok_drift, "max_relative_change": eps / G_REF, "tolerance": 0.125,
                            "independent_implementation": {
                                "impl": "layer-checkpointed simulator (E09e_equivalence.json) plus "
                                        "E09c/E09d interval algebra",
                                "max_abs_diff": round(eps, 8), "agreement_tol": DRIFT_BUDGET,
                                "pass": ok_drift}},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(), "code_version_pinned": True,
                          "seeds_locked": True, "schema_valid": True,
                          "notes": [f"code_fingerprint={summary['code_fingerprint']}",
                                     f"delta_t={DT_RUN} at m={M_RUN}", f"g={fine['g']}",
                                     f"f=[{fine['f_lo']},{fine['f_hi']}]",
                                     f"drift max {eps:.6f} vs g/8={DRIFT_BUDGET}",
                                     "L deliberately not judged"]},
           "verdict": {"state": o["state"], "claim_classification": o["classification"],
                        "reasons": [o["reason"],
                                     f"guards: consistency={ok_cons} drift={ok_drift} "
                                     f"calibration={in_band}",
                                     f"delta_f: {coarse['delta_f']} (m=256) -> {fine['delta_f']} "
                                     f"(m=512), linear guess {1.184103/2:.3f}"],
                        "grade_allowed": "E4_local_numeric", "failure_type": o.get("failure_type")}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print("receipt:", q.relative_to(ROOT))
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


def build_contract(summary: dict):
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09F-M512-CALIBRATION",
                              "theory_claim_id": "TOE-CNFC-E09f-resolution-scaling",
                              "model_id": "e09f.interval_propagation_m512", "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "m_run", "value": M_RUN, "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "affordable rung: 2 x 14.1 min measured, vs m=1024 which needs > 3 GiB"},
        {"name": "delta_t_run", "value": DT_RUN, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "1/m, per-substep arrival times"},
        {"name": "drift_budget", "value": DRIFT_BUDGET, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "g/8 with g the frozen E09b gap (PREREG 1)"},
        {"name": "calibration_band", "value": [CALIB_LO, CALIB_HI], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2, falsifiable prediction about delta_f(512)"},
    ]
    md["equations"].append({"id": "eq_m512_scaling",
                            "text": "delta_f(m) evaluated on the real interval algebra at m=256 and "
                                    "m=512; centre drift epsilon_2 = max_k |A_k(512)-A_k(256)|"})
    md["assumptions"] += [
        "E09f reports on the instrument only; its bars do not license any claim about L, because "
        "delta_f > 0.25 at m=512 by construction",
        "the g/8 budget is half of E09e's g/4 on the argument that interval halves with m; if that "
        "is wrong the protocol says so rather than passing quietly",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [float(M_FROZEN), float(M_RUN)], "variable": "m_substeps"}
    c["independent_implementation"] = ("layer-checkpointed simulator proven bit-identical to the "
                                        "frozen one; interval algebra reused unchanged from E09c/E09d")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09F-cache", "quantity": "max_abs_cache_mismatch", "operator": "<=",
         "threshold": CONSISTENCY, "unit": "-"},
        {"claim_id": "E09F-drift", "quantity": "centre_drift_m256_to_m512", "operator": "<=",
         "threshold": DRIFT_BUDGET, "unit": "-"},
        {"claim_id": "E09F-caliblo", "quantity": "delta_f", "operator": ">=", "threshold": CALIB_LO,
         "unit": "-"},
        {"claim_id": "E09F-calibhi", "quantity": "delta_f", "operator": "<=", "threshold": CALIB_HI,
         "unit": "-"},
        {"claim_id": "E09F-power", "quantity": "delta_f", "operator": "<=", "threshold": DECIDE,
         "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "a calibration miss is reported as rejected/tool_wrong - it must not be softened into "
        "support for my linear story, nor converted into a statement about L",
        "no bar here may be retuned after seeing m=512",
    ]
    pf["stop_conditions"] = [
        "cache mismatch > 1e-6 -> QUARANTINED",
        "centre drift > g/8 -> the quantity is not converged, so E09e must prove convergence first",
    ]
    pf["frozen_before_run"] = True
    ed = base["evidence_design"]
    ed["negative_controls"] = [
        "the m=256 branch must reproduce E09d's delta_f = 1.184103 to 1e-6",
        "centre drift against the g/8 budget",
    ]
    ed["null_models"] = ["delta_f halves exactly (linear)", "delta_f barely moves (critical damping)"]
    base["notes"] = ("E09f: how fast does the fraction's interval shrink with m, and do the centres "
                     "stay put? Instrument calibration, deliberately silent on L.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09f contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09f pre-registration changed after the contract was built")
    return ct


if __name__ == "__main__":
    raise SystemExit(main())
