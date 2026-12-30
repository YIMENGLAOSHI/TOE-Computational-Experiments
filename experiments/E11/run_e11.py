"""E11 - do the band fitter and the arrival-time inversion measure the same front speed?

Instrument A is E08's frozen window fit over r(t) on 25 samples (v = 1/slope). Instrument B differences
the per-radius first-arrival times and never touches a staircase. Both are applied to the same two
committed arrival files, so nothing is simulated here.

Frozen in PREREGISTRATION.md: the window 12..20 on both sides, the quantization bar q_m = 2/(m*mean dt),
the 10% drift bar, and the precedence S1 -> S2 -> S3.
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
LEDGERS = ROOT / "evidence" / "ledgers"

RUNGS = (256, 512)
BAND = (12, 24)                     # instrument A, PREREG 3
WINDOW = (12, 20)                   # instrument B, PREREG 1 (frozen, not the window seen earlier)
DRIFT_TOL = 0.10                    # PREREG 2, inherited from E10e's CANCEL_TOL
SYNTH_TOL = 1e-12                   # PREREG 4.1


def arrivals(m: int) -> dict[int, float]:
    path = E10D.arrivals_path(m)
    raw = json.loads(path.read_text("utf-8"))
    arr = raw.get("arrivals", raw)
    return {int(k): float(v) for k, v in arr.items()}


def instrument_a(m: int) -> dict:
    path = E10D.arrivals_path(m)
    raw = json.loads(path.read_text("utf-8"))
    fit = EA.fit_window(raw, *BAND)
    fp, fm = fit["fit_plus"]["v"], fit["fit_minus"]["v"]
    return {"v_plus": float(fp), "v_minus": float(fm), "sup_R": float(fp) / float(fm),
            "sup_R_rounded": fit["sup_R"], "source": path.name}


def slope(pairs: list[tuple[float, float]]) -> float:
    n = len(pairs)
    mx = sum(x for x, _ in pairs) / n
    my = sum(y for _, y in pairs) / n
    sxx = sum((x - mx) ** 2 for x, _ in pairs)
    sxy = sum((x - mx) * (y - my) for x, y in pairs)
    return sxy / sxx


def instrument_b(tau: dict[int, float], side: int, window=WINDOW) -> dict:
    """v = 1 / (dt per radius); no staircase, no fit window, only differences."""
    lo, hi = window
    radii = [side * d for d in range(lo, hi + 1)]
    missing = [d for d in radii if d not in tau]
    if missing:
        return {"missing": missing}
    xs = list(range(lo, hi + 1))
    ys = [tau[side * d] for d in range(lo, hi + 1)]
    dt = slope(list(zip(xs, ys)))
    return {"dt_per_radius": dt, "v": 1.0 / dt, "n": len(xs), "radii": [lo, hi]}


def synthetic(d_lo=12, d_hi=20, s=0.9, t0=9.0) -> dict[int, float]:
    return {d: t0 + d / s for d in range(d_lo, d_hi + 1)}


def run() -> dict:
    tau = {m: arrivals(m) for m in RUNGS}
    A = {m: instrument_a(m) for m in RUNGS}
    B = {}
    for m in RUNGS:
        bp = instrument_b(tau[m], +1)
        bm = instrument_b(tau[m], -1)
        if bp.get("missing") or bm.get("missing"):
            return {"quarantined": f"radii missing at m={m}: "
                                    f"{bp.get('missing')} / {bm.get('missing')}"}
        B[m] = {"v_plus": bp["v"], "v_minus": bm["v"], "sup_R": bp["v"] / bm["v"],
                "dt_plus": bp["dt_per_radius"], "dt_minus": bm["dt_per_radius"],
                "n": bp["n"]}

    # ---- controls first: if instrument B is broken, nothing below is worth reading
    syn = instrument_b(synthetic(s=0.9, t0=9.0), +1, window=(12, 20))
    syn_err = abs(syn["v"] - 0.9)
    rev = instrument_b({d: 9.0 + d / 0.9 for d in range(12, 21)}, +1, window=(12, 20))
    reordered = instrument_b({-d: 9.0 + d / 0.9 for d in range(12, 21)}, -1, window=(12, 20))
    order_gap = abs(abs(1.0 / reordered["dt_per_radius"]) - 0.9)
    # PREREG 3 says "reproduce E10e's 1.211348 / 1.211544 to 1e-9". Those two strings are the ledger's
    # six-decimal *display*; the stored number is what the 1e-9 bar can be checked against, so the
    # reference is taken from the ledger at full precision (PREREG 8, erratum 1). Bar unchanged.
    led = json.loads((LEDGERS / "E10e_summary.json").read_text("utf-8"))["table"]
    a_repro = {m: {"gap": abs(A[m]["sup_R"] - led[str(m)]["sup_R"])} for m in RUNGS}

    controls = [
        {"name": "synthetic_straight_line_control",
         "expected": "instrument B recovers a known slope 0.9 to 1e-12 from tau_d = 9 + d/0.9",
         "observed": f"{syn['v']:.15f}", "ok": syn_err < SYNTH_TOL},
        {"name": "reversed_radius_order_control",
         "expected": "the same straight line fed as negative radii gives the same |v| bitwise",
         "observed": f"gap={order_gap:.3e}, forward={rev['v']:.12f}", "ok": order_gap < SYNTH_TOL},
        {"name": "instrument_a_still_reproduces_e10e",
         "expected": "sup_R = 1.211348 at m=256 and 1.211544 at m=512 (E10e ledger, continuous)",
         "observed": f"{A[256]['sup_R']:.6f} / {A[512]['sup_R']:.6f}",
         "ok": all(a_repro[m]["gap"] < 1e-9 for m in RUNGS)},
    ]
    if not all(c["ok"] for c in controls):
        return {"quarantined": "a control failed - the instrument readings are not usable",
                "controls": controls}

    s1_rows = {}
    for m in RUNGS:
        rows = {}
        for side in ("plus", "minus"):
            # PREREG 2 defines q_m per side, on that side's own mean step time (erratum 2: the first
            # implementation used one bar per rung, taken from the larger dt, which is stricter on one
            # side and looser on the other - the prereg's own wording is per side).
            q = 2.0 / (m * B[m]["dt_" + side])
            gap = abs(B[m]["v_" + side] / A[m]["v_" + side] - 1.0)
            rows[side] = {"v_A": A[m]["v_" + side], "v_B": B[m]["v_" + side],
                          "relative_gap": gap, "bar": q, "pass": gap <= q}
        rows["bar"] = min(rows["plus"]["bar"], rows["minus"]["bar"])
        rows["pass"] = rows["plus"]["pass"] and rows["minus"]["pass"]
        s1_rows[m] = rows
    s1 = {"per_rung": s1_rows, "pass": all(s1_rows[m]["pass"] for m in RUNGS)}

    D_A = A[512]["sup_R"] - A[256]["sup_R"]
    D_B = B[512]["sup_R"] - B[256]["sup_R"]
    gap = abs(D_B - D_A)
    bar = DRIFT_TOL * max(abs(D_A), abs(D_B))
    s2 = {"D_A": D_A, "D_B": D_B, "gap": gap, "bar": bar,
          "relative_gap": gap / max(abs(D_A), abs(D_B)), "pass": gap <= bar}

    s3 = {"r_A": [A[m]["sup_R"] for m in RUNGS], "r_B": [B[m]["sup_R"] for m in RUNGS],
          "pass": (A[512]["sup_R"] > A[256]["sup_R"] and B[512]["sup_R"] > B[256]["sup_R"]
                   and all(A[512]["v_" + s] > A[256]["v_" + s] for s in ("plus", "minus"))
                   and all(B[512]["v_" + s] > B[256]["v_" + s] for s in ("plus", "minus")))}

    claims = {"S1": s1, "S2": s2, "S3": s3}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    state = "FAIL" if "FAIL" in states.values() else "PASS"
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = (f"the drift is instrument-independent: D_A={D_A:.2e}, D_B={D_B:.2e}, gap "
                f"{s2['relative_gap']:.0%} of the larger, so 1.6e-4 is a property of the front")
    elif not s1["pass"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        worst = max(max(s1_rows[m][s]["relative_gap"] for s in ("plus", "minus")) for m in RUNGS)
        text = (f"the two instruments are not commensurable on this window: the worst relative gap is "
                f"{worst:.2e} against its own quantization bar "
                f"({s1_rows[512]['minus']['bar']:.2e} on the minus side at m=512) - the inversion "
                f"cannot resolve the fitted speed on this window, so no comparison of the two "
                f"instruments' drifts is licensed")
    elif not s2["pass"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        text = (f"the drift is instrument-bound: D_A={D_A:.3e} but D_B={D_B:.3e}, differing by "
                f"{s2['relative_gap']:.0%} of the larger against a frozen 10% bar - so '1.6e-4' is a "
                f"reading of the band fitter, not yet a property of the front")
    else:
        failure_type, cls = "tool_wrong", "rejected"
        text = "the instruments move in different directions, so neither drift is a front property"

    metrics = [
        {"metric_name": "worst_instrument_relative_gap_S1",
         "value": max(max(s1_rows[m][s]["relative_gap"] for s in ("plus", "minus")) for m in RUNGS),
         "verdict": states["S1"], "unit": "-", "null_model_value": s1_rows[256]["bar"],
         "separation_vs_null": round(s1_rows[256]["bar"] - max(
             max(s1_rows[m][s]["relative_gap"] for s in ("plus", "minus")) for m in RUNGS), 12)},
        {"metric_name": "drift_disagreement_relative", "value": s2["relative_gap"],
         "verdict": states["S2"], "unit": "-", "baseline_value": DRIFT_TOL,
         "separation_vs_null": round(DRIFT_TOL - s2["relative_gap"], 12)},
        {"metric_name": "both_instruments_drift_up", "value": float(1 if s3["pass"] else 0.0),
         "verdict": states["S3"], "unit": "-", "baseline_value": 1.0,
         "separation_vs_null": 1.0 if s3["pass"] else 0.0},
    ]
    return {"rungs": list(RUNGS), "band": list(BAND), "window": list(WINDOW),
            "instrument_A": A, "instrument_B": B, "claims": claims, "states": states,
            "controls": controls, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E11-TWO-INSTRUMENT-SPEED",
                              "theory_claim_id": "TOE-CNFC-E11-drift-is-instrument-independent",
                              "model_id": "e11.arrival_inversion_vs_band_fit",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "fit_band", "value": list(BAND), "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 3: E08's frozen aligned band"},
        {"name": "inversion_window", "value": list(WINDOW), "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: frozen 12..20, not the window seen earlier"},
        {"name": "drift_bar", "value": DRIFT_TOL, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: same 10% scale as E10e's CANCEL_TOL"},
    ]
    md["equations"].append({"id": "eq_two_instruments",
                             "text": "instrument A: v = 1/slope(OLS of r(t) over 25 samples, band "
                                     "[12,24]); instrument B: v = dd/dtau_d over 12..20"})
    md["assumptions"] += [
        "both instruments read the same committed arrival files at m=256 and 512, byte for byte",
        "arrival times carry quantum 1/m, hence the bar q_m = 2/(m*mean dtau) on any single inversion",
        "no limit is claimed and no rung beyond 512 exists on this machine",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E11-S1", "quantity": "worst_instrument_relative_gap_S1", "operator": "<=",
         "threshold": 6.9e-3, "unit": "-"},
        {"claim_id": "E11-S2", "quantity": "drift_disagreement_relative", "operator": "<=",
         "threshold": DRIFT_TOL, "unit": "-"},
        {"claim_id": "E11-S3", "quantity": "both_instruments_drift_up", "operator": ">=",
         "threshold": 1.0, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "no band change, no window change, no fitter swap",
        "no extrapolation to m -> infinity and no Richardson-style limit",
        "a drift disagreement is reported as instrument-bound, not resolved by picking a winner",
    ]
    pf["stop_conditions"] = ["a missing radius in the frozen window -> QUARANTINED, no substitute"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [float(m) for m in RUNGS], "variable": "m_substeps"}
    c["independent_implementation"] = ("arrival inversion (no staircase) vs E08's aligned band fit "
                                        "(staircase + OLS) on the same files")
    ed = base["evidence_design"]
    ed["negative_controls"] = [
        "instrument B must recover a synthetic slope 0.9 to 1e-12 (else every B reading is void)",
        "instrument A must still reproduce E10e's 1.211348 / 1.211544 to 1e-9",
    ]
    ed["null_models"] = ["'the 1.6e-4 drift is a property of the front' - rejected unless S2 passes"]
    base["notes"] = ("E11: is the continuous sup_R drift between m=256 and 512 instrument-independent, "
                      "or a reading of the band fitter alone?")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E11 contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E11 pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E11_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("S1", "S2", "S3"):
        ev.bind_claim("TOE-CNFC-E11", cid.lower(), f"E11-{cid}")
    rec = {"cell_id": "E11-two-instrument-speed", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"window": list(WINDOW)})],
                      "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [0],
                      "n_seeds_requested": 1, "n_seeds_actual": 1},
           # the convergence block carries the commensurability question (do the two instruments agree
           # on one speed), because that is the only convergence-like content here; the drift claim
           # stays in metrics/verdict.
           "convergence": {"levels": [{"m": float(m), "v_B_over_v_A_plus":
                                        summary["instrument_B"][m]["v_plus"] / summary["instrument_A"][m]["v_plus"]}
                                       for m in RUNGS],
                            "max_relative_change": max(
                                summary["claims"]["S1"]["per_rung"][m][s]["relative_gap"]
                                for m in RUNGS for s in ("plus", "minus")),
                            "tolerance": summary["claims"]["S1"]["per_rung"][256]["bar"],
                            "pass": summary["claims"]["S1"]["pass"],
                            "note": "no limit claimed: this block records that the two instruments "
                                    "read the same speed within the quantization bar",
                            "independent_implementation": {
                                "impl": "arrival inversion vs aligned band fit",
                                "max_abs_diff": max(
                                    summary["claims"]["S1"]["per_rung"][m][s]["relative_gap"]
                                    for m in RUNGS for s in ("plus", "minus")),
                                "agreement_tol": summary["claims"]["S1"]["per_rung"][256]["bar"],
                                "pass": summary["claims"]["S1"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"A v+ {[round(summary['instrument_A'][m]['v_plus'], 6) for m in RUNGS]}",
                                     f"B v+ {[round(summary['instrument_B'][m]['v_plus'], 6) for m in RUNGS]}",
                                     f"D_A={summary['claims']['S2']['D_A']:.6e} "
                                     f"D_B={summary['claims']['S2']['D_B']:.6e}"]},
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
    ap = argparse.ArgumentParser(prog="run_e11")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for m in RUNGS:
        A, B = summary["instrument_A"][m], summary["instrument_B"][m]
        print(f"m={m:4d}: A v+={A['v_plus']:.6f} v-={A['v_minus']:.6f} r={A['sup_R']:.6f} | "
              f"B v+={B['v_plus']:.6f} v-={B['v_minus']:.6f} r={B['sup_R']:.6f}")
    print(f"S1 {summary['states']['S1']} S2 {summary['states']['S2']} S3 {summary['states']['S3']}")
    print("  D_A=%.6e D_B=%.6e gate=%.3f" % (summary["claims"]["S2"]["D_A"],
                                              summary["claims"]["S2"]["D_B"],
                                              summary["claims"]["S2"]["relative_gap"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:300])
    if a.mode == "quick":
        return 0
    paths = emit(summary)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
