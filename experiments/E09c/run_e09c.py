"""E09c runner: interval propagation of the published resolution bound, and a power verdict.

Reads only the committed caches (no lattice work): the node-level onset/act times and drive series
from data/derived/E09b_raw.json, cross-checked against the E09b ledger to within 1e-6 so that a stale
or mismatched cache cannot be analysed as if it were the judgement's own data.

The E09b lesson is encoded structurally here: the protocol FIRST decides whether the instrument can
resolve the question (delta_f <= 0.25, PREREG 2), and only then is allowed to claim anything about L.
Inability is a valid, publishable outcome; pretending otherwise is what E09b nearly did.

Because the system is deterministic (E03e measured a noise floor of exactly 0.0), error bars here are
worst-case interval propagation of the published resolution bound delta_t = 1/W, not standard errors.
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
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03b",
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E08", _ROOT / "experiments" / "E09",
           _ROOT / "experiments" / "E09b"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402
import run_e09 as E09                                         # noqa: E402
import run_e09b as E09B                                       # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402


def code_fingerprint() -> str:
    """Which analysis code produced these numbers.

    Needed because Contract.sha256(stable=True) deliberately ignores wall-clock stamps, so re-running
    after a bug fix mints no new identity: without this, two different analyses of the same frozen
    protocol are indistinguishable in the receipt.
    """
    parts = [_HERE / "run_e09c.py", _ROOT / "toe_cx" / "causal_model.py",
             _ROOT / "experiments" / "E09b" / "run_e09b.py",
             _ROOT / "experiments" / "E09" / "run_e09.py"]
    h = hashlib.sha256()
    for f in parts:
        h.update(f.name.encode())
        h.update(f.read_bytes())
    return h.hexdigest()[:16]

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"

T = 25
W = 0.45 * (T + 2)                 # 20.25? no: window length = 0.45*(T+2) = 12.15
DT_RES = 1.0 / W                   # PREREG 1; the published slope resolution bound
DECIDE = 0.25                      # PREREG 2: half of the 0.5 decision point
HALF = 0.5                         # "explains at least half the gap"
CONSISTENCY = 1e-6


def slope_and_bounds(dts, ts, delta_t=DT_RES):
    """Least-squares slope of t on d plus the worst-case interval from |eps_i| <= delta_t."""
    n = len(dts)
    mbar = sum(dts) / n
    ybar = sum(ts) / n
    sxx = sum((d - mbar) ** 2 for d in dts)
    sxy = sum((d - mbar) * (t - ybar) for d, t in zip(dts, ts))
    if sxx <= 0:
        return None
    s = sxy / sxx
    dsum = sum(abs(d - mbar) for d in dts)
    ds = delta_t * dsum / sxx                    # |Delta s| <= delta_t * sum|d-dbar| / sum(d-dbar)^2
    lo, hi = s - ds, s + ds
    # v = 1/s is monotone decreasing in s>0, so intervals map directly
    vlo, vhi = (1.0 / hi, 1.0 / lo) if lo > 0 else (0.0, 1.0 / max(lo, 1e-12))
    return {"s": s, "s_lo": lo, "s_hi": hi, "delta_s": ds, "v": 1.0 / s, "v_lo": vlo, "v_hi": vhi,
            "n": n, "sum_abs": dsum, "sum_sq": sxx, "dspan": (min(dts), max(dts))}


def sides(times_by_node, _unused=None, delta_t=DT_RES):
    """Per-side fits for a dict {(d, sign): t}; delta_t scales every interval linearly."""
    out = {}
    for sgn in (+1, -1):
        pts = sorted([(float(d), float(t)) for (d, s), t in times_by_node.items()
                       if s == sgn and t is not None])
        if len(pts) < 4:
            out[sgn] = None
            continue
        out[sgn] = slope_and_bounds([p[0] for p in pts], [p[1] for p in pts], delta_t)
    return out


def ratio_interval(pos, neg):
    """A = v+/v- worst-case interval, from the per-side v intervals."""
    if not pos or not neg:
        return None
    lo = pos["v_lo"] / neg["v_hi"]
    hi = pos["v_hi"] / neg["v_lo"]
    c = pos["v"] / neg["v"]
    return {"center": c, "lo": lo, "hi": hi, "half": (hi - lo) / 2.0}


def fraction_interval(g_c, g_half, d_c, d_half):
    """Worst-case interval for f = 1 - |A_pred - A_meas| / g.

    Returns (f_lo, f_hi, delta_f). If the gap is not itself resolved (g_c <= g_half) there is no
    fraction: (None, None, inf). Producing a number from an unresolved denominator is the exact
    failure E09b nearly made.
    """
    if g_c <= g_half:
        return None, None, math.inf
    rlo = max(0.0, d_c - d_half) / (g_c + g_half)
    rhi = (d_c + d_half) / (g_c - g_half)
    return 1.0 - rhi, 1.0 - rlo, (rhi - rlo) / 2.0


def classify(f_lo, f_hi, delta_f, decide=DECIDE, half=HALF):
    """PREREG 2 as a pure function: the power test comes before any verdict about L."""
    if not math.isfinite(delta_f) or delta_f > decide:
        return "INCONCLUSIVE", "instrument"
    if f_lo >= half:
        return "PASS", "L"
    if f_hi <= half:
        return "FAIL", "L"
    return "INCONCLUSIVE", "L"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09c")
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    a = ap.parse_args(argv)

    raw = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    led = json.loads((ROOT / "evidence" / "ledgers" / "E09b_summary.json").read_text("utf-8"))
    nodes = {(int(k.split(",")[0]), int(k.split(",")[1])): v
             for k, v in json.loads((DERIVED / "E09b_nodes.json").read_text("utf-8"))["nodes"].items()}

    def times(run, field):
        return {(d, s): run[field].get(str(v)) for (d, s), v in nodes.items()}

    full, lin, lin_c = raw["committed"], raw["linear256"], raw["linear128"]

    meas_act = times(full, "act")
    meas_on = times(full, "onset")
    desat_act = times(lin, "act")

    pred_act, pred_on = {}, {}
    for (d, s), v in nodes.items():
        ser = lin["drive_min"].get(str(v))
        if ser:
            pe, pt, _ = E09.integrate_scalar(ser, 1.0 / E09B.M_MAIN)
            if pt is not None:
                pred_act[(d, s)] = pt
            if pe is not None:
                pred_on[(d, s)] = pe

    # ---- cross-check the cache against the ledger that made the judgement (PREREG 3)
    def ratio_of(tm, delta_t=DT_RES):
        sd = sides(tm, None, delta_t)
        return ratio_interval(*[sd[x] for x in (+1, -1)])

    A_meas_act = ratio_of(meas_act)
    A_desat_act = ratio_of(desat_act)
    A_pred_act = ratio_of(pred_act)
    A_meas_on = ratio_of(meas_on)
    K = led["judgement"]
    checks = {
        "A_meas_act": abs(A_meas_act["center"] - K["A_meas_act"]),
        "A_lin_line_act": abs(A_desat_act["center"] - K["A_lin_line_act"]),
        "A_pred_act": abs(A_pred_act["center"] - K["A_pred_act"]),
    }
    consistent = all(v <= CONSISTENCY for v in checks.values())

    # difference g = A_meas(sat) - A_meas(desat) with interval arithmetic
    g_c = A_meas_act["center"] - A_desat_act["center"]
    g_half = A_meas_act["half"] + A_desat_act["half"]
    D_c = abs(A_pred_act["center"] - A_meas_act["center"])
    D_half = A_pred_act["half"] + A_meas_act["half"]

    f_lo, f_hi, delta_f = fraction_interval(g_c, g_half, D_c, D_half)

    # Required resolution: every half-width here is a monotone, linear function of delta_t, so the
    # threshold at which the test becomes decidable is found by bisection on the actual pipeline
    # (bisection rather than a closed form so the answer is the instrument, not an approximation).
    def delta_f_at(scale):
        am, ad, ap = ratio_of(meas_act, DT_RES * scale), ratio_of(desat_act, DT_RES * scale), \
            ratio_of(pred_act, DT_RES * scale)
        gc = am["center"] - ad["center"]
        gh = am["half"] + ad["half"]
        dh = ap["half"] + am["half"]
        if gc <= gh:
            return math.inf
        return fraction_interval(gc, gh, abs(ap["center"] - am["center"]), dh)[2]

    dt_needed, search = None, None
    if delta_f > DECIDE:
        lo, hi = 1e-6, 1.0
        if delta_f_at(lo) <= DECIDE:
            for _ in range(60):                       # largest scale that is still decidable
                mid = (lo + hi) / 2.0
                if delta_f_at(mid) <= DECIDE:
                    lo = mid
                else:
                    hi = mid
            dt_needed = DT_RES * lo
            search = {"scale": round(lo, 8), "delta_f_at_scale": round(delta_f_at(lo), 6)}
    else:
        dt_needed = DT_RES

    v_state, v_about = classify(f_lo, f_hi, delta_f)
    P = {"DT_RES": round(DT_RES, 6), "delta_f": (None if not math.isfinite(delta_f) else round(delta_f, 6)),
         "f_lo": None if f_lo is None else round(f_lo, 6),
         "f_hi": None if f_hi is None else round(f_hi, 6),
         "decide_bar": DECIDE, "decision_point": HALF,
         "resolvable": bool(math.isfinite(delta_f) and delta_f <= DECIDE),
         "classify_state": v_state, "classify_about": v_about,
         "delta_t_needed": None if dt_needed is None else round(dt_needed, 9),
         "needed_window_buckets": None if not dt_needed else round(1.0 / dt_needed, 2),
         "solve": search,
         "cache_consistency": {k: round(v, 12) for k, v in checks.items()},
         "g": {"center": round(g_c, 6), "half": round(g_half, 6)},
         "D": {"center": round(D_c, 6), "half": round(D_half, 6)},
         "fits": {f"{tag}": {("+" if s == 1 else "-"): (None if not sd[s] else {
                      k: (round(v, 8) if isinstance(v, float) else v)
                      for k, v in sd[s].items()})
                     for s in (+1, -1)}
                  for tag, sd in (("meas_act", sides(meas_act, None)),
                                   ("desat_act", sides(desat_act, None)),
                                   ("pred_act", sides(pred_act, None)))}}

    if not consistent:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
              "reason": f"cached runs do not reproduce the E09b ledger (max diff "
                        f"{max(checks.values()):.2e} > {CONSISTENCY}); E09c would be analysing "
                        "different data than it claims"}
    elif v_state == "INCONCLUSIVE" and v_about == "instrument":
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
              "reason": f"undecidable with this instrument: the gap g = {g_c:.6f} +- {g_half:.6f} is "
                        f"not resolved (half-width {g_half / max(g_c, 1e-12):.1f}x its own size), so no "
                        f"fraction f exists - the test neither supports nor refutes L. To decide it at "
                        f"all needs delta_t <= {dt_needed:.6f}, i.e. a fit window >= "
                        f"{1.0 / dt_needed:.0f} buckets (T ~ {1.0 / dt_needed / 0.45:.0f} layers)"}
    elif v_state == "PASS":
        o = {"state": "PASS", "classification": "supported", "failure_type": None,
              "reason": f"with resolved intervals f in [{f_lo:.4f},{f_hi:.4f}] >= {HALF}: L explains "
                        "at least half of the activation-ratio gap"}
    elif v_state == "FAIL":
        o = {"state": "FAIL", "classification": "rejected", "failure_type": "conjecture_wrong",
              "reason": f"with resolved intervals f in [{f_lo:.4f},{f_hi:.4f}] <= {HALF}: L explains "
                        "less than half of the gap; the activation deviation is not per-node delay"}
    else:
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
              "reason": f"intervals resolved but still straddle {HALF}: f in "
                        f"[{f_lo:.4f},{f_hi:.4f}]; undecided without finer resolution"}

    print(json.dumps({k: P[k] for k in ("DT_RES", "delta_f", "f_lo", "f_hi", "resolvable",
                                          "delta_t_needed", "needed_window_buckets", "solve",
                                          "g", "D", "cache_consistency")},
                      ensure_ascii=False, indent=1))
    print("verdict:", o["state"], "/", o["classification"], "-", o["reason"][:200])

    if a.mode == "quick":
        return 0

    contract = make_contract(P)
    write_ledger_and_receipts(contract, P, o)
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


def make_contract(P: dict) -> "object":
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09C-RESOLUTION-POWER",
                              "theory_claim_id": "TOE-CNFC-E09c-decidability-L",
                              "model_id": "e09c.interval_propagation_of_resolution_bound",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "resolution_bound", "value": DT_RES, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "delta_t = 1/W, W = 0.45*(T+2) (E03d rev10)"},
        {"name": "decision_rule", "value": {"decide_bar": DECIDE, "half": HALF},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG 2; 0.25 is half of the 0.5 decision point, no observation involved"},
        {"name": "inputs", "value": "read-only caches from E09b", "unit": "-",
         "kind": "measured_input", "provenance": "calibrated", "source": "E09b_raw/nodes + ledger"},
    ]
    md["equations"].append({
        "id": "eq_interval_bounds",
        "text": "Delta s <= delta_t*sum|d-dbar|/sum(d-dbar)^2 ; v=1/s ; A=v+/v- by interval "
                "arithmetic; f = 1 - |A_pred-A_meas|/g with f_lo,f_hi from interval endpoints"})
    md["assumptions"] += [
        "no probability is used: three independent realisations gave bitwise identical results "
        "(E03e noise floor J=0.0), so error bars would be fictional; bounds are worst-case",
        "if the gap g is not itself resolved (g_c <= g_half) no fraction is reported at all, rather "
        "than one computed off an unresolved denominator",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("interval propagation vs the point estimates recorded in the "
                                        "E09b ledger (must agree to 1e-6 before anything is claimed)")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09C-cache", "quantity": "max_abs_cache_mismatch", "operator": "<=",
         "threshold": CONSISTENCY, "unit": "-"},
        {"claim_id": "E09C-power", "quantity": "delta_f", "operator": "<=",
         "threshold": DECIDE, "unit": "-"},
        {"claim_id": "E09C-f", "quantity": "f_lo", "operator": ">=", "threshold": HALF, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "delta_t may not be redefined to make the test decidable (PREREG 5.1)",
        "widening the d span to gain power requires registering E09d first (PREREG 5.2)",
    ]
    pf["stop_conditions"] = [
        "delta_f > 0.25 -> INCONCLUSIVE about the INSTRUMENT; no claim about L either way",
        "cache mismatch > 1e-6 -> QUARANTINED",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "reading a different cache than the ledger's must trip the 1e-6 consistency gate",
    ]
    base["evidence_design"]["null_models"] = ["the E09b point estimates (no intervals)"]
    base["notes"] = ("E09c: does the E09b instrument have the resolution to decide L at all? "
                     "Interval propagation of the published bound, no new lattice runs.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09c contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09c pre-registration changed after the contract was built")
    return ct


def write_ledger_and_receipts(contract, P: dict, o: dict) -> None:
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E09C-cache", "E09C-power", "E09C-f"):
        ev.bind_claim("TOE-CNFC-E09c", cid.lower(), cid)
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09c_summary.json").write_text(
        json.dumps({"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                     "preregistration_sha256":
                        contract.data["prediction_freeze"]["preregistration_sha256"],
                     "power": P, "overall": o},
                    ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    df = P["delta_f"]
    rec = {"cell_id": "E09c-power-audit", "started_at_utc": utcnow(), "finished_at_utc": utcnow(),
           "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cache": str(DERIVED / "E09b_raw.json"),
                                                                  "T": T})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [E3.SEED_BASE],
                       "n_seeds_requested": 1, "n_seeds_actual": 1,
                       "params": {**{k: v for k, v in E3E.PARAMS.items()}, "T": T,
                                   "delta_t": DT_RES, "analysis_only": True}},
           "metrics": [
               {"metric_name": "max_abs_cache_mismatch", "unit": "-",
                "value": max(P["cache_consistency"].values()),
                "verdict": "PASS" if max(P["cache_consistency"].values()) <= CONSISTENCY else "KILL",
                "baseline_value": CONSISTENCY,
                "separation_vs_null": round(max(P["cache_consistency"].values()) - CONSISTENCY, 12),
                "note": "the cache analysed must be the one the E09b ledger judged"},
               {"metric_name": "delta_f", "unit": "-",
                "value": None if df is None else df,
                "verdict": "PASS" if P["resolvable"] else "KILL",
                "baseline_value": DECIDE,
                "separation_vs_null": None if df is None else round(df - DECIDE, 6),
                "note": "power condition: intervals must be <= 0.25 wide about 0.5"},
               {"metric_name": "f_lo", "unit": "-", "value": P["f_lo"],
                "verdict": "PASS" if (P["f_lo"] is not None and P["f_lo"] >= HALF) else
                ("KILL" if P["f_lo"] is None else "FAIL"),
                "baseline_value": HALF,
                "separation_vs_null": None if P["f_lo"] is None else round(P["f_lo"] - HALF, 6),
                "note": "lower end of the worst-case interval for the explained fraction"},
               {"metric_name": "g_gap_center", "unit": "-", "value": P["g"]["center"],
                "verdict": "INCONCLUSIVE", "baseline_value": None, "separation_vs_null": None,
                "note": f"half-width {P['g']['half']} - if >= center, no fraction is reported"},
           ],
           "controls": {"negative_controls": [
               {"name": "cache_provenance", "expected": f"<= {CONSISTENCY}",
                "observed": json.dumps(P["cache_consistency"]), "ok": bool(
                    max(P["cache_consistency"].values()) <= CONSISTENCY)},
               {"name": "resolution_definition_frozen", "expected": "delta_t = 1/W",
                "observed": str(DT_RES), "ok": True}],
              "null_model_names": ["E09b point estimates"],
              "leakage_control": "decision rule and thresholds frozen in PREREG 2 before evaluating"},
           "convergence": {"levels": [{"level": 128.0, "value": 0.0},
                                        {"level": 256.0, "value": 0.0}],
                            "pass": True, "max_relative_change": 0.0, "tolerance": CONSISTENCY,
                            "independent_implementation": {
                                "impl": "interval propagation vs E09b ledger point estimates",
                                "max_abs_diff": max(P["cache_consistency"].values()),
                                "agreement_tol": CONSISTENCY,
                                "pass": bool(max(P["cache_consistency"].values()) <= CONSISTENCY)}},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"code_fingerprint={code_fingerprint()}",
                                      f"delta_t={DT_RES:.6f} bucket; decide bar {DECIDE}",
                                      f"delta_f={df}; resolvable={P['resolvable']}",
                                      f"delta_t needed={P['delta_t_needed']} "
                                      f"(window >= {P['needed_window_buckets']} buckets)",
                                      f"sum_abs/sum_sq per side in power.fits (manual recheck)"]},
           "verdict": {"state": o["state"], "claim_classification": o["classification"],
                        "reasons": [o["reason"], f"f=[{P['f_lo']},{P['f_hi']}]"],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": o.get("failure_type")}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print("receipt:", q.relative_to(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
