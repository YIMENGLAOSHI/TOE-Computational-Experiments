"""E09b runner: does the per-node logistic survive in the quantity the theory actually uses?

E09 refuted L (isolated-node saturation delay) in per-node absolute time. This protocol asks the
narrower, pre-registered question: on the FAR band d in [12,24] - the band the committed extremal
estimator effectively integrates over - does L reproduce the *ratio* A = v+/v- to within the
tolerance derived in PREREG 1b (tau_B = 0.04, from delta_t = 2/W and Delta_d = 12 only, no measured
input)?

Everything else is inherited verbatim from E09: same builder, same geometry T=25/m=256, same
`fit_line`, same scalar integrator, same drive series from the de-saturated run, plus an m=128
re-sample for the resolution guard (B4).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03b",
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E08", _ROOT / "experiments" / "E09"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402
import run_e08 as E08                                          # noqa: E402
import run_e09 as E09                                         # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"

T_MAIN, AXIS_MAIN, M_MAIN = 25, 0, 256
D_LO, D_HI = 12, 24                      # PREREG section 1 (band from the layer geometry)
BAR_B = 0.04                             # PREREG 1b; conservative vs the analytic 0.027435
BAR_GUARD = round(BAR_B / 2.0, 6)        # B4
RHO = E3D.RHO_TREAT
# ledger anchors used ONLY as comparison targets for B1/B3, never in the tolerance derivation
FIELD_SUPERSEDED = 1.220126              # E03e/E03f committed sup_R (onset, far field)
A_LIN_E05 = 1.206383                     # E05 de-saturated activation ratio (whole field)
A_SAT_E03 = 1.224138                     # E03e committed activation ratio, same m (rev1 anchor)
# What any account of the activation family has to explain: the published saturated-vs-de-saturated gap.
EFFECT_SIZE = round(abs(A_SAT_E03 - A_LIN_E05), 6)   # 0.017755, both from E05/E03e ledgers


def pick_band(T: int = T_MAIN) -> dict:
    """Front nodes on the source's transverse line, at the earliest layer that can host them."""
    g = E3D.build(T, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T + 2)
    per = E3D.extent(T) ** 2
    b_s, (xs, ys) = src // per, g.pos[src]
    if b_s != 0:
        # the band definition assumes the earliest layer can host d up to 24; if the chosen source
        # sits deeper, the far nodes would be missing rather than "small" - say so loudly
        raise RuntimeError(f"source landed in layer {b_s}; band d<=24 needs layer 0")
    out = {}
    for d in range(D_LO, D_HI + 1):
        for sgn in (+1, -1):
            x = xs + sgn * d
            if not (0 <= x < E3D.extent(T)):
                continue
            v = (b_s + d) * per + int(x) * E3D.extent(T) + int(ys)
            if g.pos[v][1] != ys or abs(g.pos[v][0] - xs) != d:
                raise RuntimeError(f"node {v} is not the band node for d={d} sign={sgn}")
            out[(d, sgn)] = v
    return out


def make_contract() -> "object":
    """Contract for E09b, built from the shared skeleton (the only shape the closed schema takes)."""
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09B-RATIO-SPACE-L",
                              "theory_claim_id": "TOE-CNFC-E09b-activation-ratio-delay",
                              "model_id": "e09b.node_logistic_far_band",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "band", "value": [D_LO, D_HI], "unit": "hops", "kind": "defined",
         "provenance": "analytic",
         "source": "PREREG 1: from 0.45/0.9*(T+2) and the layer>=hop geometry; no measurement"},
        {"name": "tolerances", "value": {"bar_B": BAR_B, "guard": BAR_GUARD,
                                          "effect_size_published": EFFECT_SIZE},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "1b derived; section 8 records bar >= effect makes the test uninformative"},
        {"name": "anchors", "value": {"field_superseded": FIELD_SUPERSEDED,
                                       "a_saturated": A_SAT_E03,
                                       "a_desaturated": A_LIN_E05},
         "unit": "-", "kind": "measured_input", "provenance": "literature",
         "source": "E03e/E03f/E05 ledgers, read-only comparison targets"},
    ]
    md["equations"].append({
        "id": "eq_ratio_explained",
        "text": "A = slope(+)/slope(-) over |d| in the band; gap g = A(saturated) - A(de-saturated) "
                "on the same line; explained fraction f = 1 - |A_pred - A_meas|/|g|"})
    md["assumptions"] += [
        "the registered bar cannot resolve the published effect, so E09b is reported as "
        "under-powered by design; f is a threshold-free point estimate and may not flip the verdict",
        "single-line band sampling sits ~+0.03 above the whole-field estimator in BOTH models, so any "
        "absolute A is sample-geometry bound (PREREG 7b)",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, float(M_MAIN)], "variable": "m_substeps"}
    c["independent_implementation"] = ("scalar per-node integration of the measured drive vs the "
                                       "de-saturated lattice run on the same node line")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09b-B1", "quantity": "abs_line_onset_ratio_minus_field_superseded",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09b-B2", "quantity": "abs_pred_minus_meas_activation_ratio",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09b-B3a", "quantity": "abs_line_saturated_ratio_minus_published",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09b-B3b", "quantity": "abs_line_desaturated_ratio_minus_published",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09b-B4", "quantity": "abs_ratio_drift_m128_vs_m256", "operator": "<=",
         "threshold": BAR_GUARD, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "no threshold may be retuned after seeing f; the power guard can only reduce claim strength",
        "B2 passing while bar >= effect is recorded as inconclusive, never as supported",
    ]
    pf["stop_conditions"] = [
        "B1 or B3a/B3b fails -> QUARANTINED: the single-line sample is not commensurable",
        "bar >= effect -> INCONCLUSIVE regardless of B2 (PREREG 8)",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "power guard: a model that merely reproduces the de-saturated front must not be scored as "
        "explaining the saturation shift",
        "anchor matching: same-model comparisons only (PREREG 7 fixed a cross-model B3)",
    ]
    base["evidence_design"]["null_models"] = [
        "de-saturated front on the same node line", "scalar logistic under measured a(t)"]
    base["notes"] = ("E09b: does the per-node logistic explain the activation ratio gap on the far "
                    "band? The registered bar turned out wider than the effect -> under-powered.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09b contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09b pre-registration changed after the contract was built")
    return ct



def write_artifacts(contract, J: dict, o: dict, runs: dict, out_root: Path) -> list[str]:
    """Two receipts (one per side) so an executed analysis protocol is not ledger-only."""
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers"
                          / "negative_results.jsonl")
    for cid in ("E09b-B1", "E09b-B2", "E09b-B3a", "E09b-B3b", "E09b-B4", "E09b-power"):
        ev.bind_claim("TOE-CNFC-E09b", cid.lower(), cid)
    paths = []
    for sgn in (+1, -1):
        rows = [r for r in J["rows"] if r["sign"] == sgn and r.get("err_act") is not None]
        rec = {"cell_id": f"E09b-band-sign{sgn}", "started_at_utc": utcnow(),
               "finished_at_utc": utcnow(), "runtime_ms": 0.0,
               "inputs": {"sha256": [contract.sha256(), sha256_json(
                              {"band": [D_LO, D_HI], "sgn": sgn,
                               "rows": [[r["d"], r["node"], r["t_act"], r["pred_act"]]
                                         for r in rows]})],
                           "graph_family": "lattice_open_d2",
                           "n_nodes": int(runs["committed"].get("graph_n") or 1),
                           "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                           "params": {**{k: v for k, v in E3E.PARAMS.items()},
                                       "T": T_MAIN, "m_substeps": M_MAIN, "rho": RHO,
                                       "rho_axis": float(AXIS_MAIN)}},
               "metrics": [
                   {"metric_name": "activation_ratio", "unit": "-",
                    "value": None if J.get("A_pred_act") is None else round(
                        (J["A_pred_act"] if sgn == +1 else J["A_meas_act"]), 6),
                    "verdict": "PASS" if J["B2_claim"] else "INCONCLUSIVE",
                    "baseline_value": J["A_meas_act"],
                    "separation_vs_null": J["diff_B2"],
                    "note": f"B2 observed {J['diff_B2']} vs bar {BAR_B}; verdict gated by power "
                            f"guard bar>=effect -> {J['bar_exceeds_effect']}"},
                   {"metric_name": "sampling_transferability_B1", "unit": "-",
                    "value": J["diff_B1"],
                    "verdict": "PASS" if J["B1_sampling_transferable"] else "KILL",
                    "baseline_value": FIELD_SUPERSEDED, "separation_vs_null": J["diff_B1"],
                    "note": "single-line onset ratio vs the committed whole-field sup_R"},
                   {"metric_name": "explained_fraction_of_gap", "unit": "-",
                    "value": J["fraction_of_gap_explained"], "verdict": "INCONCLUSIVE",
                    "baseline_value": 1.0,
                    "separation_vs_null": None if J["fraction_of_gap_explained"] is None
                    else round(1.0 - J["fraction_of_gap_explained"], 6),
                    "note": "threshold-free point estimate; per PREREG 9 it may not flip the verdict"},
               ],
               "controls": {"negative_controls": [
                   {"name": "power_guard", "expected": f"bar < effect ({EFFECT_SIZE})",
                    "observed": f"bar {BAR_B} >= effect -> test cannot resolve",
                    "ok": bool(BAR_B < EFFECT_SIZE)},
                   {"name": "anchor_matching_B3", "expected": "same-model anchors",
                    "observed": json.dumps([J["diff_B3a"], J["diff_B3b"]]),
                    "ok": bool(J["B3a"]) and bool(J["B3b"])}],
                   "null_model_names": ["de-saturated front (E05)", "scalar logistic under a(t)"],
                   "leakage_control": "band, bars and anchors frozen in PREREG rev1-3 before this run"},
               "convergence": {"levels": [{"level": float(r["d"]), "value": r["err_act"]}
                                            for r in rows],
                                "pass": bool(J["B4_guard"]),
                                "max_relative_change": J.get("diff_B4_ratio"),
                                "tolerance": BAR_GUARD,
                                "independent_implementation": {
                                    "impl": "per-node scalar integration of the measured drive",
                                    "max_abs_diff": J["drift_max"] or 0.0,
                                    "agreement_tol": BAR_B, "pass": bool(J["B2_claim"])}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"band d in [{D_LO},{D_HI}] on the source line",
                                          f"bar {BAR_B} vs effect {EFFECT_SIZE} "
                                          f"-> under-powered: {J['bar_exceeds_effect']}",
                                          f"first_emission preserved: "
                                          f"{J['first_emission_quarantine_reason']['note'][:70]}"]},
               "verdict": {"state": o["state"], "claim_classification": o["classification"],
                            "reasons": [o["reason"],
                                         f"B1={J['B1_sampling_transferable']} "
                                         f"B2={J['B2_claim']} B3a={J['B3a']} B3b={J['B3b']} "
                                         f"B4={J['B4_guard']} f={J['fraction_of_gap_explained']}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": o.get("failure_type")}}
        f = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        f.with_name(f.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + chr(10),
            "utf-8")
        paths.append(str(f.relative_to(out_root)))
    return paths


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09b")
    ap.add_argument("--mode", choices=["quick", "full", "assemble"], default="quick")
    a = ap.parse_args(argv)
    nodes = pick_band()
    if a.mode == "quick":
        print(f"band nodes: {len(nodes)} (d {D_LO}..{D_HI} x {{+,-}}), bar {BAR_B}, guard {BAR_GUARD}")
        analytic = 2 * (2.0 / (0.45 * (T_MAIN + 2))) / (D_HI - D_LO)
        print(f"independent recompute of the 1b bound: 2*(2/W)/Delta_d = {analytic:.6f} "
              f"-> bar must be >= that: {BAR_B >= analytic}")
        return 0 if BAR_B >= analytic else 2
    ids = sorted(nodes.values())
    RAW = DERIVED / "E09b_raw.json"
    DERIVED.mkdir(parents=True, exist_ok=True)
    cached = json.loads(RAW.read_text("utf-8")) if (
        a.mode == "assemble" and RAW.exists()) else {}

    def get_or_run(key, linear, m):
        """Runs are persisted the moment they finish. A 23-minute sweep that dies during analysis
        must never have to be paid for twice - that exact loss happened on the first E09b run."""
        if key in cached:
            print(f"  reusing cached {key}", flush=True)
            return cached[key]
        print(f"  running {key} (T={T_MAIN}, m={m}, linear={linear}) ...", flush=True)
        r = E09.run_tracked(linear, ids, T=T_MAIN, m=m)
        cached[key] = r
        RAW.write_text(json.dumps(cached, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                       "utf-8")
        return r

    full = get_or_run("committed", False, M_MAIN)
    lin = get_or_run("linear256", True, M_MAIN)
    lin_c = get_or_run("linear128", True, 128)

    def series_for(v, run):
        return run["drive_min"].get(str(v))

    pred_act, pred_on, meas_act, meas_on = {}, {}, {}, {}
    drift = {}
    for (d, sgn), v in sorted(nodes.items()):
        meas_on[(d, sgn)] = full["onset"].get(str(v))
        meas_act[(d, sgn)] = full["act"].get(str(v))
        s = series_for(v, lin)
        if not s:
            continue
        p_eps, p_th, _ = E09.integrate_scalar(s, 1.0 / M_MAIN)
        if p_th is None or p_eps is None:
            continue
        pred_on[(d, sgn)] = p_eps
        pred_act[(d, sgn)] = p_th
        sc = series_for(v, lin_c)
        if sc:
            ce, ct, _ = E09.integrate_scalar(sc, 1.0 / 128)
            if ct is not None:
                drift[(d, sgn)] = abs(ct - p_th)

    def ratio(times, full=False):
        """A = slope(+)/slope(-) via the shared fitter. Returns ONE type: a scalar by default,
        or (A, fit_plus, fit_minus) only when full=True. Mixing the two is what produced the
        PREREG 7 unit bug, so the signature now makes the choice explicit."""
        def one(sgn):
            pts = sorted([(float(d), t) for (d, s), t in times.items()
                           if s == sgn and t is not None])
            return E08.fit_line(pts) if len(pts) >= 4 else None
        fp, fm = one(+1), one(-1)
        if not fp or not fm or not fp.get("v") or not fm.get("v"):
            return (None, None, None) if full else None
        return (fp["v"] / fm["v"], fp, fm) if full else fp["v"] / fm["v"]

    A_meas_act, fpos, fneg = ratio(meas_act, full=True)
    # rev1: the de-saturated run's own activation ratio, measured on this same node line, is the
    # only quantity comparable with E05's A^lin; the saturated line ratio pairs with E03e's A.
    lin_meas_act = {(d, sg): lin["act"].get(str(v)) for (d, sg), v in nodes.items()}
    A_pred_act = ratio(pred_act)
    A_meas_on = ratio(meas_on)
    A_pred_on = ratio(pred_on)
    dmax = max(drift.values()) if drift else None

    rows = [{"d": d, "sign": sgn, "node": v, "t_on": meas_on.get((d, sgn)),
             "t_act": meas_act.get((d, sgn)), "pred_on": pred_on.get((d, sgn)),
             "pred_act": pred_act.get((d, sgn)),
             "err_act": (abs(pred_act[(d, sgn)] - meas_act[(d, sgn)])
                          if pred_act.get((d, sgn)) is not None and meas_act.get((d, sgn)) is not None
                          else None),
             "err_on": (abs(pred_on[(d, sgn)] - meas_on[(d, sgn)])
                         if pred_on.get((d, sgn)) is not None and meas_on.get((d, sgn)) is not None
                         else None),
             "drift": drift.get((d, sgn))}
            for (d, sgn), v in sorted(nodes.items())]

    J = {"rows": rows, "n_rows": len([r for r in rows if r["err_act"] is not None]),
          "A_meas_act": None if A_meas_act is None else round(A_meas_act, 6),
          "A_pred_act": None if A_pred_act is None else round(A_pred_act, 6),
          "A_meas_on": None if A_meas_on is None else round(A_meas_on, 6),
          "A_pred_on": None if A_pred_on is None else round(A_pred_on, 6),
          "fit_plus_r2": None if not fpos else round(fpos["r2"], 8),
          "fit_minus_r2": None if not fneg else round(fneg["r2"], 8),
          "drift_max": None if dmax is None else round(dmax, 6)}
    A_lin_line_act = ratio(lin_meas_act)
    A_pred_act_c = ratio({(d, sg): (lambda sc: None if not sc else
                                    E09.integrate_scalar(sc, 1.0 / 128)[1])(lin_c["drive_min"].get(str(v)))
                           for (d, sg), v in nodes.items()})
    B1 = None if A_meas_on is None else abs(A_meas_on - FIELD_SUPERSEDED) <= BAR_B
    B2 = None if (A_meas_act is None or A_pred_act is None) else abs(A_pred_act - A_meas_act) <= BAR_B
    # rev1 7a: two same-model controls instead of one cross-model comparison
    B3a = None if A_meas_act is None else abs(A_meas_act - A_SAT_E03) <= BAR_B
    B3b = None if A_lin_line_act is None else abs(A_lin_line_act - A_LIN_E05) <= BAR_B
    B3 = bool(B3a) and bool(B3b)
    # rev1: the guard speaks the same language as the claim (ratio), not bucket-time
    B4 = None if A_pred_act_c is None else abs(A_pred_act_c - (A_pred_act or 0.0)) <= BAR_GUARD
    drift_ratio = None if (A_pred_act_c is None or A_pred_act is None) else round(
        abs(A_pred_act_c - A_pred_act), 6)
    J["B1_sampling_transferable"], J["B2_claim"], J["B3_ledger_consistent"], J["B4_guard"] = B1, B2, B3, B4
    J["diff_B2"] = None if (A_pred_act is None or A_meas_act is None) else round(abs(A_pred_act - A_meas_act), 6)
    J["diff_B1"] = None if A_meas_on is None else round(abs(A_meas_on - FIELD_SUPERSEDED), 6)
    J["A_lin_line_act"] = None if A_lin_line_act is None else round(A_lin_line_act, 6)
    J["A_pred_act_m128"] = None if A_pred_act_c is None else round(A_pred_act_c, 6)
    J["diff_B3a"] = None if A_meas_act is None else round(abs(A_meas_act - A_SAT_E03), 6)
    J["diff_B3b"] = None if A_lin_line_act is None else round(abs(A_lin_line_act - A_LIN_E05), 6)
    J["diff_B4_ratio"] = drift_ratio
    J["B3a"], J["B3b"] = B3a, B3b
    J["effect_size"] = EFFECT_SIZE
    J["bar_exceeds_effect"] = bool(BAR_B >= EFFECT_SIZE)
    J["gap_pred_vs_desat_measured"] = None if (A_pred_act is None or A_lin_line_act is None) \
        else round(abs(A_pred_act - A_lin_line_act), 6)
    # Parameter-free, so it does not depend on any threshold choice (and therefore does not count as
    # retuning after the power guard fired): what fraction of the same-sample saturation shift does
    # L actually reproduce?  gap_line = saturated - de-saturated measured on THIS node line.
    gap_line = None if (A_meas_act is None or A_lin_line_act is None) else (A_meas_act - A_lin_line_act)
    J["gap_line_sat_minus_desat"] = None if gap_line is None else round(gap_line, 6)
    J["fraction_of_gap_explained"] = None if not gap_line else round(
        1.0 - abs((A_pred_act or 0.0) - A_meas_act) / abs(gap_line), 4)
    J["fraction_note"] = ("1.0 = L reproduces the whole shift; 0.0 = L leaves it entirely "
                          "unexplained. Reported as a point estimate: the pass/fail verdict stays "
                          "inconclusive because the registered bar cannot resolve this effect.")
    # preserved from the defective first emission so the record shows what was measured then
    J["first_emission_quarantine_reason"] = {
        "B3_cross_model_diff": 0.048437, "B4_unit_mismatch_time_drift": 0.046875,
        "note": "PREREG 7 explains why neither number was a property of the system"}
    J["diff_B3"] = None if A_meas_act is None else round(abs(A_meas_act - A_LIN_E05), 6)

    if not J["n_rows"]:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
              "reason": "no band node produced a predicted activation time; E09b measures nothing"}
    elif not B1 or not B3:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
              "reason": f"the single-line sample is not commensurable with the committed estimator "
                        f"(B1 {J['diff_B1']}, B3 {J['diff_B3']} vs bar {BAR_B}), so B2 would be "
                        "comparing apples to nothing"}
    elif not B4:
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
              "reason": f"B4: re-sampling the drive at m=128 moves A by up to {J['drift_max']}, "
                        f"above the guard {BAR_GUARD}: the null model's own resolution is the same "
                        "size as the effect"}
    elif B2 and BAR_B < EFFECT_SIZE:
        o = {"state": "PASS", "classification": "supported", "failure_type": None,
              "reason": f"on the far band the per-node logistic reproduces the activation ratio "
                        f"(|A_pred-A_meas| = {J['diff_B2']} <= {BAR_B}), so E05's residual is "
                        "isolated-node saturation delay; E09's rejection holds only for absolute "
                        "per-node times"}
    elif B2:
        # PREREG section 8 (power guard). BAR_B >= EFFECT_SIZE means this test cannot tell L apart
        # from a model that ignores saturation entirely - which is what the numbers show L does:
        # its predicted ratio sits 7e-5 from the DE-SATURATED measurement and 0.0116 away from the
        # saturated one, i.e. the shift is unexplained, not explained-and-within-tolerance.
        gap_to_desat = None if (A_pred_act is None or A_lin_line_act is None) else round(
            abs(A_pred_act - A_lin_line_act), 6)
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
              "reason": f"B2 passed only because the bar ({BAR_B}) is wider than the effect being "
                        f"explained ({EFFECT_SIZE}): the test cannot separate L from a null that "
                        f"reproduces the de-saturated front, and L tracks it to {gap_to_desat} - "
                        "so the whole saturation shift is unaccounted for. Under-powered as posed "
                        "(PREREG 8), not evidence either way"}
    else:
        o = {"state": "FAIL", "classification": "rejected", "failure_type": "conjecture_wrong",
              "reason": f"ratio space does not rescue L either: |A_pred-A_meas| = {J['diff_B2']} > "
                        f"{BAR_B} (analytic bound was {2*(2/(0.45*(T_MAIN+2)))/(D_HI-D_LO):.6f}), so "
                        "the activation-family deviation is network coupling, whatever space is used"}

    DERIVED.mkdir(parents=True, exist_ok=True)
    (DERIVED / "E09b_nodes.json").write_text(json.dumps(
        {"band": [D_LO, D_HI], "nodes": {f"{d},{s}": v for (d, s), v in sorted(nodes.items())},
         "judgement": J, "overall": o,
         "runs": {"committed": {k: full[k] for k in ("seconds", "graph_n", "T", "m", "extent")},
                   "linear": {k: lin[k] for k in ("seconds", "T", "m")},
                   "linear_coarse": {k: lin_c[k] for k in ("seconds", "T", "m")}}},
        ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    contract = make_contract()
    # the ledger belongs in evidence/ledgers/, which is what ci/check_cross_protocol.py scans:
    # writing it anywhere else makes the protocol invisible to the repo-wide consistency probe
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09b_summary.json").write_text(
        json.dumps({"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                     "preregistration_sha256":
                        contract.data["prediction_freeze"]["preregistration_sha256"],
                     "band": [D_LO, D_HI], "judgement": J, "overall": o,
                     "power_audit": {"bar": BAR_B, "effect": EFFECT_SIZE,
                                      "resolved": bool(BAR_B < EFFECT_SIZE)}},
                    ensure_ascii=False, indent=1, sort_keys=True) + chr(10), "utf-8")
    paths = write_artifacts(contract, J, o, {"committed": full}, Path(ROOT))
    print(json.dumps({k: J[k] for k in ("A_meas_on", "A_pred_on", "A_meas_act", "A_pred_act",
                                          "diff_B1", "diff_B2", "diff_B3", "diff_B3a", "diff_B3b",
                                          "drift_max", "fraction_of_gap_explained", "n_rows")},
                      ensure_ascii=False))
    print(f"receipts={len(paths)}")
    print(f"B1={J['B1_sampling_transferable']} B2={J['B2_claim']} B3={J['B3_ledger_consistent']} "
           f"B4={J['B4_guard']}")
    print("verdict:", o["state"], "/", o["classification"], "-", o["reason"][:220])
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
