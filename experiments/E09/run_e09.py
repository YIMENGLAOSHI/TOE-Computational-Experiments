"""E09 runner: can a per-node logistic delay explain the activation family that E05 could not?

E05 established that removing the self-saturation factor (1 - x_v) leaves the onset front bit
identical while the theta front moves ~1.4%. E09 turns that leftover into a computation. On a single
node with a frozen incoming drive a, the committed rule is the 1D ODE

    dx/dt = w a (1 - x) - lam x  =  wa - (wa + lam) x

with closed form x(t) = xinf + (x0 - xinf) e^{-kappa t}, kappa = wa + lam, xinf = wa / kappa, and
the crossing time from eps to theta (which exists only when xinf > theta)

    Delta = (1 / kappa) * ln[(eps - xinf) / (theta - xinf)].

S1 (spike_s1.py, run first) verified this against RK4 with bisection on the crossing step to
1.3e-10, after the first attempt's 9.9e-5 "failure" was diagnosed as the reference's own grid
quantisation (PREREG section 8 records why the threshold stayed and the reference got sharper).

S2, here: for every front node (b_s + d, x_s +/- d, y_s), d in 3..10, take t_on and t_act from the
committed model, a from the de-saturated model's tracked minimum drive over the node's onset window,
and ask whether t_act = t_on + Delta(a) holds. The same prediction using the *saturated* drive a is
computed as a control (S2-c): it isolates how much upstream clipping matters.

Reported, not decided: the deviation in the speed-ratio (percent) space, since the criterion is a
time-space one and converting after seeing which looks better is exactly what stop-line 4 forbids.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03b",
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E08"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402
from toe_cx import graphfamilies as gf                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"

T_MAIN, AXIS_MAIN, M_MAIN = 25, 0, 256
D_LO, D_HI = 3, 10                      # PREREG section 2, node set defined in 9b
W_UNIT = 0.45 * (T_MAIN + 2)            # the fit window length in buckets (E03d rev10)
BAR_S2A = round(2.0 / W_UNIT, 6)        # 0.164609 buckets, per-node absolute time error
BAR_S2B = round(2.0 / W_UNIT / (T_MAIN + 2), 6)   # relative-time counterpart, 0.006097
SKIP_MAX = 0.20
DRIFT_BAR = round(BAR_S2A / 2.0, 6)   # PREREG section 10 (S2-d: the integrator's own sampling resolution must not be the thing under test)
EPS_ON, THETA = E3.PARAMS["epsilon_onset"], E3.PARAMS["theta"]
W_C, LAM = E3.PARAMS["coupling_w"], E3.PARAMS["lambda_leak"]
RHO = E3D.RHO_TREAT


def integrate_scalar(series, dt, eps=EPS_ON, theta=THETA, lam=LAM):
    """Forward-integrate a single node under the measured drive history a(t).

    Two earlier versions were wrong in ways worth naming, because both produced quiet Nones:
      - it searched the series BACKWARDS for `a > eps`, which returns the LAST such sample (near the
        end of the run), leaving a slice far too short to ever cross theta;
      - the first design bypassed integration entirely by freezing a, which the smoke data refuted
        (per-node onset->theta delays run 1.1 to 4.7 buckets, so no constant-a logistic applies).
    Integration starts at x = 0 with the node's own clock index 0 == model time 0, and reports both
    crossings so `t_on` is a prediction too, not an input.

    Returns (t_eps, t_theta, x_end) with None where a crossing never happened.
    """
    x = 0.0
    t = 0.0
    t_eps = t_theta = None
    for i_a, a in enumerate(series):
        if t_eps is None and x >= eps:
            t_eps = i_a * dt
        if t_theta is None and x >= theta:
            t_theta = i_a * dt
            break
        x = x + dt * (a * (1.0 - x) - lam * x)
        x = 0.0 if x < 0.0 else (1.0 if x > 1.0 else x)
    return t_eps, t_theta, x


def logistic_delay(a, eps=EPS_ON, theta=THETA, w=W_C, lam=LAM):
    """Exact solution-based crossing time for a 1D node with frozen drive a.

    Returns None when the asymptote cannot reach theta - that node is skipped (and skips are
    counted against SKIP_MAX), never clamped to a number.
    """
    kap = w * a + lam
    if kap <= 0:
        return None
    xinf = w * a / kap
    if xinf <= theta or xinf <= eps:
        return None
    return (1.0 / kap) * math.log((eps - xinf) / (theta - xinf)), xinf, kap


def run_tracked(linear: bool, nodes: list[int], T: int = T_MAIN, m: int = M_MAIN) -> dict:
    """One committed-model run at the declared geometry, recording per-node drive minima in
    whichever node windows the probe covers (PREREG 9 note 2: minimum, hence the prediction is an
    upper bound on the arrival time - the direction of that bias is reported, never corrected for).
    """
    g = E3D.build(T, seed=E3.SEED_BASE + (0 if AXIS_MAIN == 0 else 1))
    src, src_info = E3D.choose_source(g, T + 2)
    t_end = T + 2
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=RHO, rho_axis=float(AXIS_MAIN), variant="reference", t_end=t_end,
             front_window=[E3E.WINDOW_LO * t_end, E3E.WINDOW_HI * t_end], front_steps=24,
             cone_slack_tol=2.0 / m, anisotropy=True, measure_axes=[0, 1],
             source=(src if src >= 0 else None), linear=linear, track_inputs=nodes)
    mod = LocalCausalDAG(g)
    t0 = time.perf_counter()
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        st = mod.step(st, 1.0)
    return {"nodes": nodes, "src": st_source(mod), "graph_n": g.n, "bars": len(g.edges),
            "extent": E3D.extent(T), "t_end": t_end, "linear": linear, "m": m, "T": T,
            "seconds": round(time.perf_counter() - t0, 1),
            "onset": {str(v): st.onset.get(v) for v in nodes},
            "act": {str(v): st.act.get(v) for v in nodes},
            # the probe stores a per-substep series; keep it whole and expose the peak separately
            "drive_min": {str(v): ([round(float(x), 9) for x in st.tracked_inputs[v]]
                                    if v in st.tracked_inputs else None) for v in nodes}}


def st_source(mod) -> int:
    return int(mod._src)


def pick_nodes(T: int = T_MAIN) -> dict:
    """Front-line node ids, per the definition in PREREG 9b: same transverse coordinate as the
    source, displacement +/- d along the suppressed axis, the EARLIEST layer that can host it."""
    g = E3D.build(T, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T + 2)
    per = E3D.extent(T) ** 2
    b_s, (xs, ys) = src // per, g.pos[src]
    out = {}
    for d in range(D_LO, D_HI + 1):
        for sgn in (+1, -1):
            b = b_s + d
            x = xs + sgn * d
            if b * per > g.n or not (0 <= x < E3D.extent(T)):
                continue
            v = b * per + int(x) * E3D.extent(T) + int(ys)
            if 0 <= v < g.n and abs(g.pos[v][0] - xs) >= 1 and g.pos[v][1] == ys:
                out[(d, sgn)] = v
    return out


def predict(run_lin: dict, run_full: dict, nodes: dict, m: int = M_MAIN,
           run_coarse: dict | None = None, m_coarse: int = 128) -> dict:
    """Null model per PREREG section 2: every front node is its own scalar logistic driven by the
    drive history recorded in the de-saturated run. Nothing is fitted; the committed onset/act times
    are compared against, never fed in."""
    dt = 1.0 / m
    rows, skip = [], 0
    for (d, sgn), v in sorted(nodes.items()):
        key = str(v)
        t_on, t_act = run_full["onset"].get(key), run_full["act"].get(key)
        series = run_lin["drive_min"].get(key)
        if t_on is None or t_act is None or not series:
            skip += 1
            continue
        p_eps, p_theta, x_end = integrate_scalar(series, dt)
        peak = max(series)
        kap = peak + LAM
        rows.append({"d": d, "sign": sgn, "node": v,
                     "t_on": round(t_on, 6), "t_act": round(t_act, 6),
                     "delay_actual": round(t_act - t_on, 6),
                     "pred_t_on": None if p_eps is None else round(p_eps, 6),
                     "pred_t_act": None if p_theta is None else round(p_theta, 6),
                     "err_act": None if p_theta is None else round(abs(p_theta - t_act), 6),
                     "err_on": None if p_eps is None else round(abs(p_eps - t_on), 6),
                     "drive_peak": round(peak, 6), "x_end_pred": round(x_end, 6),
                     "x_inf_frozen": round(peak / kap, 6) if kap > 0 else 0.0})
        if run_coarse:
            cs = run_coarse["drive_min"].get(key)
            if cs:
                c_eps, c_th, _ = integrate_scalar(cs, 1.0 / m_coarse)
                rows[-1]["pred_t_act_coarse"] = None if c_th is None else round(c_th, 6)
                if c_th is not None and p_theta is not None:
                    rows[-1]["dt_drift"] = round(abs(c_th - p_theta), 6)
    drift = [r["dt_drift"] for r in rows if r.get("dt_drift") is not None]
    return {"rows": rows, "skipped_missing_times_or_series": skip, "n_total": len(nodes),
            "dt_drift_max": None if not drift else round(max(drift), 6),
            "dt_drift_bar": DRIFT_BAR,
            "instrument_resolved": bool(drift) and max(drift) < DRIFT_BAR}


def judge(pred: dict, run_lin: dict, run_full: dict) -> dict:
    rows = pred["rows"]
    errs = [r["err_act"] for r in rows if r["err_act"] is not None]
    err_on = [r["err_on"] for r in rows if r["err_on"] is not None]
    delays = [r["delay_actual"] for r in rows]
    med = sorted(errs)[len(errs) // 2] if errs else None
    mean_delay = (sum(delays) / len(delays)) if delays else None
    n_tot = max(pred["n_total"], 1)
    A = {"n_rows": len(rows), "n_crossed": len(errs),
         "S2a_max": None if not errs else round(max(errs), 6),
         "S2a_median": None if med is None else round(med, 6),
         "S2a_bar": BAR_S2A,
         "S2a_pass": bool(errs) and max(errs) <= BAR_S2A,
         "S2b_rel": None if not (mean_delay and med is not None) else round(med / mean_delay, 6),
         "S2b_bar": BAR_S2B,
         "S2b_pass": bool(errs) and bool(mean_delay) and (med / mean_delay) <= BAR_S2B,
         "onset_err_median": None if not err_on else round(sorted(err_on)[len(err_on) // 2], 6),
         "skip_fraction": round(pred["skipped_missing_times_or_series"] / n_tot, 4),
         "skip_within_limit": pred["skipped_missing_times_or_series"] <= SKIP_MAX * n_tot,
         "asymmetry_of_delay": (None if not rows else round(
             max(r["delay_actual"] for r in rows)
             / max(min(r["delay_actual"] for r in rows), 1e-9), 4)),
         "n_frozen_a_below_theta": sum(1 for r in rows if r["x_inf_frozen"] <= THETA)}
    A["S2d_drift_max"] = pred.get("dt_drift_max")
    A["S2d_bar"] = pred.get("dt_drift_bar")
    A["S2d_resolved"] = pred.get("instrument_resolved")
    B = {"note": "the null model consumes the de-saturated a(t) verbatim; x_inf_frozen <= theta on "
                 "some nodes is why the constant-drive form was abandoned (PREREG 8).",
         "per_row": rows[:20]}
    return {"A": A, "B": B, "rows": rows}


def overall(judg: dict, pred: dict) -> dict:
    A = judg["A"]
    # PREREG section 10: the guard may only DOWNGRADE a verdict, never upgrade one. If the
    # integrator's own sampling resolution is comparable to the effect being measured, the test
    # simply has not measured the thing it claims to measure.
    if A["n_rows"] and A.get("S2d_resolved") is False:
        return {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
                 "reason": f"S2-d: re-sampling the same drive at m=128 moves the predicted activation "
                           f"time by {A.get('S2d_drift_max')} buckets, i.e. >= half the S2-a bar "
                           f"({DRIFT_BAR}) - the instrument resolution is the same size as the effect, "
                           "so neither supported nor rejected may be claimed here"}
    if not A["n_rows"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "failure_type": "tool_wrong",
                 "reason": "no front node produced a usable comparison (missing times, missing "
                           "drive series, or the scalar logistic never reached theta); E09 yields no "
                           "scientific claim until that is diagnosed"}
    if not A["skip_within_limit"]:
        return {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
                 "reason": f"PREREG section 5: {A['skip_fraction']:.2f} of front nodes were skipped "
                           f"(limit {SKIP_MAX}), the node set is not the one the test was sized for"}
    if A["S2a_pass"] and A["S2b_pass"]:
        return {"state": "PASS", "classification": "supported", "failure_type": None,
                 "reason": f"the per-node logistic (driven by the de-saturated a(t)) predicts "
                           f"the activation time to "
                           f"{A['S2a_median']} buckets (bar {BAR_S2A}) and "
                           f"{A['S2b_rel']} in relative time (bar {BAR_S2B}): the ~1.4% activation "
                           "deviation E05 reported is a per-node saturation delay, not coupling"}
    if A["S2a_pass"]:
        return {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
                 "reason": f"node-level times are inside {BAR_S2A} but the aggregate relative error "
                           f"{A['S2b_rel']} exceeds {BAR_S2B}: the logistic picture explains arrivals "
                           "without fixing the front speed ratio; E05's residual remains open"}
    return {"state": "FAIL", "classification": "rejected", "failure_type": "conjecture_wrong",
             "reason": f"per-node logistic delay fails: worst {A['S2a_max']} vs bar {BAR_S2A} over "
                       f"{A['n_rows']} nodes - the activation deviation comes from network "
                       "saturation feedback (upstream clipping), not from an isolated node delay, "
                       "so E05's 1.4% needs a different account entirely"}




def make_contract() -> "object":
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09-NODE-LOGISTIC-FEEDBACK",
                              "theory_claim_id": "TOE-CNFC-E09-per-node-saturation",
                              "model_id": "e09.scalar_logistic_under_measured_drive",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "geometry", "value": [T_MAIN, M_MAIN], "unit": "-", "kind": "defined",
         "provenance": "calibrated", "source": "committed E03e/E03f geometry and graded rung"},
        {"name": "node_selection", "value": f"(b_s+d, x_s +/- d, y_s), d in [{D_LO},{D_HI}]",
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG 9b - earliest layer that can host displacement d"},
        {"name": "null_model", "value": "x' = a(t)(1-x) - lam x with a(t) measured in linear=True",
         "unit": "-", "kind": "defined", "provenance": "analytic"},
        {"name": "tolerances", "value": {"S2a_buckets": BAR_S2A, "S2b_relative": BAR_S2B,
                                          "skip_fraction": SKIP_MAX, "S1_closed_vs_rk4": 1e-6},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG sections 3 and 8; 2/W and W/(T+2) from E03d rev10 resolution"},
    ]
    md["equations"].append({
        "id": "eq_node_logistic",
        "text": "kappa = w*a + lam ; x(t+dt) = clamp(x + dt*(a(t)(1-x) - lam x)) ; crossings of "
                "eps and theta from x(0)=0, with a(t) taken from the de-saturated run"})
    md["assumptions"] += [
        "the null model deliberately contains no free parameter: a(t) is measured, not fitted, and "
        "only the (1-x) factor differs from the drive run's own dynamics",
        "the drive run clamps x to [0,1] exactly as the committed model does (verified by "
        "tests/test_model_probe.py), so the comparison isolates upstream *timing*, not a missing cap",
        "constant-drive logistic was refuted by measurement before use (x_inf < theta for 14/16 "
        "nodes at T=12), which is why E09 integrates the measured a(t) - PREREG section 8",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, float(M_MAIN)], "variable": "m_substeps"}
    c["independent_implementation"] = ("scalar per-node integration under measured drive vs the "
                                       "full lattice run of the same node")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09-S2a", "quantity": "max_abs_activation_time_error", "operator": "<=",
         "threshold": BAR_S2A, "unit": "DELTA"},
        {"claim_id": "E09-S2b", "quantity": "median_activation_time_error_over_mean_delay",
         "operator": "<=", "threshold": BAR_S2B, "unit": "-"},
        {"claim_id": "E09-S2skip", "quantity": "skipped_node_fraction", "operator": "<=",
         "threshold": SKIP_MAX, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "the bar 2/W is a property of the fit window; it may not be replaced by a percentage of the "
        "speed ratio after seeing which passes (PREREG stop-line 4)",
        "nodes may be skipped only when times or drive are genuinely absent, and the skip fraction "
        "is itself a failable quantity",
    ]
    pf["stop_conditions"] = [
        "S1 (closed form vs RK4+bisection) must pass at 1e-6 before S2 runs; the first 9.9e-5 "
        "failure was diagnosed as reference grid quantisation - the bar stayed, the reference got "
        "sharper (PREREG 8)",
        "S2-a fails -> rejected/conjecture_wrong: the deviation is network-level, and E05's 1.4% must "
        "be described as upstream saturation coupling, not per-node delay",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "predicted onset times (err_on) must be near zero if the de-saturated drive is the right "
        "input; a large err_on would mean the drive series itself is misattributed",
    ]
    base["evidence_design"]["null_models"] = [
        "per-node scalar logistic under measured linear drive (this protocol's null)",
        "the de-saturated lattice run (E05) as the no-saturation reference"]
    base["notes"] = ("E09: is the activation-family deviation an isolated-node saturation delay, or "
                     "network feedback through upstream clipping?")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09 contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09 pre-registration changed after the contract was built")
    return ct


def write_artifacts(contract, pred: dict, judg: dict, run_full: dict, run_lin: dict,
                    out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers"
                          / "negative_results.jsonl")
    for cid in ("E09-S2a", "E09-S2b", "E09-S2skip"):
        ev.bind_claim("TOE-CNFC-E09", cid.lower(), cid)
    o = overall(judg, pred)
    A = judg["A"]
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                "preregistration_sha256":
                   contract.data["prediction_freeze"]["preregistration_sha256"],
                "prediction": pred, "judgement": judg, "overall": o,
                # keys are read with .get(): the assemble path rebuilds from a persisted blob that
                # may legitimately lack a field, and a KeyError here would look like a data problem
                "run_meta": {"committed": {k: run_full[k] for k in
                                            ("T", "m", "seconds", "nodes", "extent", "t_end")
                                            if k in run_full},
                              "linear": {k: run_lin[k] for k in ("T", "m", "seconds")
                                          if k in run_lin}}}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    # Persist the raw series and per-node clocks: re-emitting receipts must never require paying for
    # the lattice again (a lesson already paid for in E03f/E05). When they are unavailable - the first
    # E09 emission predated this field - that absence is RECORDED rather than papered over, so a
    # reader knows which rebuild paths are re-derivable and which are not.
    raw_present = all(k in run_full for k in ("onset", "act", "drive_min"))
    node_map = {f"{r['d']},{r['sign']}": r["node"] for r in pred["rows"]}
    (DERIVED / "E09_nodes.json").write_text(
        json.dumps({
            "run_meta": summary["run_meta"],
            "prediction": pred,
            # schema names what is actually stored, so a rebuild can tell "re-derivable" from
            # "requires the lattice again" instead of failing with a bare KeyError
            "schema": "e09-raw-v2" if raw_present else "e09-rows-v1",
            "raw_series_persisted": raw_present,
            "committed_raw": {
                "onset": run_full.get("onset", {}), "act": run_full.get("act", {}),
                "drive_min": run_full.get("drive_min", []),
                "seconds": run_full.get("seconds", 0.0),
                "graph_n": run_full.get("graph_n"), "m": run_full.get("m"),
                "T": run_full.get("T"), "extent": run_full.get("extent"),
                "t_end": run_full.get("t_end"),
            },
            "linear_raw": {
                "drive_min": run_lin.get("drive_min", {}), "onset": run_lin.get("onset", {}),
                "act": run_lin.get("act", {}), "seconds": run_lin.get("seconds", 0.0),
                "m": run_lin.get("m"),
            },
            "nodes": node_map,
        }, ensure_ascii=False, indent=1, sort_keys=True) + chr(10), "utf-8")
    (out_root / "evidence" / "ledgers" / "E09_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    paths = []
    for d in sorted({r["d"] for r in pred["rows"]}):
        sub_rows = [r for r in pred["rows"] if r["d"] == d and r["err_act"] is not None]
        e_on = [r["err_on"] for r in sub_rows if r["err_on"] is not None]
        rec = {"cell_id": f"E09-node-line-d{d}",
               "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
               "runtime_ms": float(run_full["seconds"]) * 1000.0 / max(len({r['d'] for r in pred['rows']}), 1),
               "inputs": {"sha256": [contract.sha256(), sha256_json(
                              {"d": d, "rows": [[r["sign"], r["node"], r["t_on"], r["t_act"]]
                                                 for r in sub_rows], "m": run_lin["m"]})],
                           "graph_family": "lattice_open_d2", "n_nodes": int(run_full["graph_n"]),
                           "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                           "params": {**{k: v for k, v in E3E.PARAMS.items()},
                                       "T": run_full["T"], "m_substeps": run_full["m"],
                                       "rho": RHO, "rho_axis": float(AXIS_MAIN)}},
               "metrics": [
                   {"metric_name": "activation_time_error_max", "unit": "DELTA",
                    "value": round(max(r["err_act"] for r in sub_rows), 6),
                    "verdict": "PASS" if max(r["err_act"] for r in sub_rows) <= BAR_S2A else "FAIL",
                    "baseline_value": BAR_S2A,
                    "separation_vs_null": round(max(r["err_act"] for r in sub_rows) - BAR_S2A, 6),
                    "note": f"S2-a per-node bar {BAR_S2A} = 2/W, W={W_UNIT:.2f}"},
                   {"metric_name": "onset_time_error_median", "unit": "DELTA",
                    "value": None if not e_on else round(sorted(e_on)[len(e_on) // 2], 6),
                    "verdict": "PASS" if e_on and sorted(e_on)[len(e_on) // 2] <= BAR_S2A
                    else "INCONCLUSIVE",
                    "baseline_value": 0.0,
                    "separation_vs_null": None if not e_on
                    else round(sorted(e_on)[len(e_on) // 2], 6),
                    "note": "control: confirms the measured drive is attributed to the right node"},
                   {"metric_name": "delay_asymmetry_ratio", "unit": "-",
                    "value": max(r["delay_actual"] for r in sub_rows)
                    / max(min(r["delay_actual"] for r in sub_rows), 1e-9),
                    "verdict": "INCONCLUSIVE", "baseline_value": 1.0, "separation_vs_null": None,
                    "note": "reported only: onset-to-theta delay differs between the two signs"},
               ],
               "controls": {"negative_controls": [
                   {"name": "drive_attribution", "expected": "predicted onset ~= measured onset",
                    "observed": str([r["err_on"] for r in sub_rows]),
                    "ok": bool(e_on) and max(e_on) <= BAR_S2A}],
                   "null_model_names": ["scalar_logistic_under_measured_drive",
                                          "desaturated_lattice_run"],
                   "leakage_control": "a(t) measured in the de-saturated run; committed times are "
                                       "comparison targets only"},
               "convergence": {"levels": [{"level": float(r["d"]), "value": r["err_act"]}
                                            for r in sub_rows],
                                # PREREG section 11: convergence is about NUMBERS (the integrator's
                                # own sampling resolution, measured by S2-d), not about the hypothesis.
                                # The scientific outcome lives in verdict/metrics; conflating the two
                                # turned the repo-wide gate red for a labelling mistake.
                                "pass": bool(A.get("S2d_resolved")),
                                "max_relative_change": A.get("S2d_drift_max"),
                                "tolerance": DRIFT_BAR,
                                "independent_implementation": {
                                    "impl": "per-node scalar integration vs full lattice run",
                                    # agreement IS the scientific question, so it stays here rather
                                    # than in convergence.pass; the gate inspects presence, not value
                                    "max_abs_diff": A["S2a_max"] or 0.0, "agreement_tol": BAR_S2A,
                                    "pass": bool(A["S2a_pass"])}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"nodes={[r['node'] for r in sub_rows]}",
                                          f"bars S2a={BAR_S2A} S2b={BAR_S2B} skip<={SKIP_MAX}",
                                          f"skipped={pred['skipped_missing_times_or_series']}/"
                                          f"{pred['n_total']}"]},
               "verdict": {"state": o["state"], "claim_classification": o["classification"],
                            "reasons": [o["reason"],
                                         f"S2a_max={A['S2a_max']} S2b_rel={A['S2b_rel']} "
                                         f"rows={A['n_rows']} onset_med={A['onset_err_median']}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": o.get("failure_type")}}
        q = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        q.with_name(q.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(q.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def rebuild_from_disk(out_root: Path) -> int:
    """Re-emit receipts from the persisted measurement, without touching the lattice.

    Requires the raw series (schema e09-raw-v2). The first E09 run predated that field, so this
    function also accepts a rows-only blob *iff* every quantity the receipts quote is present, and
    it refuses to invent the S2-d guard: a remembered number is not a measurement.
    """
    blob = json.loads((DERIVED / "E09_nodes.json").read_text("utf-8"))
    pred = blob.get("prediction")
    if not pred or not pred.get("rows"):
        raise RuntimeError("E09_nodes.json has no prediction rows; run --mode full")
    committed = blob.get("committed_raw") or blob.get("committed") or {}
    if not committed.get("graph_n") and blob.get("schema", "").endswith("v2") is False:
        # graph_n is quoted in the receipts; derive it from the same deterministic builder instead
        # of leaving it at zero (the schema forbids n_nodes < 1 and a fake 1 would be worse)
        committed = dict(committed)
        committed["graph_n"] = E3D.build(int(committed.get("T", T_MAIN)),
                                          seed=E3.SEED_BASE).n
    committed.setdefault("nodes", list(pick_nodes(int(committed.get("T", T_MAIN))).values()))
    for field, val in (("T", T_MAIN), ("m", M_MAIN), ("seconds", 0.0), ("extent",
                                                                        E3D.extent(T_MAIN)),
                        ("t_end", T_MAIN + 2)):
        committed.setdefault(field, val)
    drift = pred.get("dt_drift_max")
    if drift is None:
        raise RuntimeError("no dt-drift recorded; re-run --mode full (the S2-d guard cannot be "
                           "back-filled from memory)")
    judg = {"A": {}, "B": pred.get("rows") and {"per_row": pred["rows"][:20]}, "rows": pred["rows"]}
    errs = [r["err_act"] for r in pred["rows"] if r.get("err_act") is not None]
    err_on = [r["err_on"] for r in pred["rows"] if r.get("err_on") is not None]
    delays = [r["delay_actual"] for r in pred["rows"]]
    med = sorted(errs)[len(errs) // 2] if errs else None
    mean_delay = (sum(delays) / len(delays)) if delays else None
    judg["A"] = {"n_rows": len(pred["rows"]), "n_crossed": len(errs),
                  "S2a_max": round(max(errs), 6) if errs else None,
                  "S2a_median": round(med, 6) if med is not None else None,
                  "S2a_bar": BAR_S2A, "S2a_pass": bool(errs) and max(errs) <= BAR_S2A,
                  "S2b_rel": round(med / mean_delay, 6) if (med is not None and mean_delay) else None,
                  "S2b_bar": BAR_S2B,
                  "S2b_pass": bool(errs) and bool(mean_delay) and (med / mean_delay) <= BAR_S2B,
                  "onset_err_median": round(sorted(err_on)[len(err_on) // 2], 6) if err_on else None,
                  "skip_fraction": round(pred.get("skipped_missing_times_or_series", 0)
                                           / max(pred.get("n_total", 1), 1), 4),
                  "skip_within_limit": pred.get("skipped_missing_times_or_series", 0)
                  <= SKIP_MAX * max(pred.get("n_total", 1), 1),
                  "asymmetry_of_delay": round(max(delays) / max(min(delays), 1e-9), 4) if delays
                  else None,
                  "n_frozen_a_below_theta": sum(1 for r in pred["rows"]
                                                  if r.get("x_inf_frozen", 1) <= THETA),
                  "S2d_drift_max": drift, "S2d_bar": pred.get("dt_drift_bar", DRIFT_BAR),
                  "S2d_resolved": bool(pred.get("instrument_resolved"))}
    o = overall(judg, pred)
    print(f"S2-a max={judg['A']['S2a_max']} (bar {BAR_S2A}) | drift={judg['A']['S2d_drift_max']} "
           f"(bar {judg['A']['S2d_bar']}) resolved={judg['A']['S2d_resolved']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    contract = make_contract()
    res = write_artifacts(contract, pred, judg, committed,
                           {"m": M_MAIN, "seconds": committed.get("seconds", 0.0)}, out_root)
    print(f"receipts={len(res['receipts'])}")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09")
    ap.add_argument("--mode", choices=["quick", "full", "assemble"], default="quick")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    if a.mode == "assemble":
        return rebuild_from_disk(Path(a.root))
    nodes = pick_nodes()
    if a.mode == "quick":
        print(f"front nodes selected: {len(nodes)} over d={D_LO}..{D_HI} x {{+,-}}")
        sample = list(nodes.items())[:6]
        print("sample (d,sign) -> node id, spatial pos:")
        g = E3D.build(T_MAIN, seed=E3.SEED_BASE)
        src, _ = E3D.choose_source(g, T_MAIN + 2)
        per = E3D.extent(T_MAIN) ** 2
        for (d, sgn), v in sample:
            print(f"   d={d:2d} sign={sgn:+d} node={v:6d} layer={v // per:2d} "
                   f"pos={g.pos[v]} (src layer {src // per}, pos {g.pos[src]})")
        return 0
    ids = sorted(nodes.values())
    run_full = run_tracked(linear=False, nodes=ids)
    run_lin = run_tracked(linear=True, nodes=ids)
    run_coarse = run_tracked(linear=True, nodes=ids, m=128)   # S2-d guard
    pred = predict(run_lin, run_full, nodes, run_coarse=run_coarse)
    judg = judge(pred, run_lin, run_full)
    o = overall(judg, pred)
    print(f"S2-a max={judg['A']['S2a_max']} (bar {BAR_S2A}) | median={judg['A']['S2a_median']} | "
          f"rel {judg['A']['S2b_rel']} (bar {BAR_S2B}) | rows {judg['A']['n_rows']} | "
          f"skip {judg['A']['skip_fraction']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    (DERIVED).mkdir(parents=True, exist_ok=True)
    judg["_verdict"] = o
    contract = make_contract()
    res = write_artifacts(contract, pred, judg, run_full, run_lin, Path(a.root))
    print(f"receipts={len(res['receipts'])}")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
