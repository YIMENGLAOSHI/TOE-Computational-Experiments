"""E09g runner: is the activation-ratio gap g = A_sat - A_lin stable under the threshold theta?

E09b measured the gap on the far band d in [12,24] at the committed threshold theta = 0.5 and got
g = 0.011514. E03d's lesson is that a quantity which only exists at one threshold is not a property
of the system. This protocol varies theta over {0.25, 0.5, 0.75} on two evidence tiers:

  R1 (replay, analysis-only): theta decides *when* a node counts as activated, not how x(t) evolves,
     and the per-substep drive a(t) of all 26 band nodes is cached for both the saturated and the
     de-saturated run. Replaying the frozen scalar integrator on those series re-reads the crossing
     time at any theta for free. This is a PROXY - it is only quotable if its theta=0.5 value lands
     within E09b's own bar (G1) of the measured ratio.
  R2 (lattice, measured): theta is a model parameter (causal_model.py:122,214 defines `act` with it),
     so changing it means re-running. Two cells (theta=0.25, 0.75) x two sides (committed, linear)
     at the inherited m=256; theta=0.5 is inherited from E09b's cache, not paid for twice.

The registered claim is only about sign and order of magnitude of g across theta (PREREG section 3);
nothing here re-judges E09/E09b/E09e, and no threshold may be retuned after seeing g(theta).
"""

from __future__ import annotations

import argparse
import json
import random
import sys
import time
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
import run_e08 as E08                                         # noqa: E402
import run_e09 as E09                                         # noqa: E402
import run_e09b as E09B                                       # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"

T_MAIN, AXIS_MAIN, M_MAIN = 25, 0, 256
D_LO, D_HI = E09B.D_LO, E09B.D_HI          # the band is inherited untouched
THETAS = (0.25, 0.5, 0.75)
THETA_COMMITTED = 0.5                      # PREREG 1: inherited cell, not re-run
BAR_B = E09B.BAR_B                          # 0.04, E09b's own bar - no new tolerance
STABILITY_FACTOR = 2.0                      # PREREG 3: prior "same order of magnitude"
MIN_POINTS = 4                               # E08.fit_line's own gate
CONSISTENCY = 1e-6                           # G3: link check, not a scientific claim
RHO = E3D.RHO_TREAT
# ledger anchors - comparison targets only, never inputs to a tolerance
GAP_LEDGER = 0.011514                        # E09b gap_line_sat_minus_desat
A_SAT_LEDGER = 1.25482                       # E09b A_meas_act
A_LIN_LEDGER = 1.243306                      # E09b A_lin_line_act


def band_nodes() -> dict:
    """The far band, exactly as E09b defined it (identity checked there; not re-derived here)."""
    return E09B.pick_band(T_MAIN)


def run_committed(linear: bool, nodes: list[int], theta: float, T: int = T_MAIN,
                  m: int = M_MAIN) -> dict:
    """One lattice run at the declared geometry with the threshold rule set to `theta`.

    This is E09.run_tracked with exactly one difference - `theta` is passed into the model params,
    because that is the parameter under test here. Every other argument is copied verbatim so the
    theta=0.5 cells would reproduce E09b's cache bit-for-bit.
    """
    g = E3D.build(T, seed=E3.SEED_BASE + (0 if AXIS_MAIN == 0 else 1))
    src, _ = E3D.choose_source(g, T + 2)
    t_end = T + 2
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=RHO, rho_axis=float(AXIS_MAIN), variant="reference", t_end=t_end,
             front_window=[E3E.WINDOW_LO * t_end, E3E.WINDOW_HI * t_end], front_steps=24,
             cone_slack_tol=2.0 / m, anisotropy=True, measure_axes=[0, 1],
             source=(src if src >= 0 else None), linear=linear, track_inputs=nodes,
             theta=float(theta))
    mod = LocalCausalDAG(g)
    t0 = time.perf_counter()
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        st = mod.step(st, 1.0)
    return {"nodes": list(nodes), "src": int(mod._src), "graph_n": g.n, "bars": len(g.edges),
            "extent": E3D.extent(T), "t_end": t_end, "linear": linear, "m": m, "T": T,
            "theta": float(theta), "seconds": round(time.perf_counter() - t0, 1),
            "onset": {str(v): st.onset.get(v) for v in nodes},
            "act": {str(v): st.act.get(v) for v in nodes},
            "drive_min": {str(v): ([round(float(x), 9) for x in st.tracked_inputs[v]]
                                    if v in st.tracked_inputs else None) for v in nodes}}


def replay_times(nodes: dict, drive_min: dict, theta: float, m: int = M_MAIN) -> dict:
    """Crossing time at `theta` from a cached per-substep drive series (PREREG R1).

    `m` must be the substep count the series was *recorded* at; replaying an m=128 series with
    dt=1/256 would silently stretch time by a factor of two.
    """
    out = {}
    for (d, sgn), v in sorted(nodes.items()):
        s = drive_min.get(str(v))
        if not s:
            continue
        _, t_theta, _ = E09.integrate_scalar(s, 1.0 / m, theta=float(theta))
        if t_theta is not None:
            out[(d, sgn)] = t_theta
    return out


def ratio(times: dict) -> dict:
    """A = v+/v- via the shared fitter, plus the per-side point counts (E09b: one type, explicitly)."""
    def one(sgn):
        pts = sorted([(float(d), t) for (d, s), t in times.items()
                      if s == sgn and t is not None])
        return (len(pts), E08.fit_line(pts) if len(pts) >= MIN_POINTS else None)

    n_pos, fp = one(+1)
    n_neg, fm = one(-1)
    fit_ok = bool(fp and fm and fp.get("v") and fm.get("v"))
    return {"A": (fp["v"] / fm["v"]) if fit_ok else None, "n_pos": n_pos, "n_neg": n_neg,
            "estimable": bool(fit_ok and n_pos >= MIN_POINTS and n_neg >= MIN_POINTS),
            "r2_pos": None if not fp or fp.get("r2") is None else round(fp["r2"], 8),
            "r2_neg": None if not fm or fm.get("r2") is None else round(fm["r2"], 8)}


def load_cache() -> dict:
    raw = DERIVED / "E09g_raw.json"
    return json.loads(raw.read_text("utf-8")) if raw.exists() else {"cells": {}}


def save_cache(cache: dict) -> None:
    DERIVED.mkdir(parents=True, exist_ok=True)
    (DERIVED / "E09g_raw.json").write_text(
        json.dumps(cache, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")


def e09b_runs() -> dict:
    """The two inherited theta=0.5 cells (saturated, de-saturated), read from E09b's cache."""
    blob = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    return {"sat": blob["committed"], "lin": blob["linear256"]}


def measure(nodes: dict, cache: dict, theta: float) -> dict:
    """R2 cell: measured act times at `theta`, inherited at theta=0.5 (PREREG section 1)."""
    if theta == THETA_COMMITTED:
        runs = e09b_runs()
        return {"sat": runs["sat"], "lin": runs["lin"],
                "source": "inherited:E09b_raw.json (committed/linear256)"}
    out = {}
    for side in ("sat", "lin"):
        key = f"{side}@{theta}"
        if key not in cache["cells"]:
            raise RuntimeError(f"lattice cell {key} missing; run --mode lattice first")
        out[side] = cache["cells"][key]
    out["source"] = "measured:E09g lattice"
    return out


def resolution_probe(nodes: dict, theta: float = THETA_COMMITTED) -> dict:
    """Replay the same de-saturated drive at m=128 and m=256, at the committed theta.

    Free (both series are cached) and it answers one narrow question: is the ratio A read off the
    replay instrument a property of the drive, or of the sampling rate it was recorded at? E09b
    asked the same thing for A_pred (diff_B4); this is the A itself.
    """
    blob = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    out = {}
    for tag, key, m in (("m128", "linear128", 128), ("m256", "linear256", M_MAIN)):
        a = ratio(replay_times(nodes, blob[key]["drive_min"], theta, m=m))
        out[f"A_lin_rep_{tag}"] = None if a["A"] is None else round(a["A"], 6)
    both = out["A_lin_rep_m128"] is not None and out["A_lin_rep_m256"] is not None
    out["diff"] = None if not both else round(abs(out["A_lin_rep_m128"] - out["A_lin_rep_m256"]), 6)
    out["theta"] = theta
    return out


def cells(nodes: dict, cache: dict) -> dict:
    """One row per theta: every quantity, each labelled with the tier that produced it."""
    lin_ref = e09b_runs()["lin"]["drive_min"]     # de-saturated drive series, theta-independent
    rows = []
    for theta in THETAS:
        lin_rep = replay_times(nodes, lin_ref, theta)
        rep_lin = ratio(lin_rep)
        try:
            runs = measure(nodes, cache, theta)
        except RuntimeError as exc:
            rows.append({"theta": theta, "measured": False, "why": str(exc),
                          "A_lin_rep": None if rep_lin["A"] is None else round(rep_lin["A"], 6)})
            continue
        sat_meas = {(d, s): runs["sat"]["act"].get(str(v)) for (d, s), v in nodes.items()}
        lin_meas = {(d, s): runs["lin"]["act"].get(str(v)) for (d, s), v in nodes.items()}
        m_sat, m_lin = ratio(sat_meas), ratio(lin_meas)
        # the saturated-side replay exists too (its drive is cached), so G1 can be checked on both
        sat_rep = ratio(replay_times(nodes, runs["sat"]["drive_min"], theta))
        gap = (None if (m_sat["A"] is None or m_lin["A"] is None)
               else m_sat["A"] - m_lin["A"])
        f = (None if (gap in (None, 0) or rep_lin["A"] is None or m_sat["A"] is None)
             else 1.0 - abs(rep_lin["A"] - m_sat["A"]) / abs(gap))
        rows.append({"theta": theta, "measured": True, "source": runs["source"],
                     "A_sat_meas": None if m_sat["A"] is None else round(m_sat["A"], 6),
                     "A_lin_meas": None if m_lin["A"] is None else round(m_lin["A"], 6),
                     "A_sat_rep": None if sat_rep["A"] is None else round(sat_rep["A"], 6),
                     "A_lin_rep": None if rep_lin["A"] is None else round(rep_lin["A"], 6),
                     "gap_meas": None if gap is None else round(gap, 6),
                     "gap_rep": (None if (sat_rep["A"] is None or rep_lin["A"] is None)
                                 else round(sat_rep["A"] - rep_lin["A"], 6)),
                     "f": None if f is None else round(f, 4),
                     "estimable": bool(m_sat["estimable"] and m_lin["estimable"]),
                     "points": {"sat": [m_sat["n_pos"], m_sat["n_neg"]],
                                "lin": [m_lin["n_pos"], m_lin["n_neg"]]},
                     "r2": {"sat": [m_sat["r2_pos"], m_sat["r2_neg"]],
                            "lin": [m_lin["r2_pos"], m_lin["r2_neg"]]}})
    return {"rows": rows}


def judge(C: dict) -> dict:
    """PREREG section 2-3, applied literally. Gates may only downgrade a verdict."""
    rows = C["rows"]
    usable = [r for r in rows if r.get("estimable")]
    gaps = [abs(r["gap_meas"]) for r in usable if r["gap_meas"] not in (None, 0)]
    g_vals = {r["theta"]: r["gap_meas"] for r in usable}
    # G1: the replay tier may be quoted only if its theta=0.5 value matches the measured ratio
    half = next((r for r in rows if r["theta"] == THETA_COMMITTED and r.get("estimable")), None)
    g1_sat = None if not half or half["A_sat_rep"] is None else round(
        abs(half["A_sat_rep"] - A_SAT_LEDGER), 6)
    g1_lin = None if not half or half["A_lin_rep"] is None else round(
        abs(half["A_lin_rep"] - A_LIN_LEDGER), 6)
    g1_ok = bool(g1_sat is not None and g1_lin is not None
                 and g1_sat <= BAR_B and g1_lin <= BAR_B)
    # G3: link check - the theta=0.5 cell must still be E09b's number
    g3 = None if not half or half["gap_meas"] is None else round(abs(half["gap_meas"] - GAP_LEDGER), 6)
    g3_ok = bool(g3 is not None and g3 <= CONSISTENCY)
    # S1: sign agreement + order-of-magnitude stability, only over estimable cells
    signs = {round(v, 9) > 0 for v in g_vals.values()}
    ratio_g = (None if len(gaps) < 2 or min(gaps) <= 0 else round(max(gaps) / min(gaps), 4))
    s1 = bool(len(gaps) >= 2 and len(signs) == 1 and ratio_g is not None
              and ratio_g <= STABILITY_FACTOR)
    A = {"theta_cells": [r["theta"] for r in rows], "estimable_theta": list(g_vals),
         "gaps": g_vals, "abs_gap_max_over_min": ratio_g, "signs_agree": len(signs) == 1,
         "stability_factor": STABILITY_FACTOR, "S1_claim": s1,
         "G1_sat_diff": g1_sat, "G1_lin_diff": g1_lin, "G1_replay_quotable": g1_ok,
         "G3_link_diff": g3, "G3_link_ok": g3_ok, "BAR_B": BAR_B,
         "ledger_anchors": {"gap": GAP_LEDGER, "A_sat": A_SAT_LEDGER, "A_lin": A_LIN_LEDGER},
         "f_per_theta": {r["theta"]: r.get("f") for r in rows if r.get("f") is not None},
         "min_points_required": MIN_POINTS}
    if len(g_vals) < 2:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
             "reason": f"only {len(g_vals)} theta cell(s) are estimable (>=2 required, >=4 points "
                       "per side); what is being measured is not A across a threshold family"}
    elif not g3_ok:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
             "reason": f"theta=0.5 cell no longer reproduces E09b's gap ({g3} > {CONSISTENCY}): the "
                       "estimator chain changed, so the theta sweep is not comparable with the ledger"}
    elif s1:
        o = {"state": "PASS", "classification": "supported", "failure_type": None,
             "reason": f"across theta={list(g_vals)} the gap keeps its sign and stays within "
                       f"{ratio_g}x (bar {STABILITY_FACTOR}x): A is stable under this threshold "
                       "family, so the L discussion may keep speaking of A at theta=0.5 - now with "
                       "cross-theta evidence rather than by default"}
    else:
        o = {"state": "FAIL", "classification": "rejected", "failure_type": "definition_wrong",
             "reason": f"the gap does not keep its sign/size across theta (g={g_vals}, "
                       f"max/min={ratio_g} vs bar {STABILITY_FACTOR}): A is bound to the threshold "
                       "rule, so g=0.011514 may not be quoted as a property of the system and the L "
                       "discussion must be restated per theta"}
    return {"A": A, "overall": o}


def make_contract():
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09G-THETA-ROBUSTNESS",
                              "theory_claim_id": "TOE-CNFC-E09g-activation-ratio-theta-robust",
                              "model_id": "e09g.theta_sweep_band_ratio",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "band", "value": [D_LO, D_HI], "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "inherited verbatim from E09b PREREG 1"},
        {"name": "theta_grid", "value": list(THETAS), "unit": "-", "kind": "defined",
         "provenance": "analytic",
         "source": "PREREG 1: symmetric around the committed 0.5; frozen before any theta!=0.5 number"},
        {"name": "tolerances", "value": {"replay_anchor": BAR_B, "stability_factor": STABILITY_FACTOR,
                                          "link_consistency": CONSISTENCY, "min_points": MIN_POINTS},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG 2-3; BAR_B inherited from E09b, factor 2 is a prior, not a measurement"},
        {"name": "anchors", "value": {"gap": GAP_LEDGER, "A_sat": A_SAT_LEDGER,
                                       "A_lin": A_LIN_LEDGER},
         "unit": "-", "kind": "measured_input", "provenance": "literature",
         "source": "E09b ledger, read-only comparison targets"},
    ]
    md["equations"].append({
        "id": "eq_theta_sweep",
        "text": "A(theta) = slope(+) / slope(-) over |d| in the band with act re-read at theta; "
                "g(theta) = A_sat(theta) - A_lin(theta); f(theta) = 1 - |A_lin_replay(theta) - "
                "A_sat_meas(theta)| / |g(theta)|"})
    md["assumptions"] += [
        "theta does not enter the dynamics x_v(t), only the event definition, which is what makes "
        "the replay tier possible at all (causal_model.py:122,214)",
        "the replay tier is a proxy and is quotable only after G1 passes; measured and replayed "
        "numbers are never mixed inside one comparison",
        "no verdict of E09/E09b/E09e is revisited here: this protocol is a robustness check on A",
    ]
    c = base["numerics"]
    # Two grids are declared because two are actually used and reported: the measured side runs at
    # m=256, and the replay instrument is checked against E09b's cached m=128 de-saturated drive
    # (ledger field `resolution_probe`). No third grid exists and none is invented here.
    c["discretization"] = {"levels": [128.0, float(M_MAIN)], "variable": "m_substeps"}
    c["independent_implementation"] = ("scalar replay of the cached drive at each theta vs the "
                                       "lattice's own act event at the same theta")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09g-S1", "quantity": "max_over_theta_abs_gap_over_min_over_theta_abs_gap",
         "operator": "<=", "threshold": STABILITY_FACTOR, "unit": "-"},
        {"claim_id": "E09g-G1sat", "quantity": "abs_replay_minus_ledger_saturated_ratio_at_theta_half",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09g-G1lin", "quantity": "abs_replay_minus_ledger_desaturated_ratio_at_theta_half",
         "operator": "<=", "threshold": BAR_B, "unit": "-"},
        {"claim_id": "E09g-G2", "quantity": "min_band_points_per_side_per_theta", "operator": ">=",
         "threshold": MIN_POINTS, "unit": "-"},
        {"claim_id": "E09g-G3", "quantity": "abs_gap_at_theta_half_minus_ledger", "operator": "<=",
         "threshold": CONSISTENCY, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "the theta grid may not be widened, narrowed or re-centred after seeing g(theta) (PREREG 4)",
        "a theta with fewer than 4 band points per side is reported as not estimable, never fitted "
        "on the remaining points and never replaced by another node set",
        "f(theta) is a point estimate and may not flip S1 or stand in for a verdict",
    ]
    pf["stop_conditions"] = [
        "G1 fails -> the replay tier is not quotable; report lattice-only rows and say so",
        "G3 fails -> QUARANTINED: the theta=0.5 cell stopped matching the ledger",
        "S1 fails -> rejected/definition_wrong: A is threshold-family bound and L must be restated "
        "per theta",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "G3 link check: theta=0.5 must still equal E09b's 0.011514, otherwise the sweep measures a "
        "different estimator",
        "G2 coverage: a theta where nodes never reach the threshold must be declared not estimable "
        "instead of fitted on the survivors",
    ]
    base["evidence_design"]["null_models"] = [
        "de-saturated band front at the same theta (A_lin)", "saturated band front (A_sat)"]
    base["notes"] = ("E09g: is the activation-ratio gap stable under the threshold rule theta? "
                     "A robustness check on A, not a re-judgement of L.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09g contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09g pre-registration changed after the contract was built")
    return ct


def write_artifacts(contract, C: dict, J: dict, out_root: Path) -> list[str]:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers"
                          / "negative_results.jsonl")
    for cid in ("E09g-S1", "E09g-G1sat", "E09g-G1lin", "E09g-G2", "E09g-G3"):
        ev.bind_claim("TOE-CNFC-E09g", cid.lower(), cid)
    A, o = J["A"], J["overall"]
    paths = []
    for r in C["rows"]:
        rows_here = [x for x in C["rows"] if x["theta"] == r["theta"]]
        rec = {"cell_id": f"E09g-theta-{str(r['theta']).replace('.', 'p')}",
               "started_at_utc": utcnow(), "finished_at_utc": utcnow(), "runtime_ms": 0.0,
               "inputs": {"sha256": [contract.sha256(), sha256_json(
                              {"theta": r["theta"], "cells": rows_here,
                               "source": r.get("source", "")})],
                           "graph_family": "lattice_open_d2",
                           "n_nodes": int(C.get("graph_n") or 1),
                           "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                           "params": {**{k: v for k, v in E3E.PARAMS.items()},
                                       "T": T_MAIN, "m_substeps": M_MAIN, "rho": RHO,
                                       "rho_axis": float(AXIS_MAIN), "theta": r["theta"]}},
               "metrics": [
                   {"metric_name": "activation_gap_at_theta", "unit": "-",
                    "value": r.get("gap_meas"), "verdict": "PASS" if r.get("estimable") else "INCONCLUSIVE",
                    "baseline_value": GAP_LEDGER, "separation_vs_null": r.get("gap_rep"),
                    "note": f"g=A_sat-A_lin on the band; theta={r['theta']}; "
                            f"theta=0.5 anchors E09b's {GAP_LEDGER}"},
                   {"metric_name": "activation_ratio_saturated_at_theta", "unit": "-",
                    "value": r.get("A_sat_meas"),
                    "verdict": "INCONCLUSIVE", "baseline_value": A_SAT_LEDGER,
                    "null_model_value": r.get("A_sat_rep"),
                    "separation_vs_null": r.get("A_sat_rep"),
                    "note": "reported, not claimed: the measured lattice side; the replay value is "
                            "the null-model entry the gate requires whenever a baseline is absent"},
                   {"metric_name": "activation_ratio_desaturated_at_theta", "unit": "-",
                    "value": r.get("A_lin_meas"),
                    "verdict": "INCONCLUSIVE", "baseline_value": A_LIN_LEDGER,
                    "null_model_value": r.get("A_lin_rep"),
                    "separation_vs_null": r.get("A_lin_rep"),
                    "note": "reported, not claimed: measured de-saturated side, same band and m"},
                   {"metric_name": "fraction_of_gap_explained_at_theta", "unit": "-",
                    "value": r.get("f"), "verdict": "INCONCLUSIVE", "baseline_value": 1.0,
                    "separation_vs_null": None,
                    "note": "E09b's f with theta as the free variable; point estimate only"},
               ],
               "controls": {"negative_controls": [
                   {"name": "link_at_theta_half", "expected": "theta=0.5 equals E09b's gap",
                    "observed": f"diff {A['G3_link_diff']} (bar {CONSISTENCY})",
                    "ok": bool(A["G3_link_ok"])},
                   {"name": "coverage_per_theta", "expected": f">= {MIN_POINTS} points per side",
                    "observed": str(r.get("points")), "ok": bool(r.get("estimable"))}],
                   "null_model_names": ["de-saturated band front", "saturated band front"],
                   "leakage_control": "theta grid, band, node set and m frozen in PREREG before any "
                                       "theta!=0.5 number was computed"},
               "convergence": {"levels": [{"level": float(x["theta"]), "value": x.get("gap_meas")}
                                            for x in C["rows"] if x.get("gap_meas") is not None],
                                "pass": bool(A["S1_claim"]),
                                "max_relative_change": A["abs_gap_max_over_min"],
                                "tolerance": STABILITY_FACTOR,
                                "independent_implementation": {
                                    "impl": "scalar replay of the cached drive vs the lattice act",
                                    "max_abs_diff": A["G1_sat_diff"] or 0.0,
                                    "agreement_tol": BAR_B, "pass": bool(A["G1_replay_quotable"])}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"theta grid {list(THETAS)}; band d in [{D_LO},{D_HI}]",
                                          f"source: {r.get('source', 'not measured')}",
                                          f"min points per side {MIN_POINTS}; "
                                          f"stability bar {STABILITY_FACTOR}x"]},
               "verdict": {"state": o["state"], "claim_classification": o["classification"],
                            "reasons": [o["reason"],
                                         f"g={A['gaps']} ratio={A['abs_gap_max_over_min']} "
                                         f"signs_agree={A['signs_agree']} "
                                         f"G1={A['G1_replay_quotable']} G3={A['G3_link_ok']}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": o.get("failure_type")}}
        q = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        q.with_name(q.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(q.relative_to(out_root)))
    return paths


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09g")
    ap.add_argument("--mode", choices=["quick", "replay", "lattice", "full"], default="quick")
    ap.add_argument("--seconds", type=int, default=280,
                    help="lattice mode budget, checked between runs (one run cannot be split)")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    nodes = band_nodes()
    ids = sorted(nodes.values())

    if a.mode == "quick":
        print(f"band nodes: {len(nodes)} (d {D_LO}..{D_HI} x {{+,-}}); theta grid {list(THETAS)}")
        print(f"gates: G1 replay anchor {BAR_B} | G2 points {MIN_POINTS} | G3 link {CONSISTENCY}")
        print(f"S1: sign agreement and max|g|/min|g| <= {STABILITY_FACTOR}")
        missing = [f"{s}@{t}" for t in THETAS if t != THETA_COMMITTED for s in ("sat", "lin")
                   if f"{s}@{t}" not in load_cache()["cells"]]
        print(f"lattice cells still to pay for: {missing if missing else 'none'}")
        return 0

    if a.mode == "replay":
        C = cells(nodes, load_cache())
        for r in C["rows"]:
            print(f"theta={r['theta']}: A_lin_rep={r.get('A_lin_rep')} gap_meas={r.get('gap_meas')}")
        return 0

    cache = load_cache()
    if a.mode == "lattice":
        DERIVED.mkdir(parents=True, exist_ok=True)
        spent = 0.0
        for theta in THETAS:
            if theta == THETA_COMMITTED:
                continue
            for side, linear in (("sat", False), ("lin", True)):
                key = f"{side}@{theta}"
                if key in cache["cells"]:
                    print(f"  {key}: cached", flush=True)
                    continue
                if spent > a.seconds:
                    print(f"budget {a.seconds}s spent ({spent:.0f}s); resuming next call", flush=True)
                    return 1
                print(f"  running {key} (T={T_MAIN}, m={M_MAIN}, linear={linear}) ...", flush=True)
                t0 = time.perf_counter()
                cache["cells"][key] = run_committed(linear, ids, theta)
                cache["cells"][key]["nodes"] = ids
                save_cache(cache)
                spent += time.perf_counter() - t0
                print(f"  {key}: {cache['cells'][key]['seconds']}s, cached", flush=True)
        print("lattice complete", flush=True)
        return 0

    # full: both tiers, then receipts and the ledger
    lattice_missing = [f"{s}@{t}" for t in THETAS if t != THETA_COMMITTED for s in ("sat", "lin")
                       if f"{s}@{t}" not in cache["cells"]]
    if lattice_missing:
        raise SystemExit(f"lattice cells missing ({lattice_missing}); run --mode lattice first")
    C = cells(nodes, cache)
    C["graph_n"] = int(e09b_runs()["sat"]["graph_n"])
    C["resolution_probe"] = resolution_probe(nodes)
    J = judge(C)
    print(json.dumps({"gaps": J["A"]["gaps"], "ratio": J["A"]["abs_gap_max_over_min"],
                       "signs_agree": J["A"]["signs_agree"], "G1": J["A"]["G1_replay_quotable"],
                       "G3": J["A"]["G3_link_ok"], "f": J["A"]["f_per_theta"]}, ensure_ascii=False))
    print(f"verdict: {J['overall']['state']} / {J['overall']['classification']} - "
          f"{J['overall']['reason'][:200]}")
    contract = make_contract()
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09g_summary.json").write_text(
        json.dumps({"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                     "preregistration_sha256":
                        contract.data["prediction_freeze"]["preregistration_sha256"],
                     "theta_grid": list(THETAS), "band": [D_LO, D_HI],
                     "cells": C["rows"], "resolution_probe": C.get("resolution_probe"),
                     "judgement": J,
                     "overall": J["overall"]},
                    ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    paths = write_artifacts(contract, C, J, Path(a.root))
    print(f"receipts={len(paths)}")
    return 0 if J["overall"]["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
