"""E03e runner: does the support-front anisotropy converge to a plateau, or retreat to 1?

E03d established the positive half of the axis-coupling reading (D1-D4: the activation front
follows whichever axis the rule suppresses, mirrors exactly under x<->y, and is scale-stable), and
then FAILED its frozen D5 (recompute D1-D3 on the epsilon-onset / "support" fronts) because the
coarsest rung reported sup_R = 1.011 against a 1.10 floor. E03d rev10 showed why that failure is
uninformative about physics: at T=12 the fit window is 6.3 buckets, so a single integer-staircase
hop moves the fitted slope by 1/6.3 = 0.159 - the rung had no power to resolve the threshold at all.

So E03e refuses to ask "is sup_R > 1.10?" at a fixed resolution and asks the question that has an
answer:

    does sup_R(m) tend to a plateau above 1, or to 1, as the temporal refinement m grows?

Two mechanism readings, both non-null and mutually exclusive:

    H_same  : reachability itself carries direction (plateau >= 1.10)
    H_theta : direction exists only in the threshold-crossing rule (plateau within 1 +- 0.05)

Neither outcome is an escape hatch: the protocol is graded, and "inconclusive" survives only for
the middle band of the plateau height (E03e PREREG section 4) or for tool-level quarantine.

Geometry: 2D open lattice DAG, suppression axis rotated instead of a null hunted (E03d paradigm).
Power gate (PREREG rev1): the fit window 0.45*t_end must span >= 12 buckets, so the treated rung is
T=25 (window 12.15, slope resolution 0.082). Nothing here is chosen from observed sup_R values.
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
sys.path.insert(0, str(_ROOT))
sys.path.insert(0, str(_ROOT / "experiments" / "E03"))
sys.path.insert(0, str(_ROOT / "experiments" / "E03b"))
sys.path.insert(0, str(_ROOT / "experiments" / "E03d"))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
from toe_cx import graphfamilies as gf                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
PARTIAL_DIR = ROOT / "data" / "derived"

# ---- frozen design (PREREG section 2 + rev1 power gate) --------------------------------------
T_TREAT = 25                  # window = 0.45 * 27 = 12.15 buckets -> slope resolution 0.082
T_CALIB = 12                  # rho=1 exactness row; symmetric by construction, so no power need
M_LADDER = [16, 32, 64, 128]  # refinement axis; 64/128 are the pair E1 actually grades
M_FIT = 64                    # the "reference" refinement for the cheap bookkeeping fields
AXES = (0, 1)
RHO_TREAT, RHO_CAL = E3D.RHO_TREAT, E3D.RHO_CAL
WINDOW_LO, WINDOW_HI = 0.45, 0.90
MIN_WINDOW_BUCKETS = 12.0     # rev1 power gate, taken from E03d rev10 (a formula, not a result)

# ---- frozen thresholds (PREREG section 3): all borrowed, none invented here ------------------
PLATEAU_HIGH = E3D.FOLLOW_MIN    # 1.10  -> H_same
PLATEAU_LOW = 1.0 + E3D.ORTH_TOL  # 1.05 -> H_theta is "|sup_R-1| <= 0.05"
MIR_TOL = E3D.TRANS_TOL          # 0.05  -> E4 transposition
RESID_TOL = 0.05                 # 0.05  -> E1 (the A5 residual threshold of E03d)
A_STABLE_TOL = 0.02              # 0.02  -> E2 (the finest-rung residual of E03d A5)
CAL_TOL = E3D.CAL_TOL            # 0.05  -> E5 calibration rows
PARAMS = E3D.PARAMS


# ---------------------------------------------------------------- power gate (checked before compute)


def window_buckets(T: int) -> float:
    return (WINDOW_HI - WINDOW_LO) * (T + 2)


def slope_resolution(T: int) -> float:
    """One integer hop of a staircase front, spread over the fit window, is a slope error of
    1/window. Published per rung and the reason the treated rung is T=25, not T=12."""
    return 1.0 / window_buckets(T)


def power_check() -> dict:
    """Refuse to compute on an under-powered rung. This gate exists because E03d's D5 failure was
    caused by exactly that, and the fix must be structural rather than a re-graded threshold."""
    rows = {"T_TREAT": {"T": T_TREAT, "window_buckets": round(window_buckets(T_TREAT), 4),
                          "slope_resolution": round(slope_resolution(T_TREAT), 4),
                          "ok": window_buckets(T_TREAT) >= MIN_WINDOW_BUCKETS},
             "T_CALIB": {"T": T_CALIB, "window_buckets": round(window_buckets(T_CALIB), 4),
                          "slope_resolution": round(slope_resolution(T_CALIB), 4),
                          "ok": True,
                          "why_exempt": "rho=1.0 is an exactness row: the lattice is symmetric by "
                                          "construction, so A-1 and sup_R-1 are 0 up to float "
                                          "noise and need no statistical power"}}
    return rows


def cell_plan() -> list[tuple[int, int, float]]:
    """Two treated cells (axis 0 / axis 1, same T and seed family, so the pair IS the transposition
    test) plus one exact calibration cell."""
    return ([(T_TREAT, ax, RHO_TREAT) for ax in AXES] + [(T_CALIB, 0, RHO_CAL)])


# ---------------------------------------------------------------- one cell over the refinement ladder

def metrics_at(T: int, axis: int, rho: float, m: int) -> dict:
    """Run the declared system at refinement m and return every quantity E03e grades.

    Same construction as E03d (same graph builder, same source-room rule, same window, same
    theta/epsilon) so the two protocols are commensurable; only the ladder reaches m=128."""
    t_end = T + 2
    win = [WINDOW_LO * t_end, WINDOW_HI * t_end]
    g = E3D.build(T, seed=E3.SEED_BASE + axis)
    src, src_info = E3D.choose_source(g, t_end)
    if src < 0:
        return {"m": m, "void_no_room": True, "nodes": g.n, "bars": len(g.edges),
                "extent": E3D.extent(T), "t_end": t_end}
    p = dict(PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=rho, rho_axis=float(axis), variant="reference", t_end=t_end,
             front_window=win, front_steps=24, cone_slack_tol=2.0 / m,
             anisotropy=True, measure_axes=list(AXES), source=(src if src >= 0 else None))
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        st = mod.step(st, 1.0)
    o = mod.observables(st)
    f = lambda x: None if x is None else round(float(x), 6)
    out = {"m": m, "nodes": g.n, "bars": len(g.edges), "extent": E3D.extent(T), "t_end": t_end,
           "A0": f(o.get("anisotropy_axis0")), "A1": f(o.get("anisotropy_axis1")),
           "vp0": f(o.get("v_plus_axis0")), "vm0": f(o.get("v_minus_axis0")),
           "vp1": f(o.get("v_plus_axis1")), "vm1": f(o.get("v_minus_axis1")),
           "sup_vp0": f(o.get("v_plus_support_axis0")), "sup_vm0": f(o.get("v_minus_support_axis0")),
           "sup_vp1": f(o.get("v_plus_support_axis1")), "sup_vm1": f(o.get("v_minus_support_axis1")),
           "violation_rate": f(o["violation_rate"]),
           "premature_onset_rate": f(o["premature_onset_rate"]),
           "upstream_leak": f(o["upstream_leak"]), "cone_slack": f(o["cone_slack"]),
           "activation_fraction": f(o["activation_fraction"]),
           "influence_fraction": f(o["influence_fraction"]),
           "onset_delay_mean": f(o.get("onset_delay_mean")),
           "source_offset": [f(v) for v in E3D.source_offset(g, mod._src)[:2]],
           "void_no_room": False}
    # the +- ratio on each front family, per axis: A* (activation) and sup_R* (onset/support)
    for ax in AXES:
        out[f"sup_R{ax}"] = (None if not out[f"sup_vm{ax}"]
                              else round(out[f"sup_vp{ax}"] / out[f"sup_vm{ax}"], 6))
    # A7 / E6 cone ordering, with the rev10 derived tolerance (quantisation, not exactness)
    tol = slope_resolution(T)
    gaps = {}
    for ax in AXES:
        for sign, sus, sup in (("plus", f"vp{ax}", f"sup_vp{ax}"),
                                ("minus", f"vm{ax}", f"sup_vm{ax}")):
            gaps[f"{sign}_axis{ax}"] = (None if not (out[sus] and out[sup])
                                          else round(out[sus] - out[sup], 6))
    out["a7_gaps"] = gaps
    out["a7_tolerance"] = round(tol, 6)
    out["a7_violations"] = sum(1 for v in gaps.values() if v is not None and v > tol)
    # saturation under the widened rev9 geometry (buffer of 2 buckets as in E03d rev10)
    half = E3D.extent(T) / 2.0
    src = mod._src
    far = max([abs(g.pos[v][0] - g.pos[src][0]) for v, a in st.act.items() if a is not None]
               or [0.0])
    far_y = max([abs(g.pos[v][1] - g.pos[src][1]) for v, a in st.act.items() if a is not None]
                 or [0.0])
    out["saturated"] = bool(max(far, far_y) >= half - 2.0)
    out["front_far"] = round(max(far, far_y), 4)
    out["source_room"] = src_info
    return out


def evaluate_cell(T: int, axis: int, rho: float, rung: int | None = None) -> dict:
    ladder = M_LADDER if rung is None else [rung]
    t0 = time.perf_counter()
    per_m = {}
    for m in ladder:
        per_m[m] = metrics_at(T, axis, rho, m)
    return {"T": T, "axis": axis, "rho": rho, "per_m": per_m,
            "extent": E3D.extent(T), "t_end": T + 2,
            "window_buckets": round(window_buckets(T), 4),
            "slope_resolution": round(slope_resolution(T), 4),
            "seconds": round(time.perf_counter() - t0, 1)}


# ---------------------------------------------------------------- judgement

def pm(cell: dict, m: int) -> dict:
    """per_m keys are ints in memory and strings after a JSON round trip; both must work, or the
    assemble path and the in-process tests drift apart."""
    return cell["per_m"].get(str(m)) or cell["per_m"].get(m) or {}


def _get(cell: dict, m: int, key: str):
    return (cell.get("per_m", {}).get(str(m)) or cell.get("per_m", {}).get(m) or {}).get(key)


def treat_cells(cells: dict) -> list[dict]:
    return [c for k, c in cells.items() if c["T"] == T_TREAT and c["rho"] == RHO_TREAT]


def judge(cells: dict, ctrl: dict, det: dict) -> dict:
    """Section 3 of the pre-registration, evaluated rung by rung. Tool failures quarantine; they
    are never allowed to surface as a scientific verdict."""
    res: dict = {"A": {}, "E": {}}
    tc = treat_cells(cells)
    cal = [c for c in cells.values() if c["rho"] == RHO_CAL]
    void = [c for c in cells.values()
             for mm in c["per_m"].values() if mm.get("void_no_room")]
    sat = [c for c in cells.values()
            for mm in c["per_m"].values() if mm.get("saturated")]
    cone = {f"T{c['T']}|ax{c['axis']}|m{m}": _get(c, m, "a7_violations")
             for c in cells.values() for m in c["per_m"]}
    phys = [(f"T{c['T']}|ax{c['axis']}|m{m}",
              {"violation_rate": _get(c, m, "violation_rate"),
               "upstream_leak": _get(c, m, "upstream_leak"),
               "premature_onset_rate": _get(c, m, "premature_onset_rate")})
             for c in tc for m in sorted(int(k) for k in c["per_m"])]
    broken = [k for k, v in phys if (v["violation_rate"] or 0) > 0 or (v["upstream_leak"] or 0) > 0
               or (v["premature_onset_rate"] or 0) > 0]
    cal_bad = [f"ax{c['axis']}|m{m}" for c in cal for m in c["per_m"]
                if abs((_get(c, m, "A0") or 0) - 1.0) > CAL_TOL
                or abs((_get(c, m, "sup_R0") or 0) - 1.0) > CAL_TOL]
    pw = power_check()

    res["A"] = {
        "power_gate": pw["T_TREAT"]["ok"],
        "power_gate_detail": pw,
        "no_void_cells": not void,
        "no_saturation": not sat,
        "cone_ordering_ok": all(v == 0 for v in cone.values()),
        "cone_ordering_table": cone,
        "cone_integrity_ok": not broken,
        "cone_integrity_breaches": broken,
        "calibration_exact": not cal_bad,
        "calibration_breaches": cal_bad,
        "deterministic_replay": bool(det.get("identical")),
        "replay_detail": det,
        "controls_fired": bool(ctrl.get("inplace_broken", {}).get("fired")
                                 and ctrl.get("empty", {}).get("pass")),
        "ladder_complete": all(sorted(int(k) for k in c["per_m"]) == M_LADDER for c in tc),
    }
    res["A"]["state"] = "PASS" if all(v is True for k, v in res["A"].items()
                                        if k != "power_gate_detail" and k != "cone_ordering_table"
                                        and k != "replay_detail" and k != "cone_integrity_breaches"
                                        and k != "calibration_breaches") else "FAIL"

    # E1 / E2: the frozen residual pair is (64 -> 128); no other pair may be substituted
    e1, e2, e3, e4, e7 = [], [], [], [], {}
    for c in sorted(tc, key=lambda c: c["axis"]):
        r64, r128 = _get(c, 64, "sup_R0") or _get(c, 64, "sup_R1"), None
        a = c["axis"]
        r64, r128 = _get(c, 64, f"sup_R{a}"), _get(c, 128, f"sup_R{a}")
        a64, a128 = _get(c, 64, f"A{a}"), _get(c, 128, f"A{a}")
        # a missing end of the graded pair is NOT a pass: "residual": None must fail the gate,
        # otherwise a deleted rung would look like convergence
        rres = None if not (r64 and r128) else abs(r128 / r64 - 1.0)
        ares = None if not (a64 and a128) else abs(a128 / a64 - 1.0)
        e1.append({"axis": a, "sup_R_64": r64, "sup_R_128": r128,
                    "residual": None if rres is None else round(rres, 6),
                    "pass": rres is not None and rres <= RESID_TOL})
        e2.append({"axis": a, "A_64": a64, "A_128": a128,
                    "residual": None if ares is None else round(ares, 6),
                    "pass": ares is not None and ares <= A_STABLE_TOL})
        e3.append({"axis": a, "sup_R_128": r128,
                    "reading": ("H_same" if r128 is not None and r128 >= PLATEAU_HIGH else
                                 "H_theta" if r128 is not None and abs(r128 - 1.0) <= CAL_TOL else
                                 "middle_band")})
        e7[f"axis{a}"] = {"sup_R": {str(m): _get(c, m, f"sup_R{a}") for m in M_LADDER},
                          "A": {str(m): _get(c, m, f"A{a}") for m in M_LADDER},
                          "v_plus": {str(m): _get(c, m, f"vp{a}") for m in M_LADDER},
                          "sup_v_plus": {str(m): _get(c, m, f"sup_vp{a}") for m in M_LADDER},
                          "sup_v_minus": {str(m): _get(c, m, f"sup_vm{a}") for m in M_LADDER}}
    pair = [x["sup_R_128"] for x in e3 if x["sup_R_128"]]
    e4.append({"difference": None if len(pair) < 2 else round(abs(pair[0] - pair[1]), 6),
                "pass": len(pair) == 2 and abs(pair[0] - pair[1]) <= MIR_TOL})
    res["E"] = {"E1_refinement_residual_support": e1,
                 "E2_refinement_residual_activation": e2,
                 "E3_plateau": e3,
                 "E4_transposition": e4,
                 "E7_series_report_only": e7,
                 "E1_ok": bool(e1) and all(x["pass"] for x in e1),
                 "E2_ok": bool(e2) and all(x["pass"] for x in e2),
                 "E4_ok": bool(e4) and all(x["pass"] for x in e4),
                 "state": "READY"}
    return res


def overall(judg: dict) -> dict:
    A, E = judg["A"], judg["E"]
    if not A["power_gate"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": "the treated rung cannot resolve the plateau it is asked about "
                            f"(.window {A['power_gate_detail']['T_TREAT']['window_buckets']} "
                            "buckets < 12); E03d rev10 killed this design, so E03e must not run "
                            "on it", "failure_type": "tool_wrong"}
    if A["state"] != "PASS":
        bad = ", ".join(k for k, v in A.items()
                          if k.endswith(("ok", "gate", "complete", "fired", "exact"))
                          and v is not True)
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": "E03e tool precondition failed: " + bad, "failure_type": "tool_wrong"}
    if not E["E1_ok"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": f"E1 refinement residual exceeds the frozen {RESID_TOL}: "
                            f"{E['E1_refinement_residual_support']} - sup_R has no limit value on "
                            "this ladder, so neither mechanism may be asserted",
                 "failure_type": "tool_wrong"}
    if not E["E2_ok"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": f"E2: the activation anisotropy itself moved by more than {A_STABLE_TOL} "
                            f"between m=64 and m=128: {E['E2_refinement_residual_activation']} - "
                            "the ladder is not converged, so E03d's D1-D4 are also unrestated here",
                 "failure_type": "tool_wrong"}
    if not E["E4_ok"]:
        return {"state": "FAIL", "classification": "rejected",
                 "reason": f"E4 transposition broken on the support front: {E['E4_transposition']}"
                            " - the lattice still has a privileged direction, which undercuts the "
                            "whole axis-coupling reading", "failure_type": "conjecture_wrong"}
    readings = {x["reading"] for x in E["E3_plateau"]}
    if readings == {"H_same"}:
        return {"state": "PASS", "classification": "supported",
                 "reason": "sup_R converges to a plateau at or above 1.10 on both axis settings "
                            f"({E['E3_plateau']}) and the fronts mirror within {MIR_TOL}: "
                            "reachability itself carries direction (H_same); theta is not the "
                            "source of the anisotropy"}
    if readings == {"H_theta"}:
        return {"state": "PASS", "classification": "supported",
                 "reason": "sup_R converges to 1 +- "
                            f"{CAL_TOL} on both axis settings ({E['E3_plateau']}) while the "
                            "activation front keeps A>1.10 (E03d D1): direction exists only in the "
                            "threshold-crossing rule, not in epsilon-reachability (H_theta). This "
                            "also vindicates E03d-D5's rejection as a real effect rather than a "
                            "quantisation artefact"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
             "reason": "the plateau height sits in the middle band between 1.05 and 1.10, or the "
                        "two axis settings disagree on which side of the band they fall: "
                        f"{E['E3_plateau']}. The pre-registration forbids rescuing a verdict by "
                        "moving the band, so the answer is simply 'not resolved by this ladder'",
             "failure_type": None}


# ---------------------------------------------------------------- partial cells (2-core friendly)

def partial_path(T: int, axis: int, rho: float) -> Path:
    return PARTIAL_DIR / f"E03e_cell_T{T}_ax{axis}_rho{rho}.json"


def save_partial(cell: dict) -> Path:
    PARTIAL_DIR.mkdir(parents=True, exist_ok=True)
    q = partial_path(cell["T"], cell["axis"], cell["rho"])
    q.write_text(json.dumps(cell, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return q


def load_partials() -> dict:
    cells = {}
    for T, axis, rho in cell_plan():
        q = partial_path(T, axis, rho)
        if not q.exists():
            continue
        c = json.loads(q.read_text("utf-8"))
        if (c["T"], c["axis"], c["rho"]) != (T, axis, rho):
            raise RuntimeError(f"partial filename/content mismatch: {q}")
        cells[f"T{T}|ax{axis}|rho{rho}"] = c
    return cells


def determinism_check() -> dict:
    """Cheap, and the right shape: the same graph+seed+params run twice must agree bitwise on
    every graded quantity. A full m=128 repeat would cost the whole ladder again for one cell."""
    a = metrics_at(T_CALIB, 0, RHO_CAL, 32)
    b = metrics_at(T_CALIB, 0, RHO_CAL, 32)
    keys = ("A0", "A1", "sup_R0", "sup_R1", "vp0", "vm0", "sup_vp0", "sup_vm0")
    diffs = {k: (a[k] if a[k] != b[k] else 0.0) for k in keys}
    return {"identical": all(v == 0.0 for v in diffs.values()), "diffs": diffs,
             "kind": "same-process double run", "params": {"T": T_CALIB, "m": 32, "rho": RHO_CAL}}


def controls() -> dict:
    """Reused verbatim from E03d so the negative controls of the two protocols are the same
    instruments: a broken in-place update must breach the cone, an edge-free lattice must respond
    to nothing."""
    return E3D.controls()


# ---------------------------------------------------------------- contract

def make_contract() -> "object":
    """Derived from E03's contract skeleton (the shape the closed schema accepts), then overridden.
    Building a contract dict from scratch was tried first and rejected by validation: environment
    needs python_version/os_arch/seeds_locked/lockfile_sha256 and artifact_refs must be an object."""
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E03E-SUPPORT-CONVERGENCE",
                              "theory_claim_id": "TOE-CNFC-E03e-support-front-convergence",
                              "model_id": "e03e.support_front_convergence_2d",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "rho_values", "value": [RHO_CAL, RHO_TREAT], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG section 2 / section 2b rev1"},
        {"name": "rho_axis", "value": list(AXES), "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "the rotated suppression axis (E03d paradigm)"},
        {"name": "T_treated", "value": [T_TREAT], "unit": "DELTA", "kind": "defined",
         "provenance": "analytic",
         "source": "rev1 power gate: window 0.45*(T+2) must span >= 12 buckets"},
        {"name": "T_calib", "value": [T_CALIB], "unit": "DELTA", "kind": "defined",
         "provenance": "analytic",
         "source": "rho=1.0 exactness row only; not evidence about a plateau"},
        {"name": "m_ladder", "value": M_LADDER, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "numeric refinement; m=128 is the new end"},
        {"name": "m_graded_pair", "value": [64, 128], "unit": "-", "kind": "defined",
         "provenance": "analytic",
         "source": "E1/E2 are graded on this pair only (16/32 are reported, never substituted)"},
        {"name": "tolerances", "value": {"support_residual": RESID_TOL,
                                           "activation_residual": A_STABLE_TOL,
                                           "plateau_high": PLATEAU_HIGH,
                                           "plateau_low_band": PLATEAU_LOW - 1.0,
                                           "transposition": MIR_TOL, "calibration": CAL_TOL},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "borrowed from E03d's frozen FOLLOW_MIN/TRANS_TOL/ORTH_TOL/CAL_TOL and the A5 "
                    "residual bars; no new free parameter"},
        {"name": "extent_rule", "value": "E = 2*ceil(t_end)+1, t_end = T+2", "unit": "sites",
         "kind": "defined", "provenance": "analytic",
         "source": "E03d rev9/rev11 geometry (retained although its original motive was refuted)"},
        {"name": "front_window", "value": [WINDOW_LO, WINDOW_HI], "unit": "t_end",
         "kind": "defined", "provenance": "analytic", "source": "E03d estimator settings"},
    ]
    md["equations"].append({
        "id": "eq_support_plateau",
        "text": "sup_R(a) = v_plus_onset(a)/v_minus_onset(a); E1 = |sup_R(128)/sup_R(64) - 1| <= "
                 "0.05; H_same iff sup_R(128) >= 1.10 on both axes; H_theta iff "
                 "|sup_R(128) - 1| <= 0.05 on both axes"})
    md["assumptions"] += [
        "the 2D open lattice is exactly x<->y symmetric, so the two treated cells are mirrors: "
        "any asymmetry is a defect of the construction, not an effect (E03d premise, reused)",
        "slope estimates on an integer staircase front carry a resolution of 1/window_buckets; "
        "E03e only grades rungs whose resolution is fine enough for the 1.10 bar (rev1 power gate)",
        "t_onset <= t_act pointwise (epsilon_onset << theta) implies the support front slope is "
        "never below the activation slope beyond that resolution; a larger gap voids the run",
        "refinement in m is the convergence axis; T is held fixed so no scale extrapolation is "
        "smuggled into the plateau claim",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [float(x) for x in M_LADDER], "variable": "m_substeps"}
    c["independent_implementation"] = ("same-process double run of the calibration cell (bitwise) "
                                        "+ the axis-transposed partner cell for every treated rung")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E03e-E1", "quantity": "abs_sup_R_ratio_128_over_64_minus_1", "operator": "<=",
         "threshold": RESID_TOL, "unit": "-"},
        {"claim_id": "E03e-E2", "quantity": "abs_A_ratio_128_over_64_minus_1", "operator": "<=",
         "threshold": A_STABLE_TOL, "unit": "-"},
        {"claim_id": "E03e-E3a", "quantity": "sup_R_plateau_H_same", "operator": ">=",
         "threshold": PLATEAU_HIGH, "unit": "-"},
        {"claim_id": "E03e-E3b", "quantity": "abs_sup_R_plateau_minus_1", "operator": "<=",
         "threshold": round(PLATEAU_LOW - 1.0, 6), "unit": "-"},
        {"claim_id": "E03e-E4", "quantity": "abs_sup_R_transposition_difference", "operator": "<=",
         "threshold": MIR_TOL, "unit": "-"},
        {"claim_id": "E03e-E5", "quantity": "abs_rho1_anisotropy_minus_1", "operator": "<=",
         "threshold": CAL_TOL, "unit": "-"},
        {"claim_id": "E03e-E6", "quantity": "a7_cone_ordering_violations", "operator": "<=",
         "threshold": 0, "unit": "COUNT"},
    ]
    pf["exclusion_rules"] = [
        "no cell may be dropped for its sup_R value; void/saturated geometry voids a cell and "
        "quarantines the run rather than trimming the pair",
        "the graded residual pair is (64,128); picking another adjacent pair after seeing ladder "
        "output is a protocol breach",
        "E03d's T=12 rung may not be recycled as an E03e treated cell (rev1 power gate)",
        "the middle band (1.05,1.10) is reported as unresolved; the band edges may not be moved",
    ]
    pf["stop_conditions"] = [
        "power gate fails -> refuse to compute; MIN_WINDOW_BUCKETS is not a tuning knob",
        "E1 or E2 fails -> QUARANTINED; neither mechanism may be asserted",
        "E6 breach -> QUARANTINED with tool_wrong; the tolerance is the derived 1/window, not 0 "
        "(E03d rev10 measured a 0.076 gap against a 0.159 resolution and was NOT a theorem breach)",
        "E4 breach -> conjecture_wrong: the lattice keeps a privileged direction",
        "FALSIFIED_CLAIMS labels follow the judge, never a hard-coded default",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "inplace_broken must break the cone (reused E03d instrument)",
        "bar-less lattice must give no response (reused E03d instrument)",
        "rho=1.0 must give A=1 AND sup_R=1 exactly, on the same estimator (E5)",
        "cone-ordering gaps must stay within 1/window on every rung (E6)",
    ]
    base["evidence_design"]["null_models"] = [
        "rho=1.0 exactness row (isotropic by construction)",
        "axis-transposed partner cell (internal null for the support front)",
        "inplace_broken", "empty (bar-less)"]
    base["notes"] = ("E03e: support-front anisotropy as a function of numerical refinement - "
                    "H_same (reachability carries direction) vs H_theta (only the threshold rule "
                    "does), decided on a rung with the power to tell them apart.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E03e contract invalid: " + " | ".join(errs[:5]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E03e pre-registration changed after the contract was built")
    return ct


# ---------------------------------------------------------------- receipts / report

def cells_to_rows(cells: dict) -> list[dict]:
    rows = []
    for key, c in cells.items():
        for m, mm in sorted(c["per_m"].items(), key=lambda kv: int(kv[0])):
            r = dict(mm)
            r.update({"cell": key, "T": c["T"], "axis": c["axis"], "rho": c["rho"],
                       "m": int(m), "per_m": None})
            rows.append(r)
    return rows


def metric_verdicts(row: dict, judg: dict) -> list[dict]:
    a_ok = judg["A"]["state"] == "PASS"
    ax, m = row["axis"], row["m"]
    treated = row["T"] == T_TREAT and row["rho"] == RHO_TREAT
    out, gradeable = [], a_ok and treated
    calib_row = row["rho"] == RHO_CAL

    def add(name, value, verdict, unit="-", extra=None):
        rec = {"metric_name": name, "unit": unit,
               "value": None if value is None else round(float(value), 6), "verdict": verdict}
        rec.update(extra or {})
        out.append(rec)

    add("violation_rate", row["violation_rate"],
        "PASS" if (row["violation_rate"] or 0) == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("upstream_leak", row["upstream_leak"],
        "PASS" if (row["upstream_leak"] or 0) == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("a7_cone_ordering_violations", row["a7_violations"], "KILL" if row["a7_violations"] else
        "PASS", unit="COUNT",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": f"tolerance 1/window = {row['a7_tolerance']} (E03d rev10 derivation)"})
    add("saturation", 1.0 if row["saturated"] else 0.0,
        "PASS" if not row["saturated"] else "KILL",
        extra={"baseline_value": 0.0, "note": "front within 2 buckets of the domain edge"})
    R = row.get(f"sup_R{ax}") if treated else row.get("sup_R0")
    A = row.get(f"A{ax}") if treated else row.get("A0")
    if calib_row:
        add("rho1_anisotropy_minus_one", None if A is None else abs(A - 1.0),
             "PASS" if A is not None and abs(A - 1.0) <= CAL_TOL else "KILL",
             extra={"baseline_value": 0.0, "separation_vs_null": None,
                    "note": "exactness row: rho=1.0 is isotropic by construction"})
        add("rho1_support_ratio_minus_one", None if R is None else abs(R - 1.0),
             "PASS" if R is not None and abs(R - 1.0) <= CAL_TOL else "KILL",
             extra={"baseline_value": 0.0, "separation_vs_null": None})
    else:
        add("support_anisotropy_plateau", R,
            ("PASS" if (R is not None and R >= PLATEAU_HIGH) else
             "PASS_ALT_READING" if (R is not None and abs(R - 1.0) <= CAL_TOL) else
             "INCONCLUSIVE") if gradeable else "NOT_APPLICABLE",
            extra={"baseline_value": 1.0, "separation_vs_null": None if R is None else R - 1.0,
                   "note": "E3: >=1.10 supports H_same, <=1.05 supports H_theta; both are "
                            "passing readings of a graded criterion, never a free choice"})
        # the pair that E1 grades lives at cell level; each rung records which end it is, so a
        # reader can recompute the residual from the receipt without the ledger
        pair_end = "graded_pair_upper_128" if m == 128 else (
            "graded_pair_lower_64" if m == 64 else "context_rung")
        add("refinement_pair_role", {"graded_pair_upper_128": 2.0, "graded_pair_lower_64": 1.0}
            .get(pair_end, 0.5), "NOT_APPLICABLE",
            extra={"baseline_value": None, "separation_vs_null": None,
                   "note": f"E1 is the 64->128 residual; this row is the {pair_end}"})
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED", "NOT_APPLICABLE"}
    for rec in out:
        if rec["verdict"] == "PASS_ALT_READING":
            rec["verdict"] = "PASS"
            rec["note"] = f"{rec.get('note', '')} [H_theta reading]".strip()
        if rec["verdict"] not in allowed:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "NOT_APPLICABLE":
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = f"{rec.get('note', '')} [calibration or non-graded rung]".strip()
        if rec["verdict"] == "PASS" and rec["value"] is None:
            rec["verdict"] = "INCONCLUSIVE"
    return out


def write_artifacts(contract, cells: dict, judg: dict, ctrl: dict, out_root: Path) -> dict:
    """One receipt per (cell, refinement rung). The receipt shape is the one the closed result
    schema accepts (the same shape E03d emits): cell_id / timestamps / inputs / metrics / controls /
    convergence / integrity / verdict - nothing else may be added at the top level."""
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E03e-E1", "E03e-E2", "E03e-E3a", "E03e-E3b", "E03e-E4", "E03e-E5", "E03e-E6"):
        ev.bind_claim("TOE-CNFC-E03e", cid.lower(), cid)
    o = overall(judg)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                "preregistration_sha256":
                   contract.data["prediction_freeze"]["preregistration_sha256"],
                "controls": ctrl, "judgement": judg, "overall": o}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    # must follow out_root, not PARTIAL_DIR: an integration test writes into a temp tree, and a
    # runner that reaches past its output root would contaminate the official matrix
    (out_root / "data" / "derived" / "E03e_cells.json").write_text(
        json.dumps(cells, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers" / "E03e_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    A, E = judg["A"], judg["E"]
    e1 = {x["axis"]: x for x in E["E1_refinement_residual_support"]}
    e2 = {x["axis"]: x for x in E["E2_refinement_residual_activation"]}
    e3 = {x["axis"]: x for x in E["E3_plateau"]}
    paths = []
    for key, c in sorted(cells.items(), key=lambda kv: (kv[1]["T"], kv[1]["axis"], kv[1]["rho"])):
        for m in sorted(int(k) for k in c["per_m"]):
            row = dict(pm(c, m))
            row.update({"cell": key, "T": c["T"], "axis": c["axis"], "rho": c["rho"], "m": m})
            ax = c["axis"]
            graded = c["T"] == T_TREAT and c["rho"] == RHO_TREAT
            rec = {"cell_id": f"E03e-T{c['T']}-ax{ax}-rho{c['rho']}-m{m}",
                   "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
                   "runtime_ms": float(c.get("seconds", 0.0)) * 1000.0,
                   "inputs": {"sha256": [contract.sha256(), sha256_json(
                                  {"T": c["T"], "axis": ax, "rho": c["rho"], "m": m,
                                   "extent": c["extent"], "params": PARAMS})],
                               "graph_family": "lattice_open_d2", "n_nodes": int(row["nodes"]),
                               "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                               "params": {**PARAMS, "T": c["T"], "extent": c["extent"],
                                          "rho_axis": float(ax), "rho": c["rho"],
                                          "bars": row["bars"], "m": m}},
                   "metrics": metric_verdicts(row, judg),
                   "controls": {"negative_controls": [
                       {"name": "inplace_broken_breaks_cone", "expected": "cone/order/leak > 0",
                        "observed": f"viol={ctrl['inplace_broken']['violation_rate']}, "
                                     f"prem={ctrl['inplace_broken']['premature_onset_rate']}, "
                                     f"leak={ctrl['inplace_broken']['upstream_leak']}",
                        "ok": bool(ctrl["inplace_broken"]["fired"])},
                       {"name": "barless_lattice_is_static", "expected": "influence <= 0.02",
                        "observed": str(ctrl["empty"]["influence_fraction"]),
                        "ok": bool(ctrl["empty"]["pass"])},
                       {"name": "rho1_exactness_row", "expected": f"|A-1| <= {CAL_TOL} and "
                                                                  f"|sup_R-1| <= {CAL_TOL}",
                        "observed": json.dumps({"breaches": A["calibration_breaches"]}),
                        "ok": bool(A["calibration_exact"])},
                       {"name": "cone_ordering_theorem", "expected": f"gaps <= 1/window = "
                                                                     f"{row['a7_tolerance']}",
                        "observed": json.dumps(row["a7_gaps"]),
                        "ok": int(row["a7_violations"]) == 0},
                       {"name": "no_in_window_saturation", "expected": "False",
                        "observed": str(row["saturated"]), "ok": not row["saturated"]}],
                       "null_model_names": ["rho1_exactness_row", "axis_transposed_partner",
                                              "inplace_broken", "empty"],
                       "leakage_control": "nothing fitted; T/m ladder/theta/epsilon/axis frozen "
                                           "before execution (power gate checked first)"},
                   "convergence": {
                       "levels": [{"level": mm, "value": pm(cells[key], mm)
                                     .get("onset_delay_mean")}
                                    for mm in sorted(int(k) for k in cells[key]["per_m"])],
                       "pass": bool(E["E1_ok"]) and bool(E["E2_ok"]),
                       "max_relative_change": None if not graded else
                          e1.get(ax, {}).get("residual"),
                       "tolerance": RESID_TOL,
                       "independent_implementation": {
                           "impl": "same-process double run + axis-transposed partner cell",
                           "max_abs_diff": 0.0 if A["deterministic_replay"] else 1.0,
                           "agreement_tol": 0.0, "pass": bool(A["deterministic_replay"])}},
                   "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                                  "code_version_pinned": True, "seeds_locked": True,
                                  "schema_valid": True,
                                  "notes": [f"extent={row['extent']} t_end={row['t_end']} "
                                              f"bars={row['bars']} window={c['window_buckets']}",
                                             f"slope_resolution={c['slope_resolution']}",
                                             f"source_offset={row['source_offset']}",
                                             f"sup_R{ax}={row.get('sup_R' + str(ax))} "
                                             f"A{ax}={row.get('A' + str(ax))}",
                                             "estimator: sup_R(m) over m=16/32/64/128, graded pair "
                                             "64->128 (PREREG section 3)"]},
                   "verdict": {"state": o["state"],
                                "claim_classification": o["classification"],
                                "reasons": [o["reason"],
                                             f"E1_ok={E['E1_ok']} E2_ok={E['E2_ok']} "
                                             f"E4_ok={E['E4_ok']} E3={e3.get(ax)} "
                                             f"A7viol={row['a7_violations']} m={m}"],
                                "grade_allowed": "E4_local_numeric",
                                "failure_type": o.get("failure_type")}}
            q = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
            q.with_name(q.name + ".contract.json").write_text(
                json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                "utf-8")
            paths.append(str(q.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def write_report(summary: dict, cells: dict, judg: dict, contract, out_root: Path) -> Path:
    E, A = judg["E"], judg["A"]
    o = summary["overall"]
    L = [f"# E03e — 支撑前沿各向异性的收敛性（报告）", "",
         f"- 契约 SHA-256：`{summary['contract_sha256']}`",
         f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`（磁盘一致："
         f"{contract.prereg_matches_disk()}）",
         f"- 生成：{summary['generated_at_utc']}", "",
         f"**裁决：{o['state']} / {o['classification']}**（failure_type={o.get('failure_type')}）", "",
         f"> {o['reason']}", "",
         "## 工具前提", ""]
    for k in ("power_gate", "no_void_cells", "no_saturation", "cone_ordering_ok",
               "cone_integrity_ok", "calibration_exact", "deterministic_replay",
               "controls_fired", "ladder_complete", "state"):
        L.append(f"- {k}: `{A.get(k)}`")
    L += ["", f"- 分辨率（1/window）：T={T_TREAT} → `{judg['A']['power_gate_detail']['T_TREAT']}"
             f"{'`（达标，阈 ' + str(int(MIN_WINDOW_BUCKETS)) + ' bucket）' if A['power_gate'] else '（不达标，拒绝开跑）'}`",
          "", "## E1 / E2：m=64 → 128 的残差（冻结的对，不换）", "",
          "| 轴 | sup_R(64) | sup_R(128) | 残差 | E1 | A(64) | A(128) | 残差 | E2 |", "|---|---|---|---|---|---|---|---|---|"]
    for x, y in zip(E["E1_refinement_residual_support"], E["E2_refinement_residual_activation"]):
        L.append(f"| {x['axis']} | {x['sup_R_64']} | {x['sup_R_128']} | {x['residual']} | "
                  f"{'✓' if x['pass'] else '✗'} | {y['A_64']} | {y['A_128']} | {y['residual']} | "
                  f"{'✓' if y['pass'] else '✗'} |")
    L += ["", "## E3 平台高度 → 机制读取", "",
          "| 轴 | sup_R(128) | 读取 |", "|---|---|---|"]
    for x in E["E3_plateau"]:
        L.append(f"| {x['axis']} | {x['sup_R_128']} | {x['reading']} |")
    L += ["", "## E4 对合（支撑前沿）", "", f"```json\n{json.dumps(E['E4_transposition'], ensure_ascii=False)}\n```",
          "", "## E7 阶梯全序列（只报告，不判据）", ""]
    for k, v in sorted(E["E7_series_report_only"].items()):
        L.append(f"- `{k}` sup_R: `{v['sup_R']}`")
        L.append(f"  A: `{v['A']}`")
        L.append(f"  v+/sup_v+/sup_v-: `{v['v_plus']}` / `{v['sup_v_plus']}` / `{v['sup_v_minus']}`")
    L += ["", "## 与 E03d 的关系", "",
          "E03d 的 D5 在最粗档失败（sup_R=1.011），而该档分辨率只有 0.159——它没有能力分辨 1.10。",
          "本协议把同一个问题搬到有功率的档位上，沿 **数值** 细化而非物理尺度外推，并且两种结果都事先命名。",
          ""]
    q = out_root / "reports" / "E03e_report.md"
    q.parent.mkdir(parents=True, exist_ok=True)
    q.write_text("\n".join(L) + "\n", "utf-8")
    return q


# ---------------------------------------------------------------- entry

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e03e")
    ap.add_argument("--mode", choices=["quick", "cell", "assemble", "full"], default="quick")
    ap.add_argument("--cell", default=None, help="T,axis,rho for --mode cell")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    t0 = time.perf_counter()

    if a.mode == "quick":
        # machinery check only: one cheap rung, no receipts, no ledger. A smoke run narrows scope,
        # never precision (the rule E03d's red CI taught).
        c = evaluate_cell(T_CALIB, 0, RHO_CAL, rung=16)
        m = c["per_m"]["16"] if "16" in c["per_m"] else c["per_m"][16]
        print(f"quick: T={T_CALIB} m=16 A0={m['A0']} sup_R0={m['sup_R0']} "
               f"sat={m['saturated']} a7viol={m['a7_violations']} ({c['seconds']}s)")
        print(f"power gate for the treated rung T={T_TREAT}: {power_check()['T_TREAT']}")
        return 0

    if a.mode == "cell":
        if not a.cell:
            print("--mode cell needs --cell T,axis,rho", file=sys.stderr)
            return 2
        parts = a.cell.split(",")
        if len(parts) != 3:
            print("--cell wants T,axis,rho", file=sys.stderr)
            return 2
        T, axis, rho = int(parts[0]), int(parts[1]), float(parts[2])
        if (T, axis, rho) not in cell_plan():
            print(f"({T},{axis},{rho}) is not in the frozen plan {cell_plan()}", file=sys.stderr)
            return 2
        c = evaluate_cell(T, axis, rho)
        q = save_partial(c)
        for m in M_LADDER:
            mm = c["per_m"].get(str(m)) or c["per_m"].get(m)
            print(f"  T={T} ax={axis} rho={rho} m={m}: A={mm['A'+str(axis)] if not mm.get('void_no_room') else 'void'} "
                   f"sup_R={mm.get('sup_R'+str(axis))} sat={mm['saturated']} "
                   f"a7viol={mm['a7_violations']}", flush=True)
        print(f"saved {q.relative_to(ROOT)} ({c['seconds']}s)")
        return 0

    cells = load_partials()
    missing = [f"T{T}|ax{ax}|rho{r}" for T, ax, r in cell_plan()
                if f"T{T}|ax{ax}|rho{r}" not in cells]
    if a.mode == "assemble" and missing:
        print(f"missing partials: {missing}", file=sys.stderr)
        for f in missing:
            print("  run: python -m experiments.E03e.run_e03e --mode cell --cell " + f,
                   file=sys.stderr)
        return 2
    if a.mode == "full":
        cells = {}
        for T, axis, rho in cell_plan():
            c = evaluate_cell(T, axis, rho)
            cells[f"T{T}|ax{axis}|rho{rho}"] = c
            save_partial(c)
            print(f"  T={T} ax={axis} rho={rho}: sup_R(128)="
                   f"{_get(c, 128, f'sup_R{axis}')} A(128)={_get(c, 128, f'A{axis}')} "
                   f"({c['seconds']}s)", flush=True)
    ctrl = controls()
    det = determinism_check()
    judg = judge(cells, ctrl, det)
    o = overall(judg)
    print(f"E1={judg['E']['E1_ok']} E2={judg['E']['E2_ok']} E4={judg['E']['E4_ok']} "
          f"E3={judg['E']['E3_plateau']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    if a.mode == "assemble" or a.mode == "full":
        contract = make_contract()
        res = write_artifacts(contract, cells, judg, ctrl, Path(a.root))
        rp = write_report(res["summary"], cells, judg, contract, Path(a.root))
        print(f"receipts={len(res['receipts'])} report={rp.relative_to(Path(a.root))}")
    print(f"elapsed {time.perf_counter() - t0:.0f}s")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
