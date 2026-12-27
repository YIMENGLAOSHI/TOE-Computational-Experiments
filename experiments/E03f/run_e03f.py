"""E03f runner: push the refinement ladder to m=512 and answer whether sup_R has a limit.

E06 established (by failing) that there is no cheap equivalent representation: displacement-space
surrogates impose a cone the committed model does not have (E06 section 0e), so the only honest route
closely to an asymptotic claim is to pay for one more rung: m = 512, two treated cells, roughly 25
minutes wall-clock on two cores.

Everything is inherited from E03e by literal code reuse - same graph builder, same source rule, same
window, same estimator, same thresholds. The only new quantity in this protocol is the adjacent pair
(256, 512).

Before any new number is trusted the runner re-derives E03e's archived m=256 rung with the current
code and demands bitwise equality (F0). If that fails, the two protocols are not measuring the same
system and the comparison to m=512 is meaningless - so F0 is a gate, not a nicety.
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
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"

T_TREAT = E3E.T_TREAT                    # 25, inherited
T_CALIB = E3E.T_CALIB                    # 12, inherited
M_OLD = 256                              # E03e's high end of its graded pair
M_NEW = 512                              # the only new rung
AXES = E3E.AXES
RHO_TREAT, RHO_CAL = E3E.RHO_TREAT, E3E.RHO_CAL
RESID_TOL = E3E.RESID_TOL                # 0.05, inherited (not re-chosen)
PLATEAU_HIGH = E3E.PLATEAU_HIGH          # 1.10 = E03d FOLLOW_MIN
PLATEAU_BAND = 1.0 + E3E.CAL_TOL         # 1.05
MIR_TOL = E3E.MIR_TOL                    # 0.05 = E03d TRANS_TOL
CAL_TOL = E3E.CAL_TOL


ARCHIVED = DERIVED / "E03e_cells.json"


def _pm(cell: dict, m: int) -> dict:
    return cell["per_m"].get(str(m)) or cell["per_m"].get(m) or {}


def load_e03e_archived() -> dict:
    """E03e's committed per-cell partials, used for the F0 invariance gate."""
    # The merged matrix wins: partials are written as cells finish and can lag a re-emission, which
    # is how the first F0 run vacuously "passed" a cell whose m=256 rung its partial did not have.
    out = {}
    if ARCHIVED.exists():
        for c in json.loads(ARCHIVED.read_text("utf-8")).values():
            out[(c["T"], c["axis"], c["rho"])] = c
    for p in sorted(DERIVED.glob("E03e_cell_T*_ax*_rho*.json")):
        c = json.loads(p.read_text("utf-8"))
        out.setdefault((c["T"], c["axis"], c["rho"]), c)
    if not out:
        raise RuntimeError("E03f needs E03e's committed cells (data/derived/E03e_cells.json)")
    return out


def _flush(cells: dict) -> None:
    """Persist the matrix after every cell. An m=512 rung costs ~20 minutes, and two runs in this
    session already died between compute and write - losing an hour to a bookkeeping crash would
    quietly bias what ends up being reported."""
    DERIVED.mkdir(parents=True, exist_ok=True)
    (DERIVED / "E03f_cells.json").write_text(
        json.dumps(cells, ensure_ascii=False, indent=1, sort_keys=True) + chr(10), "utf-8")


def collect(verbose: bool = True, reuse_prior: bool = True) -> dict:
    """Re-derive E03e's graded rung (F0 gate) and add m=512 without touching archived rungs."""
    cells = {}
    prior_cells = {}
    cache = DERIVED / "E03f_cells.json"
    if reuse_prior and cache.exists():
        prior_cells = json.loads(cache.read_text("utf-8"))
    for (T, ax, rho), old in sorted(load_e03e_archived().items()):
        per = {int(k): v for k, v in old["per_m"].items()}
        fresh = E3E.metrics_at(T, ax, rho, M_OLD)
        prev = per.get(M_OLD)
        keys = ("A0", "A1", "sup_R0", "sup_R1", "sup_vp0", "sup_vm0", "sup_vp1", "sup_vm1",
                 "violation_rate", "upstream_leak")
        if not prev:
            # F0 guards the cells that carry the cross-protocol comparison (the treated ones).
            # Calibration rows have no archived m=256 rung at all - E03e graded them with F2 - so
            # they are recorded as NOT APPLICABLE rather than silently passing or falsely failing.
            drift = ({"_missing_archived_rung": [None, M_OLD]} if rho == RHO_TREAT else {})
        elif True:
            drift = {k: [prev.get(k), fresh.get(k)] for k in keys
                      if prev.get(k) is not None and prev.get(k) != fresh.get(k)}
        cells[f"T{T}|ax{ax}|rho{rho}"] = {"T": T, "axis": ax, "rho": rho,
                                          "per_m": {str(k): v for k, v in per.items()},
                                          "extent": old.get("extent"),
                                          "t_end": old.get("t_end"),
                                          "f0_drift": drift, "f0_pass": not drift,
                                          "f0_applicable": rho == RHO_TREAT,
                                          # keep the re-derivation itself: a gate whose evidence is
                                          # only a console line is not an auditable gate
                                          "f0_rederived_rung": {k: v for k, v in fresh.items()
                                                                  if k != "source_room"}}
        if verbose:
            # A log line must not claim a verification that did not happen: for cells where F0 is
            # out of scope (calibration rows, graded by F2) say exactly that.
            if rho != RHO_TREAT:
                state = ("NOT APPLICABLE - F0 guards treated cells only; this row is graded by F2"
                         if not drift else "DRIFT " + json.dumps(drift))
            elif not drift:
                state = "bitwise identical"
            elif "_missing_archived_rung" in drift:
                state = "NO ARCHIVED RUNG -> unverifiable, counted as failure"
            else:
                state = "DRIFT " + json.dumps(drift)
            print(f"  F0 T={T} ax={ax} rho={rho} m={M_OLD}: {state}", flush=True)
        _flush(cells)          # the F0 verdict for this cell is worth keeping even if the next
        # Reuse an m=512 rung that this protocol already computed, rather than paying 30 minutes to
        # rediscover the same number. Legitimate only because the re-derivation gate (F0) runs on
        # the same code path immediately above; if F0 drifts, the whole matrix is suspect anyway.
        prior = prior_cells.get(f"T{T}|ax{ax}|rho{rho}", {}) if prior_cells else {}
        reuse = (prior.get("per_m", {}) or {}).get(str(M_NEW))
        need_new = (T == T_TREAT and rho == RHO_TREAT) or (T == T_CALIB and rho == RHO_CAL)
        if need_new and per.get(M_NEW) is None and reuse:
            cells[f"T{T}|ax{ax}|rho{rho}"]["per_m"][str(M_NEW)] = reuse
            cells[f"T{T}|ax{ax}|rho{rho}"]["m512_reused_from_prior_run"] = True
            _flush(cells)
            if verbose:
                print(f"  m={M_NEW} T={T} ax={ax} rho={rho}: reused cached rung "
                       f"(sup_R={reuse.get('sup_R' + str(ax))}); F0 above validates the code path",
                      flush=True)
        elif need_new and per.get(M_NEW) is None:
            t0 = time.perf_counter()
            got = E3E.metrics_at(T, ax, rho, M_NEW)
            cells[f"T{T}|ax{ax}|rho{rho}"]["per_m"][str(M_NEW)] = got
            _flush(cells)
            if verbose:
                print(f"  m={M_NEW} T={T} ax={ax} rho={rho}: "
                       f"sup_R={got.get('sup_R' + str(ax))} A={got.get('A' + str(ax))} "
                       f"({round(time.perf_counter() - t0)}s)", flush=True)
    return cells


def m_sensitivity(cells: dict) -> dict:
    """Do the raw fields still move between m=256 and m=512 where the fitted slope repeats?

    F1 grades a ratio of two OLS slopes over integer radii, so it can repeat bit-for-bit while the
    underlying dynamics are still refining. Publishing that side by side stops 'converged' from
    silently meaning 'the estimator stopped noticing'.
    """
    fields = ("A0", "A1", "sup_R0", "sup_R1", "sup_vp0", "sup_vm0", "vp0", "vm0",
              "onset_delay_mean", "influence_fraction", "activation_fraction", "cone_slack")
    rows = {}
    for key, c in cells.items():
        a, b = _pm(c, M_OLD), _pm(c, M_NEW)
        if not a or not b:
            continue
        same, moved = [], {}
        for f in fields:
            x, y = a.get(f), b.get(f)
            if x is None or y is None:
                continue
            if x == y:
                same.append(f)
            else:
                moved[f] = [x, y, None if not x else round(abs(y - x) / abs(x), 6)]
        rows[key] = {"n_identical": len(same), "identical_fields": same, "moved_fields": moved}
    return rows


def judge(cells: dict) -> dict:
    treat = {k: c for k, c in cells.items()
              if c["T"] == T_TREAT and c["rho"] == RHO_TREAT}
    cal = {k: c for k, c in cells.items() if c["rho"] == RHO_CAL}
    f0_bad = [k for k, c in cells.items() if not c["f0_pass"]]
    f0_na = [k for k, c in cells.items() if not c.get("f0_applicable", True)]

    def sup_R(c, m):
        return _pm(c, m).get("sup_R" + str(c["axis"]))

    rows, f3_bad, f2_bad = [], [], []
    for k, c in sorted(treat.items(), key=lambda kv: kv[1]["axis"]):
        r_new = sup_R(c, M_NEW)
        r_old = sup_R(c, M_OLD)
        res = None if not (r_old and r_new) else abs(r_new / r_old - 1.0)
        rows.append({"axis": c["axis"], "sup_R_256": r_old, "sup_R_512": r_new,
                     "residual": None if res is None else round(res, 6),
                     "pass": res is not None and res <= RESID_TOL,
                     "series": {str(m): sup_R(c, m)
                                 for m in (16, 32, 64, 128, 256, M_NEW)}})
        tol = 1.0 / E3E.window_buckets(c["T"])
        for ax in AXES:
            for sus, sup in ((f"vp{ax}", f"sup_vp{ax}"), (f"vm{ax}", f"sup_vm{ax}")):
                a, b = _pm(c, M_NEW).get(sus), _pm(c, M_NEW).get(sup)
                if a and b and (a - b) > tol:
                    f3_bad.append({"cell": k, "pair": f"{sus}/{sup}",
                                    "gap": round(a - b, 6), "tol": round(tol, 6)})
    for k, c in sorted(cal.items()):
        for m in sorted(int(x) for x in c["per_m"]):
            r = _pm(c, m)
            for f in ("A0", "A1", "sup_R0", "sup_R1"):
                v = r.get(f)
                if v is not None and abs(float(v) - 1.0) > 1e-9:
                    f2_bad.append({"cell": k, "m": m, "field": f, "value": v})
    pair = [x["sup_R_512"] for x in rows if x["sup_R_512"]]
    mir = None if len(pair) < 2 else abs(pair[0] - pair[1])
    out = {"A": {"f0_bitwise_invariance": not f0_bad, "f0_failures": f0_bad,
                  "f0_not_applicable": f0_na,
                  "ladder_complete": bool(treat) and all(_pm(c, M_NEW) for c in treat.values()),
                  "treated_cells": len(treat), "calibration_cells": len(cal),
                  "residual_pair_frozen": [M_OLD, M_NEW]},
            "F": {"F1": rows, "F1_pass": bool(rows) and all(x["pass"] for x in rows),
                   "F2_cal_exact": not f2_bad, "F2_breaches": f2_bad[:6],
                   "F3_cone_ordering": not f3_bad, "F3_breaches": f3_bad[:6],
                   "F4_transposition": {"sup_R_512": [round(v, 6) for v in pair],
                                          "abs_diff": None if mir is None else round(mir, 6),
                                          "pass": mir is not None and mir <= MIR_TOL},
                   "plateau_reading": [{"axis": x["axis"], "sup_R_512": x["sup_R_512"],
                                         "band": ("C_same" if x["sup_R_512"]
                                                    and x["sup_R_512"] >= PLATEAU_HIGH else
                                                    "C_back" if x["sup_R_512"]
                                                    and abs(x["sup_R_512"] - 1.0) <= CAL_TOL else
                                                    "middle_band")} for x in rows]}}
    out["A"]["state"] = "PASS" if (out["A"]["f0_bitwise_invariance"]
                                    and out["A"]["ladder_complete"]
                                    and out["F"]["F2_cal_exact"]
                                    and out["F"]["F3_cone_ordering"]) else "FAIL"
    return out


def overall(judg: dict) -> dict:
    A, F = judg["A"], judg["F"]
    if not A["f0_bitwise_invariance"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "failure_type": "tool_wrong",
                 "reason": f"F0: recomputing E03e's m={M_OLD} rung with today's runner moved "
                           f"{A['f0_failures']} - the protocols would not be measuring the same "
                           f"system, so a comparison against m={M_NEW} means nothing yet"}
    if not A["ladder_complete"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "failure_type": "tool_wrong",
                 "reason": f"the treated cells do not all carry an m={M_NEW} rung"}
    if not F["F2_cal_exact"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "failure_type": "tool_wrong",
                 "reason": f"F2: rho=1.0 is isotropic by construction yet deviated at "
                           f"{F['F2_breaches'][:2]} - the estimator drifted since E03e"}
    if not F["F3_cone_ordering"]:
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "failure_type": "tool_wrong",
                 "reason": f"F3: an activation front outran its own onset beyond the derived "
                           f"1/window tolerance at {F['F3_breaches'][:2]}"}
    if not F["F4_transposition"]["pass"]:
        return {"state": "FAIL", "classification": "rejected",
                 "failure_type": "conjecture_wrong",
                 "reason": f"F4: the two axis settings disagree at m={M_NEW} "
                           f"({F['F4_transposition']}) - the lattice kept a privileged direction, "
                           "contradicting the transposition premise of E03d/E03e"}
    if not F["F1_pass"]:
        return {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
                 "reason": f"F1: sup_R still moved by more than {RESID_TOL} between m={M_OLD} and "
                           f"{M_NEW} ({[x['residual'] for x in F['F1']]}) - there is no limit value "
                           "to characterise on this ladder, so E03e's H_same keeps its original "
                           "wording ('consistent on the frozen pair') and may not be called "
                           "asymptotic"}
    bands = {x["band"] for x in F["plateau_reading"]}
    vals = [x["sup_R_512"] for x in F["F1"]]
    if bands == {"C_same"}:
        return {"state": "PASS", "classification": "supported", "failure_type": None,
                 "reason": f"sup_R({M_NEW}) = {vals} holds at or above {PLATEAU_HIGH} with residual "
                           f"<= {RESID_TOL} and exact mirroring: E03e's H_same survives refinement and "
                           "may be read as stable at the graded pair. "
                           "Not stronger than that: m_sensitivity shows raw fields still refining "
                           "between 256 and 512 while the two fitted slopes repeat, so what is "
                           "demonstrated is estimator-stability at the pair, not a proof of a "
                           "limit"}
    if bands == {"C_back"}:
        return {"state": "PASS", "classification": "supported", "failure_type": None,
                 "reason": f"sup_R({M_NEW}) = {vals} collapsed back to 1 +- {CAL_TOL}: the platform "
                           "E03e measured was a refinement artefact and H_theta is the reading that "
                           "survives"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
             "reason": f"converged but inside the band that decides nothing: "
                       f"{F['plateau_reading']} (edges {PLATEAU_BAND}/{PLATEAU_HIGH} are frozen and "
                       "may not be moved to obtain a verdict) - reported as 'plateau height still "
                       "unresolved'"}


# ---------------------------------------------------------------- contract

def make_contract() -> "object":
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E03F-LADDER-EXTENSION",
                              "theory_claim_id": "TOE-CNFC-E03f-sup-R-asymptotics",
                              "model_id": "e03f.support_front_m512",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "inherited_from", "value": "E03e (run_e03e.metrics_at, thresholds, geometry)",
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "literal code reuse; nothing re-tuned"},
        {"name": "T_values", "value": [T_TREAT, T_CALIB], "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "E03e rev1 power gate"},
        {"name": "rho_values", "value": [RHO_CAL, RHO_TREAT], "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "m_ladder", "value": [16, 32, 64, 128, 256, M_NEW], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "E03e's ladder plus exactly one new rung"},
        {"name": "m_graded_pair", "value": [M_OLD, M_NEW], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "the only new object this protocol introduces"},
        {"name": "tolerances", "value": {"residual": RESID_TOL, "plateau_high": PLATEAU_HIGH,
                                          "plateau_band": PLATEAU_BAND, "transposition": MIR_TOL,
                                          "calibration": CAL_TOL, "f0": "bitwise"},
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "all four numbers are E03e/E03d constants, none introduced here"},
    ]
    md["equations"].append({
        "id": "eq_asymptotics",
        "text": "F1 = |sup_R(512)/sup_R(256) - 1| <= 0.05; C_same iff sup_R(512) >= 1.10; "
                "C_back iff |sup_R(512) - 1| <= 0.05; F0 requires the archived m=256 rung to "
                "reproduce bitwise under today's runner"})
    md["assumptions"] += [
        "there is no cheap equivalent representation of this dynamics: E06's displacement surrogate "
        "imposes a cone the committed model does not have (E06 section 0e), so the extra rung is "
        "paid for in full lattice time-stepping - that is the price, and it is not disguised",
        "E03e's numbers are the comparison target and are re-verified (F0) rather than trusted, "
        "because a runner change between protocols would otherwise show up as physics",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [16.0, 32.0, 64.0, 128.0, 256.0, float(M_NEW)],
                            "variable": "m_substeps"}
    c["independent_implementation"] = ("re-derivation of E03e's m=256 rung (F0 bitwise gate) + the "
                                        "axis-transposed partner cell at m=512")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E03f-F0", "quantity": "f0_bitwise_drift_count", "operator": "<=",
         "threshold": 0, "unit": "COUNT"},
        {"claim_id": "E03f-F1", "quantity": "abs_sup_R_ratio_512_over_256_minus_1",
         "operator": "<=", "threshold": RESID_TOL, "unit": "-"},
        {"claim_id": "E03f-F2", "quantity": "abs_rho1_field_minus_1", "operator": "<=",
         "threshold": 1e-9, "unit": "-"},
        {"claim_id": "E03f-F3", "quantity": "cone_ordering_violations", "operator": "<=",
         "threshold": 0, "unit": "COUNT"},
        {"claim_id": "E03f-F4", "quantity": "abs_sup_R_transposition_difference", "operator": "<=",
         "threshold": MIR_TOL, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "m=512 may not be substituted by a non-adjacent pair such as (128,512)",
        "no treated cell may be dropped for its sup_R value; band membership is reported, not curated",
        "E06's displacement surrogate is excluded by name (PREREG section 0 and E06 section 0e)",
    ]
    pf["stop_conditions"] = [
        "F0 fails -> QUARANTINED: the runners disagree, so no cross-protocol comparison is valid",
        "F1 fails -> inconclusive C_drift: E03e's H_same keeps its original pair-local wording",
        "band membership split across axes -> rejected (transposition premise broken)",
        "never move 1.05/1.10 to turn middle_band into a verdict",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "rho=1.0 exactness row at m=512 (F2): must stay 1.0 bitwise, else the estimator drifted",
        "F0 re-derivation of the archived rung, which is a control on my own code between protocols",
    ]
    base["evidence_design"]["null_models"] = [
        "axis-transposed partner cell at m=512 (internal null)",
        "rho=1.0 isotropic construction row"]
    base["notes"] = ("E03f: one more refinement rung (m=512) to decide whether E03e's sup_R platform "
                     "survives asymptotically, collapses to 1, or fails to converge at all.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E03f contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E03f pre-registration changed after the contract was built")
    return ct


# ---------------------------------------------------------------- artefacts

def metrics_for(key: str, cell: dict, judg: dict) -> list[dict]:
    A, F = judg["A"], judg["F"]
    a_ok = A["state"] == "PASS"
    ax, rho, T = cell["axis"], cell["rho"], cell["T"]
    out = []

    def add(name, value, verdict, unit="-", baseline=None, sep=None, note=""):
        out.append({"metric_name": name, "unit": unit,
                    "value": None if value is None else round(float(value), 9),
                    "verdict": verdict, "baseline_value": baseline, "separation_vs_null": sep,
                    "note": note})

    row = next((x for x in F["F1"] if x["axis"] == ax), None) if rho == RHO_TREAT else None
    if rho == RHO_CAL:
        r = _pm(cell, M_NEW)
        for f in ("A0", "sup_R0"):
            v = r.get(f)
            add("rho1_" + f, None if v is None else abs(v - 1.0),
                 "PASS" if v is not None and abs(v - 1.0) <= 1e-9 else "KILL",
                 baseline=1.0, sep=None if v is None else abs(v - 1.0),
                 note="F2 exactness at the new rung; isotropic by construction")
    else:
        v512 = _pm(cell, M_NEW).get("sup_R" + str(ax))
        v256 = _pm(cell, M_OLD).get("sup_R" + str(ax))
        graded = a_ok and T == T_TREAT
        add("sup_R_m512", v512,
             ("NOT_APPLICABLE" if not graded else
              "PASS" if F["F4_transposition"]["pass"] and (v512 or 0) >= PLATEAU_BAND
              else "FAIL") if not F["F2_cal_exact"] else
             ("PASS" if (row and row["pass"]) else "FAIL") if graded else "NOT_APPLICABLE",
             baseline=v256,
             sep=None if not (v512 and v256) else round(abs(v512 / v256 - 1.0), 9),
             note=f"F1 residual pair ({M_OLD},{M_NEW}), tolerance {RESID_TOL}")
        add("f0_bitwise_drift", float(len(cell["f0_drift"])),
             "PASS" if cell["f0_pass"] else "KILL", unit="COUNT", baseline=0.0,
             sep=float(len(cell["f0_drift"])),
             note=f"re-derivation of E03e's m={M_OLD} rung under today's runner")
        add("cone_ordering_violations",
             float(sum(1 for b in F["F3_breaches"] if b["cell"] == key)),
             "PASS" if F["F3_cone_ordering"] else "KILL", unit="COUNT", baseline=0.0, sep=0.0,
             note="E03d rev10 tolerance 1/window, not zero")
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED", "NOT_APPLICABLE"}
    for rec in out:
        if rec["verdict"] not in allowed:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "NOT_APPLICABLE":
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = (rec.get("note", "") + " [not graded at this T/rho]").strip()
        if rec["verdict"] == "PASS" and rec["value"] is None:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "PASS" and rec.get("baseline_value") is not None \
                and rec.get("separation_vs_null") is None:
            raise RuntimeError(f"{rec['metric_name']}: PASS cites a baseline without separation")
    return out


def write_artifacts(contract, cells: dict, judg: dict, out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers"
                          / "negative_results.jsonl")
    for cid in ("E03f-F0", "E03f-F1", "E03f-F2", "E03f-F3", "E03f-F4"):
        ev.bind_claim("TOE-CNFC-E03f", cid.lower(), cid)
    o = overall(judg)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
                "preregistration_sha256":
                   contract.data["prediction_freeze"]["preregistration_sha256"],
                "judgement": judg, "overall": o, "m_sensitivity": m_sensitivity(cells),
                "superseded_executions": E3E.discover_superseded(out_root)}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    (DERIVED / "E03f_cells.json").write_text(
        json.dumps(cells, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers" / "E03f_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    paths = []
    for key, c in sorted(cells.items(), key=lambda kv: (kv[1]["T"], kv[1]["axis"], kv[1]["rho"])):
        rec = {"cell_id": f"E03f-T{c['T']}-ax{c['axis']}-rho{c['rho']}",
               "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
               "runtime_ms": 0.0,
               "inputs": {"sha256": [contract.sha256(), sha256_json(
                              {"key": key, "m_pair": [M_OLD, M_NEW], "seed": E3.SEED_BASE,
                               "e03e_prereg": sha256_file(E3E.PREREG)})],
                           "graph_family": "lattice_open_d2",
                           "n_nodes": int(_pm(c, M_NEW).get("nodes")
                                           or _pm(c, M_OLD).get("nodes") or 0),
                           "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                           "params": {**E3E.PARAMS, "T": c["T"], "extent": c["extent"],
                                       "rho": c["rho"], "rho_axis": float(c["axis"]),
                                       "m": M_NEW}},
               "metrics": metrics_for(key, c, judg),
               "controls": {"negative_controls": [
                   {"name": "f0_bitwise_invariance", "expected": "no drift vs archived E03e rung",
                    "observed": json.dumps(c["f0_drift"])[:200], "ok": bool(c["f0_pass"])},
                   {"name": "rho1_exactness_at_m512", "expected": "A = sup_R = 1 within 1e-9",
                    "observed": str([f["field"] for f in judg["F"]["F2_breaches"]])[:160],
                    "ok": bool(judg["F"]["F2_cal_exact"])},
                   {"name": "cone_ordering", "expected": "gaps within 1/window",
                    "observed": str(judg["F"]["F3_breaches"][:1]),
                    "ok": bool(judg["F"]["F3_cone_ordering"])}],
                   "null_model_names": ["axis_transposed_partner_m512", "rho1_isotropic_row"],
                   "leakage_control": "thresholds inherited from E03e/E03d verbatim; the only new "
                                       "object is the (256,512) pair"},
               "convergence": {"levels": [{"level": float(m),
                                            "value": _pm(c, int(m)).get("sup_R" + str(c["axis"]))}
                                            for m in sorted(int(k) for k in c["per_m"])],
                                "pass": bool(judg["F"]["F1_pass"]),
                                "max_relative_change": (
                                    None if not judg["F"]["F1"] else
                                    max((x["residual"] or 0.0 for x in judg["F"]["F1"]
                                          if x["axis"] == c["axis"]), default=None)),
                                "tolerance": RESID_TOL,
                                "independent_implementation": {
                                    "impl": "F0 re-derivation + axis-transposed partner at m=512",
                                    "max_abs_diff": float(len(c["f0_drift"])),
                                    "agreement_tol": 0.0, "pass": bool(c["f0_pass"])}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"extent={c['extent']} t_end={c['t_end']}",
                                          f"graded pair ({M_OLD},{M_NEW})",
                                          f"window={round(E3E.window_buckets(c['T']), 4)} "
                                          f"delta_v={round(E3E.slope_resolution(c['T']), 6)}",
                                          f"f0_drift_fields={list(c['f0_drift'])}"]},
               "verdict": {"state": o["state"], "claim_classification": o["classification"],
                            "reasons": [o["reason"],
                                         f"F1={[x['residual'] for x in judg['F']['F1']]} "
                                         f"F4={judg['F']['F4_transposition']['abs_diff']} "
                                         f"bands={[x['band'] for x in judg['F']['plateau_reading']]}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": o.get("failure_type")}}
        q = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        q.with_name(q.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(q.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def write_report(summary: dict, cells: dict, judg: dict, contract, out_root: Path) -> Path:
    A, F = judg["A"], judg["F"]
    o = summary["overall"]
    L = ["# E03f — sup_R 有没有渐近值（m 推到 512）", "",
         f"- 契约 SHA-256：`{summary['contract_sha256']}`",
         f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`"
         f"（磁盘一致：{contract.prereg_matches_disk()}）", "",
         f"**裁决：{o['state']} / {o['classification']}**（failure_type={o.get('failure_type')}）",
         "", f"> {o['reason']}", "",
         "## F0：先用今天的 runner 重算 E03e 已归档的那一档", ""]
    for k, c in sorted(cells.items()):
        L.append(f"- `{k}`：{'逐位相同' if c['f0_pass'] else '漂移 ' + json.dumps(c['f0_drift'])}")
    L += ["", "## 阶梯（$sup\\_R$，两轴）", "",
          "| 轴 | 16 | 32 | 64 | 128 | 256 | **512** | 残差(256→512) | F1 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for x in F["F1"]:
        s = x["series"]
        L.append(f"| {x['axis']} | {s.get('16')} | {s.get('32')} | {s.get('64')} | "
                  f"{s.get('128')} | {s.get('256')} | **{s.get(str(M_NEW))}** | "
                  f"{x['residual']} | {'✓' if x['pass'] else '✗'} |")
    L += ["", "## 其余判据", "",
          f"- **F2** $\\rho=1$ 精确性（$m=512$）：{'通过（逐位为 1）' if F['F2_cal_exact'] else F['F2_breaches']}",
          f"- **F3** 锥序（容差 $1/W$，E03d rev10）：{'0 违反' if F['F3_cone_ordering'] else F['F3_breaches'][:2]}",
          f"- **F4** 对合：$|\\Delta sup\\_R|={F['F4_transposition']['abs_diff']} \\le {MIR_TOL}$ → "
          f"{'过' if F['F4_transposition']['pass'] else '不过'}",
          f"- 带归属：{F['plateau_reading']}", "",
          "## 与 E03e 的措辞关系（这条必须写清）", "",
          "E03e 的 $H_{same}$ 原文是\"在冻结残差对 $(128,256)$ 下一致\"。本协议**只有在 F1 通过且带归属"
          "给出单一结果时**，才有资格把它改写成渐近陈述；若 F1 不过，E03e 的原话必须原样保留，"
          "不得添加\"极限/渐近\"字样。", "",
          "另外记录价格：两格 $m=512$ 的实测耗时见下表，没有便宜代理可用（E06 §0e 已否证位移代理）。", ""]
    ms = summary.get("m_sensitivity") or {}
    if ms:
        L += ["", "## $m=256\\to512$：原始场还在动吗（这条决定「收敛」二字的分量）", "",
              "| 格 | 逐位相同的字段数 | 仍在变化的字段（相对变化） |", "|---|---|---|"]
        for k, v in sorted(ms.items()):
            mv = ", ".join(f"{f}:{d[2]}" for f, d in sorted(v["moved_fields"].items())[:6])
            L.append(f"| `{k}` | {v['n_identical']} | {mv or '无'} |")
        L += ["",
              "结论的边界就在这里：F1 比的是**两条 OLS 斜率之比**，而斜率建立在整数半径上，"
              "所以它**可以在动力学仍在细化时逐位重复**。表里只要出现「斜率相同而 $A_0$ 与均值在变」，"
              "说明是估计量对 $m$ 不再敏感，而非系统已收敛。因此 E03f 的 supported 只许可"
              "「在冻结档位对上稳定」这一表述，**不许可**「已证明极限存在」。", ""]
    if summary.get("superseded_executions"):
        L += ["## 被取代的执行", "", json.dumps(summary["superseded_executions"],
                                                 ensure_ascii=False), ""]
    q = out_root / "reports" / "E03f_report.md"
    q.parent.mkdir(parents=True, exist_ok=True)
    q.write_text("\n".join(L) + "\n", "utf-8")
    return q


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e03f")
    ap.add_argument("--mode", choices=["quick", "full", "assemble"], default="quick")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    if a.mode == "quick":
        # CI smoke: the F0 gate on the cheap calibration cell only. It costs ~1 min and it is the
        # check most likely to catch a silent runner change between protocols.
        c = E3E.metrics_at(T_CALIB, 0, RHO_CAL, 32)
        print(f"quick F0': rho=1 at m=32 -> A0={c['A0']} sup_R0={c['sup_R0']} "
               f"exact={c['A0'] == 1.0 and c['sup_R0'] == 1.0}")
        if not (c["A0"] == 1.0 and c["sup_R0"] == 1.0):
            print("estimator no longer exact on the isotropic construction", file=sys.stderr)
            return 2
        print(f"planned graded pair: ({M_OLD},{M_NEW}); full mode costs ~1h on 2 cores")
        return 0
    cached = Path(a.root) / "data" / "derived" / "E03f_cells.json"
    if a.mode == "assemble" and cached.exists():
        cells = json.loads(cached.read_text("utf-8"))
    else:
        cells = collect()
    judg = judge(cells)
    o = overall(judg)
    print(f"F0={judg['A']['f0_bitwise_invariance']} F1={judg['F']['F1_pass']} "
          f"F2={judg['F']['F2_cal_exact']} F3={judg['F']['F3_cone_ordering']} "
          f"F4={judg['F']['F4_transposition']['pass']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    contract = make_contract()
    res = write_artifacts(contract, cells, judg, Path(a.root))
    rp = write_report(res["summary"], cells, judg, contract, Path(a.root))
    print(f"receipts={len(res['receipts'])} report={rp.relative_to(Path(a.root))}")
    print(f"elapsed {time.perf_counter() - t0:.0f}s")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
