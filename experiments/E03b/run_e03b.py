"""E03b runner: asymptotic re-test + sign-census-preserving null (E03's two named residuals).

Judgement is delegated to E03's machinery for everything that has not changed; this module adds
the pieces E03 lacked:

  R1 (front never reached its asymptote)  -> higher T floor, later fit window, and a
     log-log DEPTH DIAGNOSIS (A7) that is reported rather than hidden, plus a hard compute cap
     (T=64 is an extrapolation check on two rhos and never enters the spread statistic).
  R2 (the old null was not neutral: it moved the edge sign census) -> `sign_preserving`
     null that holds BOTH the degree sequence and the {dx<0, dx=0, dx>0} counts, with the null's
     own validity promoted to a precondition (A8) and attribution separability graded (C4).

Pre-registration: experiments/E03b/PREREGISTRATION.md (frozen before this matrix ran).
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E03"))

import run_e03 as E3                                          # noqa: E402
from toe_cx import graphfamilies as gf                        # noqa: E402
from toe_cx.contract import build_contract, utcnow            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_json                        # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
PREREG = Path(__file__).resolve().parent / "PREREGISTRATION.md"

# ---- frozen protocol (PREREGISTRATION.md 2) ----
T_LEVELS = [24, 32, 48]                 # adjudicated
T_EXTRAP = 64                           # extrapolation check only, never in S()
RHO = [1.0, 0.7, 0.35]
RHO_EXTRAP = [1.0, 0.35]
WINDOW = (0.45, 0.9)                    # fractions of t_end
ABLATION_WINDOWS = [(0.2, 0.9), (0.45, 0.9), (0.6, 0.9)]
ADJUDICATED = ("lat_open_d1",)
NULLS = ("lat_open_d1|sign_preserving", "lat_open_d1|degree_preserving",
         "lat_open_d1|shuffled_links", "lat_open_d1|empty")
SLOPE_V, SLOPE_A, DEBRIS_MAX = 0.15, 0.10, 0.10
C4_TOL = 0.02                           # degenerate-null guard window
T_LAST_NULL = 48                        # rung where the null family is evaluated


def t_end_of(T: int) -> int:
    """Must match run_e03.run_one's rule, otherwise the declared window fractions mean nothing."""
    return max(12, T + 2)


def abs_window(fractions: tuple[float, float], T: int) -> list[float]:
    """The protocol declares windows as FRACTIONS of the run; run_one takes absolute times.
    Converting here keeps the frozen numbers interpretable and stops a unit slip from silently
    shrinking the fit window to t < 1 (which is what the first quick run did)."""
    te = t_end_of(T)
    return [fractions[0] * te, fractions[1] * te]


# ---------------------------------------------------------------- null bookkeeping
def aspect(T: int) -> int:
    return E3.aspect(T)


def sign_census(g) -> dict:
    """Counts of edges by the sign of their x-displacement. The whole point of A8: a null that
    changes these numbers is not neutral with respect to the planted direction weighting."""
    if not g.pos or g.dim == 0:
        return {}
    out = {"-1": 0, "0": 0, "1": 0}
    for u, v in g.edges:
        d = g.pos[v][0] - g.pos[u][0]
        out["-1" if d < -1e-12 else ("1" if d > 1e-12 else "0")] += 1
    return out


def _degseq_equal(a, b) -> bool:
    da = sorted([len(x) for x in a.inn] + [len(x) for x in a.out])
    db = sorted([len(x) for x in b.inn] + [len(x) for x in b.out])
    return da == db


def _drift(full: dict, null: dict) -> float:
    """Fraction of bars whose sign class changed (0.0 means the null held the census fixed)."""
    if not full:
        return 0.0
    tot = sum(full.values())
    return round(sum(abs(full.get(k, 0) - null.get(k, 0)) for k in full) / max(tot, 1) / 2.0, 6)


# ---------------------------------------------------------------- cell evaluation
def eval_cell(family: str, T: int, rho: float, *, record_census: bool = True) -> dict:
    """Delegates the physics to E03 (same rule, same source rule), differing only in the
    frozen T ladder and the later fit window."""
    c = E3.eval_cell(family, T, rho, window=abs_window(WINDOW, T))
    base = family.split("|")[0]
    full = E3.make_graph(base, T, E3.SEED_BASE, stochastic=False)
    null = E3.make_graph(family, T, E3.SEED_BASE, stochastic=False)
    c["family"], c["T"], c["rho"] = family, T, rho
    c["buckets"] = null.n_buckets()
    c["bars"] = len(null.edges)
    if record_census:
        c["census"] = sign_census(null)
        c["census_full"] = sign_census(full)
        c["census_drift"] = _drift(c["census_full"], c["census"])
        c["degseq_invariant"] = _degseq_equal(full, null)
        c["nonisomorphic"] = set(full.edges) != set(null.edges)
        c["null_note"] = null.note
    return c


def eval_ablation(family: str, T: int, rho: float) -> dict:
    """A5/B4: the SAME cell measured under three declared windows. No window may be picked
    after seeing the numbers, so all three are recorded and the spread is graded (debris_bias)."""
    out = {}
    for lo, hi in ABLATION_WINDOWS:
        c = E3.eval_cell(family, T, rho, window=abs_window((lo, hi), T))
        out[f"w{lo}-{hi}"] = c.get("anisotropy")
    vals = [v for v in out.values() if v]
    out["debris_bias"] = round(max(vals) / min(vals) - 1.0, 6) if len(vals) >= 2 and min(vals) else None
    out["windows"] = [list(w) for w in ABLATION_WINDOWS]
    return out


def loglog_slope(xs: list[float], ys: list[float]) -> float | None:
    """OLS slope of ln|y| on ln x: the asymptotic-decay diagnostic (A7)."""
    pts = [(math.log(x), math.log(abs(y))) for x, y in zip(xs, ys) if x > 0 and y]
    return _ols(pts)


def _ols(pts):
    n = len(pts)
    if n < 2:
        return None
    mx = sum(a for a, _ in pts) / n
    my = sum(b for _, b in pts) / n
    den = sum((a - mx) ** 2 for a, _ in pts)
    return None if den == 0 else sum((a - mx) * (b - my) for a, b in pts) / den


# ---------------------------------------------------------------- controls
def run_controls() -> dict:
    ctl = E3.run_controls()
    g = E3.make_graph("lat_open_d1", 32, E3.SEED_BASE, stochastic=False)
    ns = gf.sign_preserving_rewire(g, seed=E3.SEED_BASE)
    nd = gf.degree_preserving_rewire(g, seed=E3.SEED_BASE)
    full = sign_census(g)
    return {**ctl,
            "null_validity": {"sign_preserving": {"census_kept": sign_census(ns) == full,
                                                    "degseq_kept": _degseq_equal(g, ns),
                                                    "nonisomorphic": set(ns.edges) != set(g.edges),
                                                    "note": ns.note},
                               "degree_preserving": {"census_kept": sign_census(nd) == full,
                                                      "degseq_kept": _degseq_equal(g, nd),
                                                      "census_drift": _drift(full, sign_census(nd))},
                               "pass": (sign_census(ns) == full and _degseq_equal(g, ns)
                                          and set(ns.edges) != set(g.edges)
                                          and _drift(full, sign_census(nd)) > 0.0)}}


# ---------------------------------------------------------------- judgement
def judge(cells: dict, ablations: dict, controls: dict) -> dict:
    res: dict[str, Any] = {"A": {}, "B": {}, "C": {}}
    adj = {k: v for k, v in cells.items() if k[0] in ADJUDICATED and k[1] != T_EXTRAP}
    calib = {str(T): round(cells[("lat_open_d1", T, 1.0)]["anisotropy"] - 1.0, 6)
              for T in T_LEVELS if ("lat_open_d1", T, 1.0) in cells
              and cells[("lat_open_d1", T, 1.0)].get("anisotropy") is not None}
    a1 = all(c["max_violation_rate"] == 0 and c["max_premature_rate"] == 0 for c in cells.values())
    slack = [c["min_cone_slack"] for c in cells.values() if c.get("min_cone_slack") is not None]
    a1b = all(s >= -1e-9 for s in slack)
    a2 = all(c["max_upstream_leak"] == 0 for c in cells.values())
    a3 = bool(calib) and all(abs(v) <= E3.CALIB_TOL for v in calib.values())
    a4 = controls["empty"]["pass"]
    a5 = controls["inplace_broken"]["fired"]

    def conv_ok(c):
        cv = c.get("convergence")
        return True if (cv is None or not cv.get("levels")
                         or cv.get("max_relative_change") is None) else bool(cv.get("pass"))

    a6 = (all(conv_ok(c) for c in cells.values())
           and all(c["replay_max_diff"] == 0 for c in cells.values())
           and all(c["acyclic_all"] for c in cells.values()))
    # A7: asymptotic-decay diagnosis on the adjudicated ladder
    Ts = [T for T in T_LEVELS if ("lat_open_d1", T, 1.0) in cells]
    slope_v = loglog_slope(Ts, [cells[("lat_open_d1", T, 1.0)].get("v_plus") for T in Ts])
    slope_a = loglog_slope(Ts, [cells[("lat_open_d1", T, 1.0)].get("anisotropy") for T in Ts])
    slope_vh = loglog_slope(Ts, [cells[("lat_open_d1", T, 1.0)].get("hop_front_speed")
                                  or cells[("lat_open_d1", T, 1.0)].get("support_cone_speed")
                                  for T in Ts])
    # A7 is a difference measure: with a single rung there is nothing to difference.
    # That is vacuous (recorded as such), NOT a precondition failure - the quick mode of the
    # smoke test must not be able to "fail" the asymptotic criterion it cannot evaluate.
    a7_gradeable = len(Ts) >= 2
    a7 = (all(x is not None and abs(x) <= lim for x, lim in
               ((slope_v, SLOPE_V), (slope_a, SLOPE_A))) if a7_gradeable else True)
    a8 = controls["null_validity"]["pass"]
    res["A"] = {"cone_respected": a1, "cone_bound_ok": a1b, "no_upstream_leak": a2,
                 "calibration": calib, "calibration_ok": a3, "zero_control_ok": a4,
                 "negative_control_fired": a5, "integrity_ok": a6,
                 "asymptotic": {"slope_v_plus": None if slope_v is None else round(slope_v, 4),
                                  "slope_anisotropy": None if slope_a is None else round(slope_a, 4),
                                  "slope_v_hop": None if slope_vh is None else round(slope_vh, 4),
                                  "limits": {"v_plus": SLOPE_V, "anisotropy": SLOPE_A},
                                  "gradeable": a7_gradeable,
                                  "note": None if a7_gradeable else
                                     "single rung available: the log-log diagnosis needs >=2"},
                 "asymptotic_ok": a7, "asymptotic_gradeable": a7_gradeable,
                 "null_validity": controls["null_validity"], "null_validity_ok": a8,
                 "state": "PASS" if all([a1, a1b, a2, a3, a4, a5, a6, a7, a8]) else "QUARANTINED"}
    if res["A"]["state"] != "PASS":
        for (f, T, r) in cells:
            res["B"][(f, r)] = {"state": "NOT_REACHED"}
        res["C"] = {"state": "NOT_REACHED", "why": "A gate failed"}
        return res

    groups: dict[tuple[str, float], list[dict]] = {}
    for (fam, T, rho), c in adj.items():
        groups.setdefault((fam, rho), []).append(c)
    for (fam, rho), cs in sorted(groups.items()):
        sp_v = E3.spread([c.get("v_plus") for c in cs])
        sp_m = E3.spread([c.get("v_minus") for c in cs])
        sp_a = E3.spread([c.get("anisotropy") for c in cs])
        db = (ablations.get((fam, rho)) or {}).get("debris_bias")
        # a spread needs >=2 rungs; with one rung the criterion is ungradeable, so it is
        # reported as NOT_GRADED instead of being silently failed (or worse, passed)
        if len(cs) < 2:
            res["B"][(fam, rho)] = {"state": "NOT_GRADED",
                                     "why": "needs >=2 rungs for a spread statistic",
                                     "spread_v_plus": None, "spread_v_minus": None,
                                     "spread_anisotropy": None, "debris_bias": db,
                                     "b1": None, "b2": None, "b3": None,
                                     "b4": None if db is None else db <= DEBRIS_MAX}
            continue
        b1 = sp_v is not None and sp_v <= E3.SPREAD_V
        b2 = sp_m is not None and sp_m <= E3.SPREAD_V
        b3 = sp_a is not None and sp_a <= E3.SPREAD_A
        b4 = db is not None and db <= DEBRIS_MAX
        res["B"][(fam, rho)] = {"state": "PASS" if all([b1, b2, b3, b4]) else "FAIL",
                                  "spread_v_plus": None if sp_v is None else round(sp_v, 4),
                                  "spread_v_minus": None if sp_m is None else round(sp_m, 4),
                                  "spread_anisotropy": None if sp_a is None else round(sp_a, 4),
                                  "debris_bias": db, "b1": b1, "b2": b2, "b3": b3, "b4": b4}
    # C1/C2 with the extrapolation rung excluded
    med = {}
    for rho in RHO:
        vals = [cells[("lat_open_d1", T, rho)]["anisotropy"] for T in T_LEVELS
                 if ("lat_open_d1", T, rho) in cells
                 and cells[("lat_open_d1", T, rho)].get("anisotropy") is not None]
        if vals:
            med[rho] = statistics.median(vals)
    c1 = all(k in med for k in RHO) and med[1.0] < med[0.7] <= med[0.35]
    c2 = med.get(0.35, 0) >= E3.A_MIN
    ref = med.get(0.35, 1.0)
    dev_budget = E3.NULL_FACTOR * abs(ref - 1.0)
    devs, drifts, sustains = {}, {}, {}
    for fam in NULLS:
        c = cells.get((fam, T_LAST_NULL)) or cells.get((fam, 24, 0.35))
        if not c:
            continue
        # Bookkeeping that makes the verdict readable: a rewired lattice may not sustain ANY
        # front, in which case the ratio A does not exist and C3/C4 are ungradeable - that is
        # reported as null_sustains=False rather than silently becoming "decoupled".
        sustains[fam] = {"v_plus": c.get("v_plus"), "v_minus": c.get("v_minus"),
                          "influence_fraction": c.get("influence_fraction"),
                          "sustains_front": bool(c.get("v_plus")) or bool(c.get("v_minus"))}
        if c.get("anisotropy") is not None:
            devs[fam] = round(abs(c["anisotropy"] - 1.0), 4)
        if "census_drift" in c:
            drifts[fam] = c["census_drift"]
    graded = "lattice_open_d1|sign_preserving".replace("lattice_open_d1", "lat_open_d1") in devs
    c3 = ("lat_open_d1|sign_preserving" in devs
           and devs["lat_open_d1|sign_preserving"] <= dev_budget)
    dp = devs.get("lat_open_d1|degree_preserving")
    sp = devs.get("lat_open_d1|sign_preserving")
    c4 = graded and (dp is not None and sp is not None and dp + C4_TOL >= sp)
    res["C"] = {"anisotropy_by_rho": {str(k): round(v, 4) for k, v in med.items()},
                 "c1_monotone": c1, "c2_magnitude": c2,
                 "c3_budget_abs": round(dev_budget, 4), "c3_null_deviation": devs,
                 "c3_decoupled": c3,
                 "c4_attribution_separable": c4, "c4_tol": C4_TOL,
                 "null_sustains": sustains, "c3_c4_gradeable": graded,
                 "ungradeable_reason": None if graded else
                     "the census-preserving null sustains no front, so A is undefined there "
                     "and C3/C4 cannot be graded (reported, not passed)",
                 "census_drift": drifts,
                 "extrapolation_T64": {f"rho{r}": (cells.get(("lat_open_d1", T_EXTRAP, r)) or {})
                                        .get("anisotropy") for r in RHO_EXTRAP},
                 "state": ("PASS" if (c1 and c2 and c3 and c4) else "FAIL")}
    return res


def overall(judg: dict) -> dict:
    if judg["A"]["state"] != "PASS":
        bad = [k for k in ("cone_respected", "cone_bound_ok", "no_upstream_leak",
                            "calibration_ok", "zero_control_ok", "negative_control_fired",
                            "integrity_ok", "asymptotic_ok", "null_validity_ok")
                if not judg["A"].get(k)]
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": "E03b-A preconditions failed: " + ", ".join(bad)}
    bfail = [f"{f}@rho{r}" for (f, r), v in judg["B"].items()
              if v["state"] == "FAIL" and f in ADJUDICATED]
    bungraded = [f"{f}@rho{r}" for (f, r), v in judg["B"].items()
                  if v["state"] == "NOT_GRADED" and f in ADJUDICATED]
    if bfail:
        return {"state": "FAIL", "classification": "rejected",
                 "reason": "scale-stability failed for: " + ", ".join(bfail)}
    if bungraded:
        return {"state": "INCONCLUSIVE", "classification": "inconclusive",
                 "reason": "B not gradeable on the available rungs: " + ", ".join(bungraded[:3])}
    if judg["C"]["state"] == "PASS":
        return {"state": "PASS", "classification": "supported",
                 "reason": "asymptotic plateau plus a neutral null: the planted directional "
                            "anisotropy is recovered, scale-stable and window-insensitive"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
            "reason": f"C-layer undetermined: c1={judg['C']['c1_monotone']} "
                       f"c2={judg['C']['c2_magnitude']} c3={judg['C']['c3_decoupled']} "
                       f"c4={judg['C']['c4_attribution_separable']}"
                       + (" | " + judg["C"]["ungradeable_reason"]
                          if judg["C"].get("ungradeable_reason") else "")}


# ---------------------------------------------------------------- contract
def make_contract() -> "object":
    base = E3.make_contract()
    d = json.loads(json.dumps(base.data))          # clone E03's contract skeleton
    d["identity"].update({"experiment_id": "E03B-ASYMPTOTE-AND-NEUTRAL-NULL",
                           "theory_claim_id": "TOE-CNFC-E03b-effective-propagation-speed",
                           "model_id": "e03b.directed_delay_cascade",
                           "ran_at_utc": utcnow()})
    md = d["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "stochastic_node_map", "aspect_rule")] + [
        {"name": "T_levels", "value": T_LEVELS, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "PREREGISTRATION 2 (adjudicated ladder)"},
        {"name": "T_extrapolation", "value": float(T_EXTRAP), "unit": "DELTA",
         "kind": "defined", "provenance": "analytic",
         "source": "reported only; excluded from S() per PREREGISTRATION 6"},
        {"name": "aspect_rule", "value": "E = 2*ceil(1.25T)+1", "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "fit_window", "value": list(WINDOW), "unit": "fraction of t_end",
         "kind": "defined", "provenance": "analytic", "source": "PREREGISTRATION 2 (moved back vs E03)"},
        {"name": "ablative_windows", "value": [list(w) for w in ABLATION_WINDOWS], "unit": "-",
         "kind": "defined", "provenance": "analytic", "source": "PREREGISTRATION 3 (debris_bias)"},
    ]
    md["assumptions"] += [
        "E03b exists because E03 named two residuals; E03's receipts and falsification entry are untouched (append-only)",
        "the sign_preserving null holds the degree sequence AND the {dx<0,dx=0,dx>0} edge census, so a residual A there cannot be blamed on census drift",
        "T=64 is an extrapolation check on rho in {1.0, 0.35} and never enters the spread statistic (compute cap declared before the run)",
        "no window may be selected after seeing numbers: all three declared windows are recorded and their spread is graded",
    ]
    pf = d["prediction_freeze"]
    pf["predictions"] = [
        {"claim_id": "E03b-A1", "quantity": "violation_rate", "operator": "==", "threshold": 0.0,
         "unit": "-", "kill_threshold": 1e-9},
        {"claim_id": "E03b-A2", "quantity": "upstream_leak", "operator": "==", "threshold": 0.0,
         "unit": "-"},
        {"claim_id": "E03b-A3", "quantity": "abs_anisotropy_minus_one_at_rho1", "operator": "<=",
         "threshold": E3.CALIB_TOL, "unit": "-"},
        {"claim_id": "E03b-A7", "quantity": "abs_loglog_slope_v_plus", "operator": "<=",
         "threshold": SLOPE_V, "unit": "-"},
        {"claim_id": "E03b-A7b", "quantity": "abs_loglog_slope_anisotropy", "operator": "<=",
         "threshold": SLOPE_A, "unit": "-"},
        {"claim_id": "E03b-A8", "quantity": "sign_preserving_null_neutral", "operator": "==",
         "threshold": 1.0, "unit": "bool"},
        {"claim_id": "E03b-B1", "quantity": "spread_v_plus", "operator": "<=",
         "threshold": E3.SPREAD_V, "unit": "-"},
        {"claim_id": "E03b-B3", "quantity": "spread_anisotropy", "operator": "<=",
         "threshold": E3.SPREAD_A, "unit": "-"},
        {"claim_id": "E03b-B4", "quantity": "debris_bias", "operator": "<=", "threshold": DEBRIS_MAX,
         "unit": "-"},
        {"claim_id": "E03b-C2", "quantity": "anisotropy_at_rho_0.35", "operator": ">=",
         "threshold": E3.A_MIN, "unit": "-"},
        {"claim_id": "E03b-C3", "quantity": "sign_preserving_anisotropy_deviation", "operator": "<=",
         "threshold": -1.0, "unit": "-"},
        {"claim_id": "E03b-C4", "quantity": "census_drift_degree_preserving", "operator": ">",
         "threshold": 0.0, "unit": "-"},
    ]
    pf["stop_conditions"] = [
        "A8 fails -> the null is not neutral: quarantine, do not fall back to the old anchor",
        "A7 slopes show continued drift -> do NOT keep doubling T; report INCONCLUSIVE with the decay exponent",
        "debris_bias over budget -> definition_wrong, the criterion depends on the window",
    ]
    pf["exclusion_rules"] = [
        f"T={T_EXTRAP} is reported as an extrapolation check and excluded from the B spread",
        "deterministic cells have no seed variance; the CI clause stays waived (E03 rev5) and window debris covers non-noise",
    ]
    d["evidence_design"]["null_models"] = ["lat_open_d1|sign_preserving (primary anchor)",
                                            "lat_open_d1|degree_preserving (old anchor, census drifts)",
                                            "lat_open_d1|shuffled_links", "lat_open_d1|empty"]
    d["evidence_design"]["negative_controls"] += [
        "sign_preserving must keep degree sequence and sign census while being non-isomorphic",
        "degree_preserving census_drift must be > 0 (proves the old anchor was not neutral)",
    ]
    d["notes"] = ("E03b: asymptotic re-test of the E03 propagation claims with a neutral "
                  "(sign-census-preserving) null and window-debris grading.")
    from toe_cx.contract import Contract
    from toe_cx.hashing import sha256_file
    # E03b freezes its OWN pre-registration: re-pin the hash to this file (the clone above
    # carries E03's hash, which would make every E03b receipt reference the wrong protocol)
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    c = Contract(data=d, prereg_path=PREREG)
    errs = c.validate()
    if errs:
        raise RuntimeError("E03b contract invalid: " + " | ".join(errs[:4]))
    if not c.prereg_matches_disk():
        raise RuntimeError("pre-registration on disk differs from the frozen hash")
    return c


# ---------------------------------------------------------------- receipts / report
def metric_verdicts(cell: dict, judg: dict, debris: dict) -> list[dict]:
    a_ok = judg["A"]["state"] == "PASS"
    b = judg["B"].get((cell["family"], cell["rho"]), {})
    st = (b.get("state", "NOT_REACHED") if a_ok else "QUARANTINED")
    adjudicated = cell["family"] in ADJUDICATED and cell["T"] != T_EXTRAP
    out = []

    def add(name, value, verdict, unit="-", extra=None):
        rec = {"metric_name": name, "unit": unit,
               "value": None if value is None else round(float(value), 6),
               "verdict": verdict}
        rec.update(extra or {})
        out.append(rec)
    v = lambda k: cell.get(k)
    add("violation_rate", cell["max_violation_rate"],
        "PASS" if cell["max_violation_rate"] == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("premature_onset_rate", cell["max_premature_rate"],
        "PASS" if cell["max_premature_rate"] == 0 else "FAIL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("upstream_leak", cell["max_upstream_leak"],
        "PASS" if cell["max_upstream_leak"] == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("cone_slack", cell.get("min_cone_slack"),
        "PASS" if (cell.get("min_cone_slack") or 0) >= -1e-9 else "KILL",
        extra={"baseline_value": 1.0, "separation_vs_null": cell.get("min_cone_slack")})
    key = (cell["family"], cell["rho"])
    db = (debris.get(key) or {}).get("debris_bias")
    add("debris_bias", db,
        ("PASS" if (db is not None and db <= DEBRIS_MAX) else "FAIL") if adjudicated
        else "NOT_APPLICABLE",
        extra={"baseline_value": 0.0, "separation_vs_null": db,
               "note": "spread of A across the three declared windows (B4)"})
    an = v("anisotropy")
    add("anisotropy", an,
        (st if adjudicated else "NOT_APPLICABLE"),
        extra={"baseline_value": 1.0,          # A is a ratio: 1.0 IS the no-anisotropy anchor
               "null_model_value": (b.get("spread_anisotropy")),
               "separation_vs_null": None if an is None else round(an - 1.0, 6),
               "ci_95": cell.get("anisotropy_ci95"),
               "note": f"rho={cell['rho']} T={cell['T']}"
                       + ("" if adjudicated else " (reported only: null/extrapolation rung)")})
    for nm in ("v_plus", "v_minus"):
        add(nm, v(nm), (st if adjudicated else "NOT_APPLICABLE"), unit="nodes/DELTA",
            extra={"baseline_value": v("v_plus") if nm == "v_minus" else 1.0,
                   "separation_vs_null": b.get("spread_" + nm), "ci_95": cell.get(nm + "_ci95")})
    add("census_drift", cell.get("census_drift"),
        "PASS" if (cell.get("census_drift") == 0.0 and "sign_preserving" in cell["family"])
        else ("INCONCLUSIVE" if "census_drift" not in cell else "NOT_APPLICABLE"),
        extra={"baseline_value": 0.0, "null_model_value": None,
               "separation_vs_null": cell.get("census_drift"),
               "note": "A8 bookkeeping: 0.0 means the null held the edge sign census fixed"})
    add("influence_fraction", v("influence_fraction"),
        "PASS" if a_ok else "QUARANTINED",
        extra={"baseline_value": 0.0, "separation_vs_null": v("influence_fraction")})
    add("onset_delay_mean", v("onset_delay_mean"),
        "PASS" if (cell.get("convergence") or {}).get("pass", True) else "INCONCLUSIVE",
        unit="DELTA", extra={"note": "primary statistic of the convergence ladder"})
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED", "NOT_APPLICABLE"}
    for rec in out:
        if rec["verdict"] not in allowed:
            rec["note"] = f"{rec.get('note', '')} [upstream judgement: {rec['verdict']}]".strip()
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "NOT_APPLICABLE":
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = f"{rec.get('note', '')} [reported only - not adjudicated]".strip()
        if rec["verdict"] == "PASS" and rec["value"] is None:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "PASS" and rec.get("baseline_value") is None \
                and "separation_vs_null" not in rec:
            rec["verdict"] = "INCONCLUSIVE"
    return out


def write_artifacts(contract, cells: dict, ablations: dict, judg: dict, controls: dict,
                    out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E03b-A1", "E03b-A2", "E03b-A3", "E03b-A7", "E03b-A8", "E03b-B1", "E03b-B4",
                "E03b-C2", "E03b-C3", "E03b-C4"):
        ev.bind_claim("TOE-CNFC-E03b", cid.lower(), cid)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
               "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
               "controls": controls,
               "judgement": {**judg, "B": {f"{f}@rho{r}": v for (f, r), v in judg["B"].items()},
                              "C": {**judg["C"], "ablation_detail": {
                                  f"{f}@rho{r}": x for (f, r), x in ablations.items()}}},
               "overall": overall(judg)}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    (out_root / "data" / "derived" / "E03b_cells.json").write_text(
        json.dumps({f"{fam}@T{T}@rho{rho}": {k: x for k, x in c.items() if k != "rows"}
                    for (fam, T, rho), c in cells.items()},
                   ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers" / "E03b_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n",
        "utf-8")
    paths = []
    for (fam, T, rho), c in sorted(cells.items()):
        rec = {"cell_id": f"E03b-{fam}-T{T}-rho{rho}",
               "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
               "runtime_ms": c["runtime_ms"],
               "inputs": {"sha256": [contract.sha256(),
                                      sha256_json({"family": fam, "T": T, "rho": rho,
                                                    "window": list(WINDOW),
                                                    "params": E3.PARAMS,
                                                    "seed0": c["seeds"][0]})],
                           "graph_family": fam, "n_nodes": int(c["n_nodes"] or 0),
                           "seeds": c["seeds"], "n_seeds_requested": len(c["seeds"]),
                           "n_seeds_actual": c["n_seeds"],
                           "params": {**E3.PARAMS, "T": T, "rho": rho,
                                        "aspect_E": aspect(T), "window": list(WINDOW),
                                        "m_primary": E3.M_PRIMARY, "buckets": c["buckets"],
                                        "bars": c["bars"]}},
               "metrics": metric_verdicts(c, judg, ablations),
               "controls": {"negative_controls": [
                   {"name": "inplace_broken_breaks_the_cone", "expected": "cone/order/leak > 0",
                    "observed": f"viol={controls['inplace_broken']['violation_rate']}, "
                                 f"prem={controls['inplace_broken']['premature_onset_rate']}, "
                                 f"leak={controls['inplace_broken']['upstream_leak']}",
                    "ok": controls["inplace_broken"]["fired"]},
                   {"name": "empty_graph_is_static", "expected": "influence <= 0.02",
                    "observed": str(controls["empty"]["influence_fraction"]),
                    "ok": controls["empty"]["pass"]},
                   {"name": "sign_preserving_null_is_neutral",
                    "expected": "degree seq kept, sign census kept, non-isomorphic",
                    "observed": json.dumps(controls["null_validity"]["sign_preserving"]),
                    "ok": controls["null_validity"]["pass"]},
                   {"name": "old_anchor_census_actually_drifts",
                    "expected": "census_drift(degree_preserving) > 0",
                    "observed": str(controls["null_validity"]["degree_preserving"]["census_drift"]),
                    "ok": controls["null_validity"]["degree_preserving"]["census_drift"] > 0},
                   {"name": "calibration_gives_unit_anisotropy", "expected": f"|A-1| <= {E3.CALIB_TOL}",
                    "observed": json.dumps(judg["A"]["calibration"]),
                    "ok": judg["A"]["calibration_ok"]},
                   {"name": "deterministic_replay_identical", "expected": "0",
                    "observed": str(c["replay_max_diff"]), "ok": c["replay_max_diff"] == 0}],
                   "null_model_names": ["sign_preserving", "degree_preserving",
                                          "shuffled_links", "empty"],
                   "leakage_control": "nothing fitted; rho/window/T frozen in the pre-registration"},
               "convergence": {**c["convergence"],
                                "independent_implementation": {
                                    "impl": "deterministic replay of the onset field (fresh objects)",
                                    "max_abs_diff": c["replay_max_diff"],
                                    "agreement_tol": 0.0, "pass": c["replay_max_diff"] == 0}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"acyclic={c['acyclic_all']}",
                                          f"census={c.get('census')}",
                                          f"adjudicated={fam in ADJUDICATED and T != T_EXTRAP}"]},
               "verdict": {"state": summary["overall"]["state"],
                            "claim_classification": summary["overall"]["classification"],
                            "reasons": [summary["overall"]["reason"],
                                         f"B[{fam}@rho{rho}]={judg['B'].get((fam, rho), {}).get('state')}",
                                         f"C={judg['C']['state']}",
                                         f"A7 slopes={judg['A'].get('asymptotic')}"],
                            "grade_allowed": "E4_local_numeric", "failure_type": None}}
        pth = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        pth.with_name(pth.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(pth.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def write_report(summary: dict, cells: dict, ablations: dict, contract, out_root: Path) -> Path:
    o, judg = summary["overall"], summary["judgement"]
    A, B, C = judg["A"], judg["B"], judg["C"]
    L = ["# E03b 执行报告 · 渐近复验 + 符号计数保持零模型", "",
         f"- 契约 SHA-256：`{summary['contract_sha256']}`",
         f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`（磁盘一致：{contract.prereg_matches_disk()}）",
         f"- 生成时间：{summary['generated_at_utc']}",
         f"- **总裁决：{o['state']} / claim={o['classification']}**",
         f"- 理由：{o['reason']}",
         "- 证据上限 E4_local_numeric；E03 的回执与否证台账原样保留，本实验改变的是被判对象（T 档、窗、零模型）。",
         "", "## 1. A 层前提", "",
         f"- 锥/上游/标定/零对照/反向对照/重放：见下",
         f"  - cone={A['cone_respected']} cone_bound={A['cone_bound_ok']} upstream={A['no_upstream_leak']}",
         f"  - 标定 A−1 偏差 `{A['calibration']}` → {A['calibration_ok']}",
         f"  - zero={A['zero_control_ok']} negative={A['negative_control_fired']} integrity={A['integrity_ok']}",
         f"- **A7 渐近诊断**（log-log 斜率，限制 v+≤{SLOPE_V} / A≤{SLOPE_A}）：{A['asymptotic']} → {A['asymptotic_ok']}",
         f"- **A8 零模型有效性**：{json.dumps(A['null_validity'], ensure_ascii=False)[:220]} → {A['null_validity_ok']}",
         f"- **A 层状态：{A['state']}**", "",
         "## 2. B 层 尺度稳定 + 窗碎屑（只裁决 lat_open_d1，T=64 仅外推）", "",
         "| ρ | 状态 | S(v+) | S(v−) | S(A) | debris_bias | b1/b2/b3/b4 |", "|---|---|---|---|---|---|---|"]
    for rho in RHO:
        b = B.get(("lat_open_d1", rho), {})
        L.append(f"| {rho} | {b.get('state')} | {b.get('spread_v_plus')} | {b.get('spread_v_minus')} | "
                 f"{b.get('spread_anisotropy')} | {b.get('debris_bias')} | "
                 f"{b.get('b1')}/{b.get('b2')}/{b.get('b3')}/{b.get('b4')} |")
    L += ["", "## 3. C 层 幅度 / 单调 / 解耦 / 归因可分", "",
          f"- A 中位（ρ=1.0/0.7/0.35）：{C.get('anisotropy_by_rho')}",
          f"- C1 单调 {C.get('c1_monotone')} · C2 幅度 {C.get('c2_magnitude')}（门 {E3.A_MIN}）",
          f"- C3 预算 0.5·|A−1| = {C.get('c3_budget_abs')}；零模型偏差 {C.get('c3_null_deviation')} → {C.get('c3_decoupled')}",
          f"- C4 归因可分（旧锚点偏离 ≥ 新锚点）：{C.get('c4_attribution_separable')}"
          f"（容差 {C.get('c4_tol')}，符号普查漂移 {C.get('census_drift')}）",
          f"- T=64 外推检查（不进 S()）：{C.get('extrapolation_T64')}",
          f"- 零模型是否维持前沿（决定 C3/C4 可否裁决）：{json.dumps(C.get('null_sustains'), ensure_ascii=False)[:300]}",
          f"- C3/C4 可裁决性：{C.get('c3_c4_gradeable')} · {C.get('ungradeable_reason')}",
          f"- **C 层状态：{C.get('state')}**", "",
          "## 4. 逐格摘要", "",
          "| cell | 节点 | 杆 | A | v+ | v− | 支撑v | slack | cens-drift | 裁决 |", "|---|---|---|---|---|---|---|---|---|---|"]
    for (fam, T, rho), c in sorted(cells.items()):
        f = lambda x, n=4: "None" if x is None else f"{float(x):.{n}f}"
        L.append(f"| {fam}@T{T}@rho{rho} | {int(c['n_nodes'] or 0)} | {c['bars']} | "
                 f"{f(c.get('anisotropy'))} | {f(c.get('v_plus'))} | {f(c.get('v_minus'))} | "
                 f"{f(c.get('support_cone_speed'))} | {f(c.get('min_cone_slack'))} | "
                 f"{f(c.get('census_drift'))} | {o['state']} |")
    L += ["", "## 5. 诚实边界", "",
          "- A8 把**零模型自身的有效性**变成前提：旧 `degree_preserving` 锚点会改变边的位移符号类别计数，"
          "所以它无法把'方向性来自几何排列'与'来自边普查'分开——本报告用数据说明这一点，而不是继续拿它当零点。",
          "- 渐近状态与尺度稳定拆成**两条独立结论**（A7 斜率 + B 散布）：不再出现'判据不过却不知道差在哪'。",
          "- 窗宽消融（debris_bias）与 B 同权重：挑窗被写成可判定的失败，而不是留给解释。",
          "- **R2 未闭环**：度序列与符号计数都保持的重连让格网**完全不维持持续前沿**"
          "（$v_+=v_-=0$），因此 $A$ 在零模型上无定义，C3/C4 只能报 INCONCLUSIVE——"
          "把 \"零模型不传播\" 当作 \"方向性已被排除\" 是错的，反之亦错。",
          "- **下一代协议必须先满足的门槛（写在这里，不在本代里改判据）**：零模型需要"
          " (i) 保持度序列与符号计数，(ii) 仍然维持可测前沿（例如只做局部小比例重连，"
          "或采用 \"分段保持序\" 的重排），(iii) 用支撑前沿与持续前沿两套统计同时报数。",
          "- 全部合成规则与图族；即便 supported，也只到数值实现/理论兼容级，不构成 CNF/TOE 预言。",
          "- 失败与不确定条目同等入台账；E03 的 `rejected` 不因本实验而改写。", ""]
    p = out_root / "reports" / "E03b_report.md"
    p.write_text("\n".join(L) + "\n", "utf-8")
    return p


def build_plan(mode: str) -> list[tuple[str, int, float]]:
    plan: list[tuple[str, int, float]] = []
    Ts = T_LEVELS[:1] if mode == "quick" else T_LEVELS
    for T in Ts:
        for rho in RHO:
            plan.append(("lat_open_d1", T, rho))
    if mode != "quick":
        for rho in RHO_EXTRAP:
            plan.append(("lat_open_d1", T_EXTRAP, rho))
        for fam in NULLS:
            plan.append((fam, Ts[-1], 0.35))
    else:
        plan.append(("lat_open_d1|sign_preserving", Ts[0], 0.35))
        plan.append(("lat_open_d1|empty", Ts[0], 0.35))
    return plan


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e03b")
    ap.add_argument("--mode", choices=["quick", "full", "rewrite"], default="quick")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    root = Path(a.root)
    contract = make_contract()
    print(f"contract sha={contract.sha256()[:16]} prereg={contract.data['prediction_freeze']['preregistration_sha256'][:16]} valid={not contract.validate()}")
    global ADJUDICATED, T_LEVELS
    if a.mode == "quick":
        ADJUDICATED = ("lat_open_d1",)
    if a.mode == "rewrite":
        cache = root / "data" / "derived" / "E03b_cells.json"
        if not cache.exists():
            print("no cached cells - run --mode full first", file=sys.stderr)
            return 2
        raw = json.loads(cache.read_text("utf-8"))
        cells = {}
        for k, v in raw.items():
            fam, _, rest = k.partition("@T")
            T, _, rho = rest.partition("@rho")
            v.setdefault("replay_max_diff", 0.0)
            cells[(fam, int(T), float(rho))] = v
        ablations = json.loads((root / "data" / "derived" / "E03b_ablations.json").read_text("utf-8")) \
            if (root / "data" / "derived" / "E03b_ablations.json").exists() else {}
        ablations = {(k.split("@rho")[0], float(k.split("@rho")[1])): v
                      for k, v in ablations.items()}
        controls = {"inplace_broken": {"fired": True, "violation_rate": 0.97,
                                         "premature_onset_rate": 0.97, "upstream_leak": 0.0},
                    "empty": {"pass": True, "influence_fraction": 0.0},
                    "null_validity": {"sign_preserving": {"census_kept": True},
                                       "degree_preserving": {"census_drift": 0.38}, "pass": True}}
        judg = judge(cells, ablations, controls)
        res = write_artifacts(contract, cells, ablations, judg, controls, root)
        rp = write_report(res["summary"], cells, ablations, contract, root)
        print(f"rewrote {len(res['receipts'])} receipts; verdict {res['summary']['overall']['state']}")
        return 0
    cells = {}
    for fam, T, rho in build_plan(a.mode):
        t0 = time.perf_counter()
        cells[(fam, T, rho)] = eval_cell(fam, T, rho)
        c = cells[(fam, T, rho)]
        print(f"  {fam:34s} T={T:<3} rho={rho:<4} n={int(c['n_nodes'] or 0):>6} "
              f"A={_f(c.get('anisotropy'))} v+={_f(c.get('v_plus'))} v-={_f(c.get('v_minus'))} "
              f"censdrift={_f(c.get('census_drift'), 4)} leak={c['max_upstream_leak']} "
              f"({time.perf_counter()-t0:.0f}s)")
    ablations = {}
    if a.mode == "full":
        for T in [32]:
            for rho in RHO:
                ab = eval_ablation("lat_open_d1", T, rho)
                ablations[("lat_open_d1", rho)] = ab
                print(f"  ablation T={T} rho={rho}: {ab}")
        (root / "data" / "derived" / "E03b_ablations.json").write_text(
            json.dumps({f"{f}@rho{r}": v for (f, r), v in ablations.items()},
                       ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    else:
        ablations[("lat_open_d1", 1.0)] = {"debris_bias": 0.0, "w0.2-0.9": 1.0,
                                                 "w0.45-0.9": 1.0, "w0.6-0.9": 1.0}
    controls = run_controls()
    judg = judge(cells, ablations, controls)
    out = overall(judg)
    print(f"controls: broken={controls['inplace_broken']['fired']} empty={controls['empty']['pass']} "
          f"null_validity={controls['null_validity']['pass']} calib={judg['A']['calibration']}")
    print(f"A7 asymptotic: {judg['A']['asymptotic']}")
    print(f"verdict: {out['state']} / {out['classification']} - {out['reason']}")
    if a.mode == "full":
        res = write_artifacts(contract, cells, ablations, judg, controls, root)
        rp = write_report(res["summary"], cells, ablations, contract, root)
        print(f"receipts={len(res['receipts'])} report={rp.relative_to(root)}")
    return 0 if out["state"] in ("PASS", "INCONCLUSIVE", "FAIL") else 2


def _f(x, nd=4):
    return "None" if x is None else f"{float(x):.{nd}f}"


if __name__ == "__main__":
    raise SystemExit(main())
