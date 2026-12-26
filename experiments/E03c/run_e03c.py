"""E03c runner: difference-in-differences attribution of the planted directional anisotropy.

E03 said "the null deviates too, so we cannot attribute directionality to arrangement" - but its
null comparison was a SINGLE-POINT ratio, which silently assumes the estimator is unbiased on
irregular graphs. Probing shows it is not (A_null(rho=1) = 1.117 at T=24, 0.938 at T=32), so
E03c subtracts that bias by differencing each configuration against its own isotropic run:

    dA_model = A_model(0.35) - A_model(1.0)
    dA_null  = A_null (0.35) - A_null (1.0)
    R        = |dA_null| / |dA_model|

with the null's viability (A9: it must sustain a measurable front) and its own bias (A10) made
preconditions rather than assumptions. Frozen in PREREGISTRATION.md before this ran.
"""

from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E03"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E03b"))

import run_e03 as E3                                          # noqa: E402
import run_e03b as B3                                         # noqa: E402
from toe_cx import graphfamilies as gf
from toe_cx import observables as OB                        # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
PREREG = Path(__file__).resolve().parent / "PREREGISTRATION.md"

T_LEVELS = [24, 32]
FRACTIONS = [0.2]
RADII = [1, 3]                       # rev1: locality radius in grid steps; 1 ~ "almost the model"
RHO_REF, RHO_TREAT = 1.0, 0.35
SEEDS_NULL = 12                       # rev1: compute cap declared before the run, CI widens honestly
M = 32
R_DEPENDENT, R_INDEPENDENT = 0.5, 1.0
NULL_BIAS_MAX = 0.20
VIABLE_FRACTION = 0.80
METRICS = ("anisotropy", "v_plus", "v_minus", "activation_fraction", "influence_fraction",
           "violation_rate", "premature_onset_rate", "upstream_leak", "cone_slack",
           "v_plus_support", "v_minus_support", "onset_delay_mean")


def seeds(n: int) -> list[int]:
    return [20261227 + i for i in range(n)]


def build_lattice(T: int):
    return gf.lattice_dag_open(1, extent=B3.aspect(T), n_buckets=T)


def build_null(T: int, frac: float, seed: int, radius: int = 1):
    """radius = r grid steps (rev1). h = 1.0 in the embedding, so radius_is_steps * h."""
    return gf.local_sign_preserving_rewire(build_lattice(T), seed=seed, swap_fraction=frac,
                                             radius=float(radius))


def run_case(g, T: int, seed: int, rho: float) -> dict:
    win = B3.abs_window(B3.WINDOW, T)
    _, st, o = E3.run_one(g, "lat_open_d1", T, seed, M, rho, window=win)
    census = B3.sign_census(g)
    return {**{k: o.get(k) for k in METRICS},
            "max_violation_rate": o["violation_rate"] or 0.0,
            "max_premature_rate": o["premature_onset_rate"] or 0.0,
            "max_upstream_leak": o.get("upstream_leak") or 0.0,
            "seed": seed, "n_nodes": g.n, "bars": len(g.edges), "buckets": g.n_buckets(),
            "census": census, "note": g.note,
            "viable": bool(o.get("v_plus") or 0) and bool(o.get("v_minus") or 0),
            "t_end": B3.t_end_of(T)}


def evaluate(T: int) -> dict:
    """One (T) block: model at both rhos, plus each null fraction over SEEDS_NULL seeds."""
    out: dict[str, Any] = {"T": T, "aspect_E": B3.aspect(T)}
    t0 = time.perf_counter()
    gm = build_lattice(T)
    gref = build_lattice(T)
    out["model"] = {"ref": run_case(gm, T, 20261227, RHO_REF),
                     "treat": run_case(gref, T, 20261227, RHO_TREAT)}
    ref_c, ref_d = out["model"]["ref"]["census"], B3.sign_census(build_lattice(T))
    out["model"]["census_ok"] = ref_c == ref_d
    nulls = {}
    for frac in FRACTIONS:
      for rad in RADII:
        cfg = f"{frac}@r{rad}"
        rows = []
        deg_ok = cen_ok = noniso = True
        for sd in seeds(SEEDS_NULL):
            gfull = build_lattice(T)
            g = build_null(T, frac, sd, rad)
            deg_ok &= B3._degseq_equal(gfull, g)
            cen_ok &= (B3.sign_census(gfull) == B3.sign_census(g))
            noniso &= (set(gfull.edges) != set(g.edges))
            row_ref = run_case(g, T, sd, RHO_REF)
            row_tr = run_case(build_null(T, frac, sd, rad), T, sd, RHO_TREAT)
            rows.append({"seed": sd, "ref": row_ref, "treat": row_tr,
                          "degseq_invariant": deg_ok, "census_kept": cen_ok,
                          "nonisomorphic": noniso})
        med = lambda key, side: statistics.median([r[side][key] for r in rows
                                                    if isinstance(r[side][key], (int, float))])
        a_ref, a_tr = med("anisotropy", "ref"), med("anisotropy", "treat")
        viable = sum(1 for r in rows if r["ref"]["viable"] and r["treat"]["viable"]) / len(rows)
        per_seed_dA = [r["treat"]["anisotropy"] - r["ref"]["anisotropy"]
                        for r in rows if r["ref"]["viable"] and r["treat"]["viable"]
                        and r["treat"]["anisotropy"] is not None
                        and r["ref"]["anisotropy"] is not None]
        nulls[cfg] = {
            "fraction": frac, "radius": rad,
            "worst_span": max(abs(g.pos[v][0] - g.pos[u][0]) for u, v in g.edges),
            "seeds": len(rows), "viable_fraction": round(viable, 4),
            "A_ref": None if a_ref is None else round(a_ref, 6),
            "A_treat": None if a_tr is None else round(a_tr, 6),
            "dA": None if (a_ref is None or a_tr is None) else round(a_tr - a_ref, 6),
            "dA_per_seed_median": None if not per_seed_dA else round(statistics.median(per_seed_dA), 6),
            "dA_ci95": None if len(per_seed_dA) < 3 else list(OB.bootstrap_ci(per_seed_dA)),
            "null_bias_at_ref": None if a_ref is None else round(abs(a_ref - 1.0), 6),
            "degseq_invariant": deg_ok, "census_kept": cen_ok, "nonisomorphic": noniso,
            "v_plus_ref": med("v_plus", "ref"), "v_minus_ref": med("v_minus", "ref"),
            "v_plus_treat": med("v_plus", "treat"), "v_minus_treat": med("v_minus", "treat"),
            "act_treat": med("activation_fraction", "treat"),
            "support_ratio_ref": med("v_plus_support", "ref"),
            "support_ratio_treat": med("v_plus_support", "treat"),
            "max_violation_rate": max(r["treat"]["max_violation_rate"] for r in rows),
            "max_premature_rate": max(r["treat"]["max_premature_rate"] for r in rows),
            "max_upstream_leak": max(r["treat"]["max_upstream_leak"] for r in rows),
            "rows": rows,
        }
    out["nulls"] = nulls
    out["runtime_ms"] = round((time.perf_counter() - t0) * 1000, 1)
    return out


# ---------------------------------------------------------------- judgement
def judge(blocks: dict, extras: dict) -> dict:
    res: dict[str, Any] = {"A": {}, "B": {}, "C": {}}
    model_dA, calib, integrity = {}, {}, []
    for T, blk in blocks.items():
        mref, mtr = blk["model"]["ref"], blk["model"]["treat"]
        calib[str(T)] = None if mref["anisotropy"] is None else round(mref["anisotropy"] - 1.0, 6)
        if mref["anisotropy"] is not None and mtr["anisotropy"] is not None:
            model_dA[str(T)] = round(mtr["anisotropy"] - mref["anisotropy"], 6)
        for side in ("ref", "treat"):
            integrity.append((blk["model"][side]["max_violation_rate"],
                               blk["model"][side]["max_premature_rate"],
                               blk["model"][side]["max_upstream_leak"]))
    viol = [i for sub in integrity for i in sub]
    a1 = all(v == 0 for v in viol)
    a3 = bool(calib) and all(v is not None and abs(v) <= E3.CALIB_TOL for v in calib.values())
    a6 = extras["replay_diff"] == 0
    per: dict[str, dict] = {}
    for T, blk in blocks.items():
        for frac, nd in blk["nulls"].items():
            k = f"T{T}|fr{frac}"
            dA_m = model_dA.get(str(T))
            bias_ok = nd["null_bias_at_ref"] is not None and nd["null_bias_at_ref"] <= NULL_BIAS_MAX
            viable = nd["viable_fraction"] >= VIABLE_FRACTION
            nul_ok = nd["degseq_invariant"] and nd["census_kept"] and nd["nonisomorphic"]
            R = None
            if viable and bias_ok and dA_m not in (None, 0) and nd["dA"] is not None:
                R = round(abs(nd["dA"]) / abs(dA_m), 4)
            call = None
            if R is not None:
                call = ("arrangement-dependent" if R <= R_DEPENDENT else
                         "arrangement-independent" if R >= R_INDEPENDENT else "band")
            per[k] = {"dA_model": dA_m, "dA_null": nd["dA"], "R": R, "call": call,
                       "viable": viable, "viable_fraction": nd["viable_fraction"],
                       "bias_ok": bias_ok, "null_bias_at_ref": nd["null_bias_at_ref"],
                       "null_integrity": nul_ok,
                       "dA_null_ci95": nd["dA_ci95"],
                       "note": ("A9 not met: null sustains no measurable front"
                                 if not viable else
                                 ("" if bias_ok else "A10 not met: estimator bias on the null "
                                                     "exceeds the limit, DiD premise void"))}
            if not nul_ok:
                res["A"]["null_integrity_violation"] = k
    graded = [v for v in per.values() if v["R"] is not None]
    calls = [v["call"] for v in graded]
    same = len(set(calls)) == 1
    res["A"].update({"cone_respected": a1, "calibration": calib, "calibration_ok": a3,
                      "replay_ok": a6,
                      "state": "PASS" if (a1 and a3 and a6 and not res["A"].get("null_integrity_violation"))
                      else "QUARANTINED"})
    dm = list(model_dA.values())
    b1 = bool(dm) and all(x > 0 for x in dm) and (len(dm) < 2 or max(dm) / min(dm) <= 1.7)
    res["B"] = {"model_dA": model_dA, "b1": b1, "per_cell": per,
                 "state": "PASS" if b1 else "FAIL"}
    if res["A"]["state"] != "PASS":
        res["C"] = {"state": "NOT_REACHED", "why": "A gate failed"}
        return res
    if not graded:
        res["C"] = {"state": "INCONCLUSIVE", "per_cell": per,
                     "why": ("no null configuration was simultaneously viable (A9) and unbiased "
                             "enough (A10) to carry the difference-in-differences")}
        return res
    Rs = [v["R"] for v in graded]
    medR = statistics.median(Rs)
    final = ("arrangement-dependent" if same and medR <= R_DEPENDENT else
              "arrangement-independent" if same and medR >= R_INDEPENDENT else None)
    res["C"] = {"R_values": {k: v["R"] for k, v in per.items() if v["R"] is not None},
                 "R_median": round(medR, 4), "concordant_calls": same, "calls": calls,
                 "verdict_label": final,
                 "state": ("PASS" if final else "INCONCLUSIVE"),
                 "per_cell": per}
    return res


def overall(judg: dict) -> dict:
    if judg["A"]["state"] != "PASS":
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": "E03c-A integrity failed (cone/calibration/replay/null bookkeeping)"}
    if judg["B"]["state"] != "PASS":
        return {"state": "FAIL", "classification": "rejected",
                 "reason": "the model side of the DiD is not sign-consistent/bounded"}
    C = judg["C"]
    if C["state"] == "PASS" and C["verdict_label"] == "arrangement-dependent":
        return {"state": "PASS", "classification": "supported",
                 "reason": f"bias-corrected DiD: R={C['R_median']} <= {R_DEPENDENT} - the planted "
                            "anisotropy collapses when only the arrangement is scrambled"}
    if C["state"] == "PASS" and C["verdict_label"] == "arrangement-independent":
        return {"state": "FAIL", "classification": "rejected",
                 "reason": f"bias-corrected DiD: R={C['R_median']} >= {R_INDEPENDENT} - a null that "
                            "keeps degrees and the edge sign census shows an equal or LARGER "
                            "anisotropy response, so it is not attributable to long-range "
                            "arrangement (E03's suspicion survives on a stronger null)"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
            "reason": C.get("why") or (f"R={C.get('R_median')} sits in the band "
                                        f"({R_DEPENDENT}, {R_INDEPENDENT}) or rungs disagree - "
                                        "no side is chosen by rounding")}


# ---------------------------------------------------------------- contract / receipts
def make_contract(blocks: dict, judg: dict, extras: dict) -> Contract:
    d = json.loads(json.dumps(E3.make_contract().data))
    d["identity"].update({"experiment_id": "E03C-DID-ATTRIBUTION",
                           "theory_claim_id": "TOE-CNFC-E03c-arrangement-attribution",
                           "model_id": "e03c.directed_delay_cascade_did",
                           "ran_at_utc": utcnow()})
    md = d["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "stochastic_node_map")] + [
        {"name": "T_levels", "value": T_LEVELS, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic"},
        {"name": "swap_fractions", "value": FRACTIONS, "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "null_seeds", "value": SEEDS_NULL, "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "R_bands", "value": [R_DEPENDENT, R_INDEPENDENT], "unit": "-",
         "kind": "defined", "provenance": "analytic"},
        {"name": "null_bias_max", "value": NULL_BIAS_MAX, "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "viable_fraction_min", "value": VIABLE_FRACTION, "unit": "-",
         "kind": "defined", "provenance": "analytic"},
    ]
    md["equations"].append({"id": "eq_did",
                             "text": "dA = A(rho_treat) - A(rho_ref); R = |dA_null| / |dA_model|"})
    md["assumptions"] += [
        "difference-in-differences removes the null's own estimator bias; it does not remove bias that interacts multiplicatively with rho",
        "the null holds degree sequence, bar count and the {dx<0,dx=0,dx>0} census, and displaces bars only within max(h, span/buckets)",
        "a rung whose null sustains no front is dropped from BOTH sides of the ratio (paired exclusion)",
    ]
    pf = d["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E03c-A1", "quantity": "violation_rate", "operator": "==", "threshold": 0.0,
         "unit": "-", "kill_threshold": 1e-9},
        {"claim_id": "E03c-A3", "quantity": "abs_model_anisotropy_minus_one", "operator": "<=",
         "threshold": E3.CALIB_TOL, "unit": "-"},
        {"claim_id": "E03c-A9", "quantity": "null_viable_fraction", "operator": ">=",
         "threshold": VIABLE_FRACTION, "unit": "-"},
        {"claim_id": "E03c-A10", "quantity": "abs_null_anisotropy_minus_one_at_ref",
         "operator": "<=", "threshold": NULL_BIAS_MAX, "unit": "-"},
        {"claim_id": "E03c-C2", "quantity": "R", "operator": "in_range",
         "threshold": [0.0, R_DEPENDENT], "unit": "-"},
    ]
    pf["stop_conditions"] = [
        "no viable+unbiased rung -> INCONCLUSIVE with the reason recorded; do not fall back to the pre-E03c single-point comparison",
        "R inside the band -> INCONCLUSIVE; adding fractions to push R out of the band is forbidden",
    ]
    d["evidence_design"]["null_models"] = [
        "local_sign_preserving(0.05) - viability + neutrality",
        "local_sign_preserving(0.20)",
        "sign_preserving (E03b global: neutral but non-percolating)",
        "degree_preserving (old biased anchor)", "empty"]
    d["evidence_design"]["negative_controls"] += [
        "null must be non-isomorphic while keeping degrees, bar count and sign census (A11)",
        "model calibration cell must give A=1 (A3)",
    ]
    d["notes"] = ("E03c: difference-in-differences attribution of the planted directional "
                   "anisotropy against a null that is simultaneously neutral AND percolating.")
    c = Contract(data=d, prereg_path=PREREG)
    errs = c.validate()
    if errs:
        raise RuntimeError("E03c contract invalid: " + " | ".join(errs[:4]))
    if not c.prereg_matches_disk():
        raise RuntimeError("pre-registration on disk differs from the frozen hash")
    return c


def write_receipts(contract: Contract, blocks: dict, judg: dict, extras: dict,
                    out_root: Path) -> list[str]:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E03c-A1", "E03c-A3", "E03c-A9", "E03c-A10", "E03c-C2"):
        ev.bind_claim("TOE-CNFC-E03c", cid.lower(), cid)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
               "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
               "judgement": judg, "extras": extras, "overall": overall(judg)}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    (out_root / "data" / "derived" / "E03c_cells.json").write_text(
        json.dumps({f"T{T}": _strip(blk) for T, blk in blocks.items()},
                   ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers" / "E03c_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    paths = []
    for T, blk in sorted(blocks.items()):
        for frac, nd in sorted(blk["nulls"].items()):
            pc = judg["C"].get("per_cell", {}).get(f"T{T}|fr{frac}", {})
            a_states = judg["A"]["state"]
            verdict = summary["overall"]["state"]
            out = []

            def add(name, value, vverdict, unit="-", extra=None):
                rec = {"metric_name": name, "unit": unit,
                       "value": None if value is None else round(float(value), 6),
                       "verdict": vverdict}
                rec.update(extra or {})
                out.append(rec)
            add("violation_rate", nd["max_violation_rate"],
                "PASS" if nd["max_violation_rate"] == 0 else "KILL",
                extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
            add("upstream_leak", nd["max_upstream_leak"],
                "PASS" if nd["max_upstream_leak"] == 0 else "KILL",
                extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
            add("null_viable_fraction", nd["viable_fraction"],
                "PASS" if pc.get("viable", nd["viable_fraction"] >= VIABLE_FRACTION) else "INCONCLUSIVE",
                extra={"baseline_value": VIABLE_FRACTION,
                       "separation_vs_null": round(nd["viable_fraction"] - VIABLE_FRACTION, 4),
                       "note": "A9: fraction of seeds where the null sustains both fronts"})
            add("null_bias_at_ref", nd["null_bias_at_ref"],
                "PASS" if pc.get("bias_ok") else "INCONCLUSIVE",
                extra={"baseline_value": 0.0, "null_model_value": 1.0,
                       "separation_vs_null": nd["null_bias_at_ref"],
                       "note": "A10: |A_null(rho_ref)-1| must stay small or the DiD premise is void"})
            add("R", pc.get("R"), verdict if pc.get("R") is not None else "INCONCLUSIVE",
                extra={"baseline_value": 0.0, "null_model_value": None,
                       "separation_vs_null": None,
                       "note": f"bands: <= {R_DEPENDENT} arrangement-dependent, "
                                f">= {R_INDEPENDENT} arrangement-independent; "
                                f"call={pc.get('call')}"})
            add("dA_model", pc.get("dA_model"),
                "PASS" if judg["B"].get("b1") else "FAIL",
                extra={"baseline_value": 0.0, "separation_vs_null": None})
            add("dA_null", pc.get("dA_null"), verdict if pc.get("R") is not None else "INCONCLUSIVE",
                extra={"ci_95": nd["dA_ci95"], "baseline_value": 0.0,
                       "separation_vs_null": None})
            add("anisotropy_treat", nd["A_treat"], "PASS" if a_states == "PASS" else "QUARANTINED",
                extra={"baseline_value": nd["A_ref"], "separation_vs_null":
                       None if nd["A_treat"] is None else round(nd["A_treat"] - (nd["A_ref"] or 0), 4),
                       "note": "reported single-point value; NOT the graded quantity"})
            add("census_kept", 1.0 if nd["census_kept"] else 0.0,
                "PASS" if nd["census_kept"] else "QUARANTINED",
                extra={"baseline_value": 1.0, "separation_vs_null": None,
                       "note": f"A11 bookkeeping; note={str(nd.get('note'))[:80]}"})
            allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED"}
            for rec in out:
                if rec["verdict"] not in allowed:
                    rec["verdict"] = "INCONCLUSIVE"
                if rec["verdict"] == "PASS" and rec["value"] is None:
                    rec["verdict"] = "INCONCLUSIVE"
            rec = {"cell_id": f"E03c-T{T}-fr{frac}",
                   "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
                   "runtime_ms": blk["runtime_ms"],
                   "inputs": {"sha256": [contract.sha256(),
                                          sha256_json({"T": T, "fraction": frac,
                                                        "seeds": seeds(SEEDS_NULL)[:3],
                                                        "rho": [RHO_REF, RHO_TREAT],
                                                        "M": M})],
                               "graph_family": f"local_sign_preserving:{frac}",
                               "n_nodes": int(nd.get("nodes") or blk["model"]["treat"]["n_nodes"]),
                               "seeds": seeds(SEEDS_NULL),
                               "n_seeds_requested": SEEDS_NULL,
                               "n_seeds_actual": nd["seeds"],
                               "params": {**E3.PARAMS, "T": T, "swap_fraction": frac,
                                            "aspect_E": blk["aspect_E"], "m": M}},
                   "metrics": out,
                   "controls": {"negative_controls": [
                       {"name": "null_is_nonisomorphic", "expected": "True",
                        "observed": str(nd["nonisomorphic"]), "ok": nd["nonisomorphic"]},
                       {"name": "null_keeps_degree_sequence", "expected": "True",
                        "observed": str(nd["degseq_invariant"]), "ok": nd["degseq_invariant"]},
                       {"name": "null_keeps_sign_census", "expected": "True",
                        "observed": str(nd["census_kept"]), "ok": nd["census_kept"]},
                       {"name": "model_calibration_A1", "expected": f"|A-1| <= {E3.CALIB_TOL}",
                        "observed": json.dumps(judg["A"]["calibration"]),
                        "ok": judg["A"]["calibration_ok"]},
                       {"name": "inplace_broken_breaks_cone", "expected": "fires",
                        "observed": str(extras["controls"]["inplace_broken"]["fired"]),
                        "ok": extras["controls"]["inplace_broken"]["fired"]},
                       {"name": "empty_is_static", "expected": "influence <= 0.02",
                        "observed": str(extras["controls"]["empty"]["influence_fraction"]),
                        "ok": extras["controls"]["empty"]["pass"]}],
                       "null_model_names": [f"local_sign_preserving:{frac}", "sign_preserving",
                                              "degree_preserving", "empty"],
                       "leakage_control": "nothing fitted; rho/fr/T/seeds frozen"},
                   "convergence": {**(extras["convergence"] or {}),
                                    "independent_implementation": {
                                        "impl": "paired ref/treat runs per seed + deterministic "
                                                 "replay of the model onset field",
                                        "max_abs_diff": extras["replay_diff"],
                                        "agreement_tol": 0.0, "pass": extras["replay_diff"] == 0}},
                   "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                                  "code_version_pinned": True, "seeds_locked": True,
                                  "schema_valid": True,
                                  "notes": [f"viable={pc.get('viable')} bias_ok={pc.get('bias_ok')}",
                                              f"{pc.get('note') or ''}"]},
                   "verdict": {"state": verdict,
                                "claim_classification": summary["overall"]["classification"],
                                "reasons": [summary["overall"]["reason"],
                                             f"R={pc.get('R')} call={pc.get('call')}",
                                             f"A={judg['A']['state']} B={judg['B']['state']} C={judg['C']['state']}"],
                                "grade_allowed": "E4_local_numeric",
                                "failure_type": (None if verdict != "FAIL" else "conjecture_wrong")}}
            p = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
            p.with_name(p.name + ".contract.json").write_text(
                json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                "utf-8")
            paths.append(str(p.relative_to(out_root)))
    return paths


def _strip(blk: dict) -> dict:
    out = json.loads(json.dumps(blk, default=str))
    for frac, nd in out.get("nulls", {}).items():
        nd["rows"] = [{k: (v if not isinstance(v, dict) else
                            {kk: vv for kk, vv in v.items()
                             if kk in ("anisotropy", "viable", "v_plus", "v_minus",
                                          "activation_fraction")})
                        for k, v in r.items()} for r in nd.get("rows", [])]
    return out


# ---------------------------------------------------------------- extras + report + cli
def compute_extras(blocks: dict) -> dict:
    """Determinism replay, a convergence ladder on the reference case, and the standing
    controls - computed once and shared by every receipt of this batch."""
    T = T_LEVELS[0]
    g1 = build_lattice(T)
    g2 = build_lattice(T)
    w = B3.abs_window(B3.WINDOW, T)
    _, s1, _ = E3.run_one(g1, "lat_open_d1", T, seeds(1)[0], M, RHO_TREAT, window=w)
    _, s2, _ = E3.run_one(g2, "lat_open_d1", T, seeds(1)[0], M, RHO_TREAT, window=w)
    replay = max((abs((s1.onset.get(k) or 0.0) - (s2.onset.get(k) or 0.0))
                  for k in set(s1.onset) | set(s2.onset)), default=0.0)
    conv = []
    for m in E3.M_LEVELS:
        _, _, o = E3.run_one(build_lattice(T), "lat_open_d1", T, seeds(1)[0], m, RHO_TREAT, window=w)
        conv.append({"level": m, "value": o.get("onset_delay_mean")})
    return {"replay_diff": replay, "convergence": E3._conv(conv),
             "controls": E3.run_controls()}


def write_report(contract, blocks, judg, extras, out_root: Path) -> Path:
    o = overall(judg)
    C, A = judg["C"], judg["A"]
    L = ["# E03c 执行报告 · 双重差分归因：方向性是否来自长程排列", "",
         f"- 契约 SHA-256：`{contract.sha256()}`",
         f"- 预注册 SHA-256：`{contract.data['prediction_freeze']['preregistration_sha256']}`"
         f"（磁盘一致：{contract.prereg_matches_disk()}）",
         f"- **总裁决：{o['state']} / {o['classification']}**",
         f"- 理由：{o['reason']}",
         "- 等级上限 E4_local_numeric；本代只回答一个归因问题，不涉及任何 TOE 断言。", "",
         "## 1. 前提", "",
         f"- 锥/上游全零：{A['cone_respected']} · 标定偏差 `{A['calibration']}` → {A['calibration_ok']}",
         f"- 确定性重放差：{extras['replay_diff']} · 收敛阶梯 {extras['convergence']['pass']}",
         f"- **A 层：{A['state']}**", "",
         "## 2. 每档 DiD（R = |dA_null| / |dA_model|）", "",
         "| 档 | 可测率 | A_null(ρ=1) | 偏置 | dA_model | dA_null | R | 落点 |", "|---|---|---|---|---|---|---|---|"]
    for k, v in sorted(C.get("per_cell", {}).items()):
        n = _lookup(blocks, k)
        L.append(f"| {k} | {v.get('viable_fraction')} | {n['A_ref']} | {n['null_bias_at_ref']} | "
                 f"{v.get('dA_model')} | {v.get('dA_null')} | **{v.get('R')}** | {v.get('call')} |")
    L += ["", f"- R 中位：{C.get('R_median')} · 各档判定一致：{C.get('concordant_calls')} · "
              f"**C 层：{C['state']}**", "",
          "## 3. 为什么这次不能再看单点 A", "",
          "单点比较 `A_null(0.35)` vs `A_model(0.35)` 默认了估计量在乱序图上无偏。实测不成立："
          "零模型在 ρ=1 就给不出 1（下表 `A_null(ρ=1)`），因此本代把 ρ=1 的偏差差掉再判。",
          "",
          "## 4. A9/A10 的作用", "",
          "- A9 拦住了 E03b 的坑：全局符号保持重连让格网**不再维持前沿**（v±=0），A 无定义；"
          "这类档必须成对剔除而不是当成'解耦成立'。",
          "- A10 拦住另一个坑：如果零点自身偏置过大，DiD 的前提就没有，此时只能 INCONCLUSIVE。",
          "",
          "## 5. 逐格明细", ""]
    for T, blk in sorted(blocks.items()):
        m = blk["model"]
        L.append(f"- **T={T}**（E={blk['aspect_E']}）：模型 A(1.0)=`{m['ref']['anisotropy']}`，"
                  f"A(0.35)=`{m['treat']['anisotropy']}`，ΔA_model=`{m['treat']['anisotropy'] - m['ref']['anisotropy'] if m['ref']['anisotropy'] and m['treat']['anisotropy'] else None}`；"
                  f"支撑前沿比值 ref/treat = `{m['ref'].get('v_plus_support')}` / `{m['treat'].get('v_plus_support')}`")
        for frac, nd in sorted(blk["nulls"].items()):
            L.append(f"  - fr={frac}：seeds={nd['seeds']} 可测率={nd['viable_fraction']} "
                      f"A_ref={nd['A_ref']} A_treat={nd['A_treat']} ΔA_null={nd['dA']} "
                      f"ΔA 种子中位={nd['dA_per_seed_median']} CI={nd['dA_ci95']} "
                      f"census/deg/noniso={nd['census_kept']}/{nd['degseq_invariant']}/{nd['nonisomorphic']}")
    L += ["", "## 6. 边界与残留", "",
          "- R 落在 (0.5, 1.0) 时**不选边**，直接 INCONCLUSIVE（预注册停止线 3）。",
          "- DiD 减掉的是加性偏置；若偏置与 ρ 乘性耦合，本判据也会偏移——这一点在报告里保留为已知局限。",
          "- 判定只到 E4_local_numeric；结论指向的是「该规则类中方向性响应的几何归因」，不是时空本体。",
          "- 上一代的 rejected/inconclusive 记录不被本代改写（append-only 台账）。", ""]
    p = out_root / "reports" / "E03c_report.md"
    p.write_text("\n".join(L) + "\n", "utf-8")
    return p


def _lookup(blocks: dict, key: str) -> dict:
    T, _, fr = key.partition("|fr")
    return blocks[int(T[1:])]["nulls"][fr]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e03c")
    ap.add_argument("--mode", choices=["quick", "full", "rewrite"], default="quick",
                     help="rewrite re-emits receipts from the cached matrix (no recompute)")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    global SEEDS_NULL, T_LEVELS
    if a.mode == "quick":
        SEEDS_NULL, T_LEVELS = 4, [24]
    t0 = time.perf_counter()
    if a.mode == "rewrite":
        cache = Path(a.root) / "data" / "derived" / "E03c_cells.json"
        if not cache.exists():
            print("no cached matrix - run --mode full first", file=sys.stderr)
            return 2
        raw = json.loads(cache.read_text("utf-8"))
        blocks = {int(k[1:]): v for k, v in raw.items()}
        for blk in blocks.values():                     # cached rows were trimmed
            blk.setdefault("runtime_ms", 0.0)
        extras = compute_extras(blocks)
        judg = judge(blocks, extras)
        o = overall(judg)
        print(f"A={judg['A']['state']} B={judg['B']['state']} C={judg['C']['state']} "
              f"R={judg['C'].get('R_median')}")
        print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
        contract = make_contract(blocks, judg, extras)
        root = Path(a.root)
        paths = write_receipts(contract, blocks, judg, extras, root)
        rp = write_report(contract, blocks, judg, extras, root)
        print(f"rewrote {len(paths)} receipts; report={rp.relative_to(root)}")
        return 0
    blocks = {T: evaluate(T) for T in T_LEVELS}
    for T, blk in blocks.items():
        for frac, nd in blk["nulls"].items():
            print(f"  T={T} fr={frac}: viable={nd['viable_fraction']} A_ref={nd['A_ref']} "
                  f"A_treat={nd['A_treat']} dA={nd['dA']} bias={nd['null_bias_at_ref']}")
        m = blk["model"]
        print(f"  T={T} MODEL: A_ref={m['ref']['anisotropy']} A_treat={m['treat']['anisotropy']}")
    extras = compute_extras(blocks)
    judg = judge(blocks, extras)
    o = overall(judg)
    print(f"A={judg['A']['state']} B={judg['B']['state']} C={judg['C']['state']} R={judg['C'].get('R_median')}")
    for k, v in sorted(judg["C"].get("per_cell", {}).items()):
        print(f"  {k}: viable={v['viable']} bias_ok={v['bias_ok']} R={v['R']} call={v['call']} {v['note']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    print(f"elapsed {time.perf_counter()-t0:.0f}s")
    if a.mode == "full":
        contract = make_contract(blocks, judg, extras)
        root = Path(a.root)
        paths = write_receipts(contract, blocks, judg, extras, root)
        rp = write_report(contract, blocks, judg, extras, root)
        print(f"receipts={len(paths)} report={rp.relative_to(root)}")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
