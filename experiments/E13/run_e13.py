"""E13 - is the front's ceiling arithmetic?

Every shell of the advancing front tops out at the same value. The rule says why: a saturated node
solves w*S*x*(1-x) = lam*x, so x* = 1 - lam/(w*S) with S the sum of the in-neighbour weights (6 + 3*rho
for an interior node of the 3x3 block, rho being the suppression on the +axis column). This script
measures the ceiling and compares it with that formula, on two cells that were never run before.

Frozen in PREREGISTRATION.md: four cells, shells 1..6 on both sides, tolerance 1e-6, three claims, four
controls, and the verdict wording. No new fit constants; no free parameter.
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
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = ROOT / "evidence" / "ledgers"

T = 12                       # PREREG 2: frozen
D_STAR = 6                   # PREREG 3: shells 1..6 on both sides
TOL = 1e-6                   # PREREG 3: frozen tolerance
W, LAM_REF, RHO_REF = 0.9, 0.05, 0.35

# PREREG 2: frozen cells. (id, rho, lam, m)
CELLS = (("C1", RHO_REF, LAM_REF, 64),
         ("C2", 0.00, LAM_REF, 64),
         ("C3", RHO_REF, 0.10, 64),
         ("C1p", RHO_REF, LAM_REF, 256))


def ceiling(rho: float, lam: float) -> float:
    """PREREG 1: x* = 1 - lam/(w*S), S = 6 + 3*rho."""
    return 1.0 - lam / (W * (6.0 + 3.0 * rho))


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    """Peak value per shell, on both sides, from the committed dynamics."""
    t0 = time.perf_counter()
    g = E3D.build(T, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T + 2)
    if src < 0:
        return {"cell_id": cid, "quarantined": "geometry cannot host the source"}
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=rho, rho_axis=0.0, variant="reference", t_end=T + 2,
             source=src, anisotropy=True, measure_axes=[0, 1], lambda_leak=lam)
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    x_src = g.pos[src][0]
    shells: dict[int, list[int]] = {}
    for v in range(g.n):
        if v == src:
            continue
        shells.setdefault(int(round(g.pos[v][0] - x_src)), []).append(v)
    peak: dict[int, float] = {d: 0.0 for d in shells}
    seed: dict[int, float] = {}                 # first non-zero value seen in the shell (observation)
    for _ in range(T + 2):
        st = mod.step(st, 1.0)
        for d, vs in shells.items():
            vals = [st.x[v] for v in vs]
            mx = max(vals)
            if mx > peak[d]:
                peak[d] = mx
            if d not in seed:
                nz = [v for v in vals if v > 0.0]
                if nz:
                    seed[d] = min(nz)
    sides = {}
    for sd in (+1, -1):
        rows = {}
        for d in range(1, D_STAR + 1):
            rows[str(d)] = {"peak": round(peak.get(sd * d, 0.0), 12),
                            "seed_first_nonzero": round(seed.get(sd * d, 0.0), 15)}
        sides["+" if sd > 0 else "-"] = rows
    outside = {str(d): round(peak.get(d, 0.0), 12) for d in range(D_STAR + 1, 12)}
    return {"cell_id": cid, "rho": rho, "lam": lam, "m": m, "T": T, "n": g.n,
            "seconds": round(time.perf_counter() - t0, 2), "source": int(src),
            "sides": sides, "outside_window_observation": outside,
            "note": "peak is a maximum over bucket-end snapshots of the shell, so a lower bound on "
                    "the true intra-bucket maximum"}


def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        if max(v["peak"] for rows in c["sides"].values() for v in rows.values()) <= 0.0:
            return {"quarantined": f"{cid}: no non-zero shell in the frozen window"}
        c["predicted"] = round(ceiling(rho, lam), 12)
        for sd, rows in c["sides"].items():
            gap = max(abs(v["peak"] - ceiling(rho, lam)) for v in rows.values())
            c.setdefault("worst_gap", {})[sd] = gap
        cells[cid] = c

    # ---- C1_ceiling: every shell in the window, every cell, both sides
    rows = {}
    for cid, c in cells.items():
        for sd, rows_sd in c["sides"].items():
            bad = [d for d, v in rows_sd.items() if abs(v["peak"] - c["predicted"]) > TOL]
            rows[f"{cid}{sd}"] = {"predicted": c["predicted"], "worst_gap": c["worst_gap"][sd],
                                   "bad_shells": bad, "ok": not bad}
    c1 = {"rows": rows, "pass": all(r["ok"] for r in rows.values())}

    # ---- S1_grid: the ceiling survives substep refinement (m=64 -> 256), both sides
    s1_rows = {}
    for sd in ("+", "-"):
        a = cells["C1"]["sides"][sd]
        b = cells["C1p"]["sides"][sd]
        per_d = {d: abs(a[d]["peak"] - b[d]["peak"]) for d in a}
        s1_rows[sd] = {"per_d": {k: round(v, 12) for k, v in per_d.items()},
                        "worst": max(per_d.values()),
                        # the refinement itself, kept apart from the claim: the gatekeeper's
                        # convergence block may only carry what was actually refined (E10d/E11 lesson)
                        "refinement_ok": max(per_d.values()) <= TOL,
                        "ok": max(per_d.values()) <= TOL
                              and rows[f"C1p{sd}"]["ok"] and rows[f"C1{sd}"]["ok"]}
    s1 = {"rows": s1_rows, "pass": all(r["ok"] for r in s1_rows.values()),
          "worst": max(r["worst"] for r in s1_rows.values()),
          "refinement_pass": all(r["refinement_ok"] for r in s1_rows.values())}

    # ---- S2_transfer: the formula lands on the two cells never run, and C1's number does not
    s2_rows = {}
    for cid in ("C2", "C3"):
        other = abs(cells[cid]["predicted"] - ceiling(RHO_REF, LAM_REF))
        for sd in ("+", "-"):
            worst = cells[cid]["worst_gap"][sd]
            s2_rows[f"{cid}{sd}"] = {"predicted": cells[cid]["predicted"], "worst_gap": worst,
                                      "c1_value_gap": other,
                                      "ok": worst <= TOL and other > 1e-3}
    s2 = {"rows": s2_rows, "pass": all(r["ok"] for r in s2_rows.values())}

    claims = {"C1_ceiling": c1, "S1_grid": s1, "S2_transfer": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    state = "FAIL" if "FAIL" in states.values() else "PASS"

    worst_all = max(r["worst_gap"] for r in c1["rows"].values())
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = ("the front's ceiling is arithmetic: the maximum each shell attains equals "
                "1 - lam/(w*S), S = 6 + 3*rho, at every shell in 1..6 on both sides of all four cells "
                f"(worst |gap| = {worst_all:.2e}), including two cells never run before (rho=0, "
                f"lambda=0.10), and it survives substep refinement to m=256 (worst |gap| = {s1['worst']:.2e})")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, r in c1["rows"].items() if not r["ok"]]
        text = ("the ceiling is not 1 - lam/(w*S): "
                f"worst |gap| = {worst_all:.3e} at {bad[:4]}, so the saturation value is not booked "
                "arithmetic and the analytic object for section 5 has to be sought elsewhere")
    if not c1["pass"] or not s1["pass"] or not s2["pass"]:
        # instrument controls can still void the reading; checked below and reported in the receipt
        pass

    # ---- PREREG 5 controls
    ctrl = []
    cone_only = 1.0 - LAM_REF / (W * 3.0)
    gap_cone = abs(cone_only - cells["C1"]["predicted"])
    ctrl.append({"name": "cone_only_S_eq_3_must_not_match_C1",
                 "expected": "S=3 formula 0.981481481 differs from the measured ceiling by > 1e-3",
                 "observed": f"gap {gap_cone:.3e}", "ok": gap_cone > 1e-3})
    gap_null = abs(1.0 - cells["C1"]["predicted"])
    ctrl.append({"name": "no_saturation_null_x_eq_1_must_not_match_C1",
                 "expected": "|1 - x*| > 1e-3 for C1",
                 "observed": f"gap {gap_null:.3e}", "ok": gap_null > 1e-3})
    rho_blind = 1.0 - LAM_REF / (W * 6.0)
    ok_c2 = abs(rho_blind - cells["C2"]["predicted"]) <= 1e-12
    ok_others = all(abs(rho_blind - cells[c]["predicted"]) > 1e-3 for c in ("C1", "C3"))
    ctrl.append({"name": "rho_blind_S_eq_6_matches_C2_only",
                 "expected": "the S=6 formula reproduces C2 exactly and misses C1 and C3 by > 1e-3",
                 "observed": f"C2 gap {abs(rho_blind - cells['C2']['predicted']):.1e}; "
                             f"C1 {abs(rho_blind - cells['C1']['predicted']):.3e}; "
                             f"C3 {abs(rho_blind - cells['C3']['predicted']):.3e}",
                 "ok": ok_c2 and ok_others})
    typo = ceiling(0.55, LAM_REF)
    ctrl.append({"name": "one_digit_typo_rho_055_must_be_rejected_for_C1",
                 "expected": "x*(0.55) = 0.993464052 differs from C1's measured ceiling by > 1e-6",
                 "observed": f"gap {abs(typo - cells['C1']['sides']['+'][str(3)]['peak']):.3e}",
                 "ok": abs(typo - cells["C1"]["sides"]["+"][str(3)]["peak"]) > 1e-6})
    controls_ok = all(c["ok"] for c in ctrl)
    if not controls_ok:                       # PREREG 4: instrument failure voids the reading
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" +
                ", ".join(c["name"] for c in ctrl if not c["ok"]) + ") - readings void")

    metrics = [
        {"metric_name": "worst_ceiling_gap_vs_closed_form", "value": round(worst_all, 12),
         "verdict": states["C1_ceiling"], "unit": "-", "null_model_value": round(gap_null, 12),
         "separation_vs_null": round(gap_null - worst_all, 12)},
        {"metric_name": "worst_gap_between_m64_and_m256_ceiling", "value": round(s1["worst"], 12),
         "verdict": states["S1_grid"], "unit": "-", "baseline_value": TOL,
         "separation_vs_null": round(TOL - s1["worst"], 12),
         "gain_vs_baseline_pct": round(100.0 * (1.0 - s1["worst"] / TOL), 6)},
        {"metric_name": "min_distance_between_C1_value_and_blind_cell", "value": round(
            min(abs(cells[c]["predicted"] - cells["C1"]["predicted"]) for c in ("C2", "C3")), 12),
         "verdict": states["S2_transfer"], "unit": "-", "baseline_value": 1e-3,
         "separation_vs_null": round(min(abs(cells[c]["predicted"] - cells["C1"]["predicted"])
                                         for c in ("C2", "C3")) - 1e-3, 12)},
    ]

    settling_gap = max(abs(cells["C1"]["sides"][sd][str(d)]["peak"]
                           - cells["C1p"]["sides"][sd][str(d)]["peak"])
                       for sd in ("+", "-") for d in (4, 5, 6))
    return {"cells": cells, "window": [1, D_STAR], "tolerance": TOL,
            "diagnostics": {"rung_disagreement_on_settling_shells_4_to_6": round(settling_gap, 12),
                             "note": "reported, not judged: these shells have not finished settling, so "
                                     "the two rungs are not expected to agree there yet"},
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-FRONT-CEILING",
                              "theory_claim_id": "TOE-CNFC-E13-front-ceiling-is-arithmetic",
                              "model_id": "e13.ceiling_from_neighbour_weight_sum",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "shell_window", "value": [1, D_STAR], "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 3: shells 1..6, admitted by d+2 <= 2T/3"},
        {"name": "weight_sum", "value": [6.0 + 3.0 * r for _c, r, _l, _m in CELLS],
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho"},
        {"name": "rho_cells", "value": [r for _c, r, _l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic", "source": "PREREG 2: 0.35/0.00/0.35/0.35"},
        {"name": "lambda_cells", "value": [l for _c, _r, l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic", "source": "PREREG 2: 0.05/0.05/0.10/0.05"},
    ]
    md["equations"].append({"id": "eq_ceiling",
                             "text": "x* = 1 - lambda/(w*S) with S = 6 + 3*rho; claim: max over t of "
                                     "x_shell(d,t) equals x* for every shell d in the frozen window"})
    md["assumptions"] += [
        "the ceiling is read as a maximum over bucket-end snapshots, hence a lower bound on the "
        "intra-bucket maximum; a shell that has not finished climbing is outside the window",
        "S = 6 + 3*rho assumes the interior in-degree of the committed 3x3 block (9) and the weight "
        "rule f = rho for neighbours to the right on the suppressed axis",
        "x* is a fixed point of the Euler map as well, so the integration scheme does not move it",
        "nothing here is a statement about the front's speed; E12's plateau stays out of this claim",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13-C1_ceiling", "quantity": "worst_ceiling_gap_vs_closed_form", "operator": "<=",
         "threshold": TOL, "unit": "-"},
        {"claim_id": "E13-S1_grid", "quantity": "worst_gap_between_m64_and_m256_ceiling",
         "operator": "<=", "threshold": TOL, "unit": "-"},
        {"claim_id": "E13-S2_transfer", "quantity": "min_distance_between_C1_value_and_blind_cell",
         "operator": ">", "threshold": 1e-3, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "no cell, window, tolerance or prediction may change after the run",
        "shells 7..11 stay outside the window even if they happen to match",
        "no inference from this ceiling to any speed, drift or asymptotic statement",
    ]
    pf["stop_conditions"] = ["a cell with no non-zero shell in the window -> QUARANTINED, no judgement",
                              "any instrument control fails -> readings void, tool_wrong"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("closed form from the weight sum vs the maximum over shell "
                                        "snapshots of the committed integrator")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the front saturates at 1.0' - rejected by the no-saturation null control",
                          "'the ceiling is a fitted constant' - rejected by S2_transfer"]
    base["notes"] = ("E13: every shell of the front tops out at the same value; is that value the "
                      "fixed point 1 - lambda/(w*S) of the rule, or a fitted number?")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13 contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13 pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_ceiling", "S1_grid", "S2_transfer"):
        ev.bind_claim("TOE-CNFC-E13", cid.lower(), f"E13-{cid}")
    c1 = summary["cells"]["C1"]["sides"]["+"]
    c1p = summary["cells"]["C1p"]["sides"]["+"]
    # The convergence block may only carry a statement that was actually refined, and that statement
    # has to be about the integrator rather than about the claim (E10d/E11 lesson). x* is a fixed point
    # of the Euler map for every m, so on shells that have finished saturating the two rungs must agree
    # to round-off. Shells 1..3 are saturated in every cell (their first-bucket seed is 0.08 or larger,
    # so the ceiling is reached inside that bucket); shells 4..6 are still in the settling band, and
    # their rung disagreement is reported as a metric instead of being folded in here.
    conv_d = (1, 2, 3)
    conv_gap = max(abs(c1[str(d)]["peak"] - c1p[str(d)]["peak"]) for d in conv_d)
    rec = {"cell_id": "E13-front-ceiling", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS]})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           # the convergence block carries the substep refinement of the ceiling, which is a real
           # convergence statement; the closed-form match lives in metrics and verdict.
           "convergence": {"levels": [{"m": 64.0, "shells": [c1[str(d)]["peak"] for d in conv_d]},
                                       {"m": 256.0, "shells": [c1p[str(d)]["peak"] for d in conv_d]}],
                            "max_relative_change": conv_gap,
                            "tolerance": TOL,
                            "pass": conv_gap <= TOL,
                            "note": "the ceiling is a fixed point of the Euler map, so refining the "
                                    "substep must not move it; this records that it does not",
                            "independent_implementation": {
                                "impl": "closed form 1 - lambda/(w*S) vs measured shell maximum",
                                "max_abs_diff": max(r["worst_gap"] for r in
                                                     summary["claims"]["C1_ceiling"]["rows"].values()),
                                "agreement_tol": TOL,
                                "pass": summary["claims"]["C1_ceiling"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"predicted C1 {summary['cells']['C1']['predicted']:.12f}",
                                     f"measured C1+ {[c1[str(d)]['peak'] for d in range(1, 4)]}",
                                     f"predicted C2 {summary['cells']['C2']['predicted']:.12f}",
                                     f"measured C2+ {[summary['cells']['C2']['sides']['+'][str(d)]['peak'] for d in range(1, 4)]}",
                                     f"predicted C3 {summary['cells']['C3']['predicted']:.12f}",
                                     f"measured C3+ {[summary['cells']['C3']['sides']['+'][str(d)]['peak'] for d in range(1, 4)]}",
                                     "rung disagreement on shells 4..6: %.3e (not judged; they are "
                                     "still settling)" % summary["diagnostics"]["rung_disagreement_on_settling_shells_4_to_6"]]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400],
                                     " ".join(f"{k}={summary['states'][k]}" for k in
                                              ("C1_ceiling", "S1_grid", "S2_transfer"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        print(f"{cid}: rho={c['rho']} lam={c['lam']} m={c['m']} predicted={c['predicted']:.12f} "
              f"gap+={c['worst_gap']['+']:.3e} gap-={c['worst_gap']['-']:.3e} ({c['seconds']} s)")
    print(" ".join(f"{k} {summary['states'][k]}" for k in summary["states"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:340])
    print("controls:", ", ".join(("ok" if c["ok"] else "FAILED") for c in summary["controls"]))
    if a.mode == "quick":
        return 0
    paths = emit(summary)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
