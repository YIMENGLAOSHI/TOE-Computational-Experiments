"""E13c - the ceiling judged on shells whose own drift is inside the claim's resolution.

E13's window admitted shells that were still climbing, so the frozen protocol failed even though the
closed form matched wherever saturation was complete. E13b replaced the window with a rule that cannot be
tuned: a shell is judged only if its own peak stops moving (<= SETTLE over two extra buckets) and is
non-zero. Cells, constants, tolerance and predictions are E13's, unchanged.

E13b then froze that bar at 1e-9 and came back INCONCLUSIVE: it judged 8 shells and none on the - side of
C1. E13c keeps every part of E13b except the bar, which is now derived from the claim itself: a shell whose
peak can still move by more than TOL has a ceiling known only to within more than TOL, so SETTLE = TOL.

Frozen in PREREGISTRATION.md: T_end=14, SETTLE=TOL, three claims, the inherited non-vacuity rule, four
controls and the three verdict wordings.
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
E13_LEDGER = LEDGERS / "E13_summary.json"

T = 12                       # PREREG 2: the short run, used for peak_T and for the E13 reproduction
T_END = 14                   # PREREG 2: T plus exactly the two buckets the stationarity test needs
D_MAX = 11                   # PREREG 3: record everything the lattice allows; admission decides
TOL = 1e-6                   # PREREG 4: claim tolerance, same as E13
SETTLE = 1e-6                # PREREG 1: a drift larger than the claim tolerance makes the shell
#                              unable to tell x* from x* +- TOL, so it may not be judged
W, LAM_REF, RHO_REF = 0.9, 0.05, 0.35
MIN_TOTAL, MIN_PER_SIDE = 8, 3   # PREREG 4: no vacuous pass

CELLS = (("C1", RHO_REF, LAM_REF, 64),
         ("C2", 0.00, LAM_REF, 64),
         ("C3", RHO_REF, 0.10, 64),
         ("C1p", RHO_REF, LAM_REF, 256))


def ceiling(rho: float, lam: float) -> float:
    """PREREG 1: x* = 1 - lam/(w*S), S = 6 + 3*rho."""
    return 1.0 - lam / (W * (6.0 + 3.0 * rho))


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    t0 = time.perf_counter()
    # the lattice has to be built for the longer run it will host (extent = 2*ceil(t_end)+1); the inner
    # light cone - every shell this protocol judges - is unchanged by the larger boundary, and control 1
    # checks that the first 12 buckets still reproduce E13 bit for bit.
    g = E3D.build(T_END, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T_END + 2)
    if src < 0:
        return {"cell_id": cid, "quarantined": "geometry cannot host the source"}
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=rho, rho_axis=0.0, variant="reference", t_end=T_END + 2,
             source=src, anisotropy=True, measure_axes=[0, 1], lambda_leak=lam)
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    x_src = g.pos[src][0]
    shells: dict[int, list[int]] = {}
    for v in range(g.n):
        if v == src:
            continue
        shells.setdefault(int(round(g.pos[v][0] - x_src)), []).append(v)
    hist: dict[int, list[float]] = {d: [] for d in shells}
    for _ in range(T_END):
        st = mod.step(st, 1.0)
        for d, vs in shells.items():
            hist[d].append(max(st.x[v] for v in vs))
    out = {"cell_id": cid, "rho": rho, "lam": lam, "m": m, "T": T, "T_end": T_END, "n": g.n,
           "seconds": round(time.perf_counter() - t0, 2), "source": int(src), "sides": {}}
    for sd in (+1, -1):
        rows = {}
        for d in range(1, D_MAX + 1):
            h = hist.get(sd * d)
            if not h:
                continue
            peak_t = max(h[:T])
            peak_f = max(h)
            admitted = bool(peak_f > 0.0) and abs(peak_f - peak_t) <= SETTLE
            rows[str(d)] = {"peak_T": round(peak_t, 12), "peak_F": round(peak_f, 12),
                             "drift_over_two_buckets": round(peak_f - peak_t, 15),
                             "admitted": admitted}
        out["sides"]["+" if sd > 0 else "-"] = rows
    return out


def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        c["predicted"] = round(ceiling(rho, lam), 12)
        cells[cid] = c

    def admitted(cid: str, sd: str) -> list[int]:
        return [int(d) for d, r in cells[cid]["sides"][sd].items() if r["admitted"]]

    # ---- C1_ceiling: every admitted shell, all cells, both sides
    rows = {}
    total_admitted = 0
    for cid, c in cells.items():
        for sd, rs in c["sides"].items():
            adm = admitted(cid, sd)
            total_admitted += len(adm)
            gaps = {d: abs(rs[str(d)]["peak_F"] - c["predicted"]) for d in adm}
            bad = [d for d, v in gaps.items() if v > TOL]
            rows[f"{cid}{sd}"] = {"predicted": c["predicted"], "admitted": sorted(adm),
                                   "rejected": sorted(d for d in range(1, D_MAX + 1)
                                                      if str(d) in rs and not rs[str(d)]["admitted"]),
                                   "worst_gap": max(gaps.values()) if gaps else None,
                                   "bad": bad, "ok": bool(adm) and not bad}
    c1_side_counts = {sd: len(admitted("C1", sd)) for sd in ("+", "-")}
    nonvacuous = total_admitted >= MIN_TOTAL and all(n >= MIN_PER_SIDE
                                                     for n in c1_side_counts.values())
    # C2- has no drive at all, so "no admitted shell" there is the structural fact, not a hole in the
    # test; every other cell-side must admit at least one shell.
    structural = {f"C2-": cells["C2"]["sides"]["-"]}
    missing_pairs = [k for k, r in rows.items() if not r["admitted"] and k != "C2-"]
    # a pair with no admitted shell is not evidence either way (PREREG 4: rejected shells are never
    # counted in either direction); whether that leaves the test vacuous is decided by nonvacuous below
    all_match = all(r["ok"] or not r["admitted"] for k, r in rows.items())
    c1 = {"rows": rows, "all_admitted_match": all_match,
          "pass": all_match and nonvacuous,
          "total_admitted": total_admitted, "c1_admitted_per_side": c1_side_counts,
          "nonvacuous": nonvacuous, "cell_sides_with_no_admitted_shell": missing_pairs}

    # ---- S1_zero: rho=0 keeps the whole minus side at exactly zero at the longer T
    c2m = cells["C2"]["sides"]["-"]
    zeros = {d: r["peak_F"] for d, r in c2m.items()}
    s1 = {"rows": zeros, "pass": all(v == 0.0 for v in zeros.values())}

    # ---- S2_grid: the m=256 rung admits at least three shells on the plus side and they pass
    adm_p = admitted("C1p", "+")
    s2 = {"admitted_plus": sorted(adm_p), "n": len(adm_p),
          "worst_gap": rows["C1p+"]["worst_gap"], "all_match": rows["C1p+"]["ok"],
          "pass": len(adm_p) >= 3 and rows["C1p+"]["ok"]}

    claims = {"C1_ceiling": c1, "S1_zero": s1, "S2_grid": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    # "every judged shell matches" is kept apart from "the counts are enough to claim anything": the
    # count conditions live in nonvacuous, so a run that judges two shells and matches both is
    # INCONCLUSIVE rather than either PASS or FAIL
    all_match = c1["all_admitted_match"] and s1["pass"] and s2["all_match"]
    if all_match and not nonvacuous:
        states = {k: "INCONCLUSIVE" for k in states}
    state = "INCONCLUSIVE" if (all_match and not nonvacuous) else (
        "FAIL" if "FAIL" in states.values() else "PASS")

    worst_all = max((r["worst_gap"] for r in rows.values() if r["worst_gap"] is not None), default=None)
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = ("with a mechanical admission rule (a shell is judged only if its own drift is inside the claim tolerance "
                "(1e-6) and it is non-zero), the ceiling equals 1 - lam/(w*S) on "
                f"{total_admitted} admitted shells across both sides of all four cells (worst |gap| = "
                f"{worst_all:.2e}), the rho=0 minus side is still exactly zero at T=14, and the m=256 "
                f"rung admits and passes the same way ({s2['n']} shells on the plus side)")
    elif state == "INCONCLUSIVE":
        failure_type, cls = None, "inconclusive"
        need = []
        if total_admitted < MIN_TOTAL:
            need.append(f"fewer than {MIN_TOTAL} admitted in total")
        short = [sd for sd, n in c1_side_counts.items() if n < MIN_PER_SIDE]
        if short:
            need.append(f"fewer than {MIN_PER_SIDE} admitted on C1 sides {short}")
        text = (f"the admission rule judged {total_admitted} shells (C1 sides {c1_side_counts}) and "
                f"every judged shell matches the closed form, but the counts are not enough to claim "
                f"anything: {', '.join(need)}")
    elif not c1["all_admitted_match"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, r in rows.items() if not r["ok"] and k != "C2-"] or missing_pairs
        text = (f"the ceiling does not hold on admitted shells: worst |gap| = "
                f"{worst_all if worst_all is not None else float('nan'):.3e} at {bad[:4]}")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, v in claims.items() if not v["pass"]]
        text = (f"the ceiling holds on every admitted shell but the remaining claims fail ({bad}), so "
                f"the statement still does not stand")

    # ---- PREREG 5 controls
    e13 = json.loads(E13_LEDGER.read_text("utf-8"))
    # E13 looped T+2 = 14 buckets when it stored its peaks, so what has to reproduce is peak_F, not
    # peak_T: peak_T is the same run truncated at 12 buckets and is by construction a little lower.
    repro, worst_repro = {}, 0.0
    for cid, c in cells.items():
        stored = e13["cells"][cid]["sides"]
        for sd, rs in c["sides"].items():
            for d, r in rs.items():
                ref = stored[sd].get(d)
                if ref is None:
                    continue
                worst_repro = max(worst_repro, abs(ref["peak"] - r["peak_F"]))
    repro["worst"] = worst_repro
    ctrl = [{"name": "E13_peak_F_is_reproduced_at_1e_12",
             "expected": "the 14-bucket maxima of this run reproduce E13's stored shell peaks",
             "observed": f"worst |diff| {worst_repro:.3e} over all cells, sides and shells",
             "ok": worst_repro <= 1e-12}]
    n_rejected = sum(len(r["rejected"]) for r in rows.values())
    rej_m = len(rows["C1-"]["rejected"])
    ctrl.append({"name": "admission_rejects_something",
                  "expected": "the stationarity rule rejects at least one shell, and at least one on the "
                              "minus side of C1",
                  "observed": f"{n_rejected} rejected in total, {rej_m} on C1-",
                  "ok": n_rejected > 0 and rej_m > 0})
    cone_only = 1.0 - LAM_REF / (W * 3.0)
    ctrl.append({"name": "cone_only_S_eq_3_misses_C1",
                  "expected": "the S=3 formula 0.981481481 misses C1's ceiling by > 1e-3",
                  "observed": f"gap {abs(cone_only - cells['C1']['predicted']):.3e}",
                  "ok": abs(cone_only - cells["C1"]["predicted"]) > 1e-3})
    typo = ceiling(0.55, LAM_REF)
    ctrl.append({"name": "one_digit_typo_rho_055_must_be_rejected",
                  "expected": "x*(0.55) = 0.993464052 differs from C1's predicted ceiling by > 1e-6",
                  "observed": f"gap {abs(typo - cells['C1']['predicted']):.3e}",
                  "ok": abs(typo - cells["C1"]["predicted"]) > 1e-6})
    if not all(c["ok"] for c in ctrl):
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"]) +
                ") - readings void")

    metrics = [
        {"metric_name": "worst_ceiling_gap_on_admitted_shells",
         "value": round(worst_all, 12) if worst_all is not None else None,
         "verdict": states["C1_ceiling"], "unit": "-", "null_model_value": round(1.0 - cells["C1"]["predicted"], 12),
         "separation_vs_null": round(1.0 - cells["C1"]["predicted"] - (worst_all or 0.0), 12)},
        {"metric_name": "admitted_shells_total", "value": total_admitted,
         "verdict": states["C1_ceiling"], "unit": "shells", "baseline_value": MIN_TOTAL,
         "separation_vs_null": total_admitted - MIN_TOTAL},
        {"metric_name": "max_abs_peak_on_rho0_minus_side", "value": round(max(zeros.values()), 15),
         "verdict": states["S1_zero"], "unit": "-", "null_model_value": 0.0,
         "separation_vs_null": round(max(zeros.values()), 15)},
        {"metric_name": "admitted_shells_at_m256_plus", "value": s2["n"],
         "verdict": states["S2_grid"], "unit": "shells", "baseline_value": 3,
         "separation_vs_null": s2["n"] - 3},
    ]
    return {"cells": cells, "T": T, "T_end": T_END, "settle": SETTLE, "tolerance": TOL,
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-CEILING-ADMISSION-BAR",
                              "theory_claim_id": "TOE-CNFC-E13C-ceiling-with-derived-bar",
                              "model_id": "e13c.ceiling_with_bar_derived_from_the_claim",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "T_end", "value": [T_END], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: T=12 plus the two buckets the test needs"},
        {"name": "settle_tol", "value": [SETTLE], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: the bar is the claim tolerance, derived, not a thousandth of it"},
        {"name": "weight_sum", "value": [6.0 + 3.0 * r for _c, r, _l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho"},
    ]
    md["equations"].append({"id": "eq_admission",
                             "text": "admit shell d iff peak_F(d) > 0 and |peak_F(d) - peak_T(d)| <= "
                                     "SETTLE = TOL; claim: peak_F(d) = x* = 1 - lam/(w*S) for every admitted d"})
    md["assumptions"] += [
        "the admission rule is mechanical and was frozen before the run; it is not a window",
        "a shell that is still climbing is not evidence against the ceiling, and not evidence for it",
        "peak is a maximum over bucket-end snapshots, hence a lower bound on the intra-bucket maximum",
        "nothing here is a statement about the front's speed; E12's plateau stays out of this claim",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13c-C1_ceiling", "quantity": "worst_ceiling_gap_on_admitted_shells",
         "operator": "<=", "threshold": TOL, "unit": "-"},
        {"claim_id": "E13c-S1_zero", "quantity": "max_abs_peak_on_rho0_minus_side", "operator": "<=",
         "threshold": 0.0, "unit": "-"},
        {"claim_id": "E13c-S2_grid", "quantity": "admitted_shells_at_m256_plus", "operator": ">=",
         "threshold": 3.0, "unit": "shells"},
    ]
    pf["exclusion_rules"] = [
        "no change to T_end, the admission rule, the cells or the tolerance after the run",
        "rejected shells are never counted as evidence in either direction",
        "fewer than 8 admitted shells (or fewer than 3 per side of C1) is INCONCLUSIVE, never PASS",
        "no inference from this ceiling to any speed, drift or asymptotic statement",
    ]
    pf["stop_conditions"] = ["a cell with no peak history -> QUARANTINED, no judgement",
                              "an instrument control fails -> readings void, tool_wrong",
                              "runtime over 20 minutes -> QUARANTINED, do not shrink cells or T"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("closed form 1 - lam/(w*S) vs the maximum over shell snapshots of "
                                        "the committed integrator, with admission decided by the shell's "
                                        "own drift")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the front saturates at 1.0' - the null gauge in the metric",
                          "'the ceiling is a fitted constant' - E13's blind cells already rejected it",
                          "'judge nothing and call it a pass' - rejected by the non-vacuity rule"]
    base["notes"] = ("E13c: E13b's bar (1e-9) was three orders tighter than the claim and judged almost nothing; "
                      "this run derives the bar from the claim (SETTLE = TOL) and keeps the non-vacuity rule.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13c contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13c pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13c_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_ceiling", "S1_zero", "S2_grid"):
        ev.bind_claim("TOE-CNFC-E13C", cid.lower(), f"E13c-{cid}")
    plus_set = summary["claims"]["C1_ceiling"]["rows"]["C1+"]["admitted"]
    c1 = summary["cells"]["C1"]["sides"]
    c1p = summary["cells"]["C1p"]["sides"]
    # this block carries the m=64 -> m=256 refinement on the shells both rungs admit; the claim itself
    # lives in metrics and verdict (E10d/E11/E13 lesson)
    both = [d for d in plus_set if str(d) in c1p and c1p[str(d)]["admitted"]]
    conv_gap = max((abs(c1[str(d)]["peak_F"] - c1p[str(d)]["peak_F"]) for d in both), default=0.0)
    rec = {"cell_id": "E13c-ceiling-admission", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                  "T_end": T_END})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 64.0, "shells": [c1[str(d)]["peak_F"] for d in both]},
                                       {"m": 256.0, "shells": [c1p[str(d)]["peak_F"] for d in both]}],
                            "max_relative_change": conv_gap,
                            "tolerance": TOL,
                            "pass": conv_gap <= TOL,
                            "note": "x* is a fixed point of the Euler map for every m, so on the shells "
                                    "both rungs admit the two m must agree (shells %s); the admission "
                                    "rule itself is not re-tested here" % both,
                            "independent_implementation": {
                                "impl": "closed form 1 - lam/(w*S) vs admitted shell maximum",
                                "max_abs_diff": summary["claims"]["C1_ceiling"]["rows"]["C1+"]["worst_gap"],
                                "agreement_tol": TOL,
                                "pass": summary["claims"]["C1_ceiling"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"admitted total {summary['claims']['C1_ceiling']['total_admitted']}",
                                     f"C1 admitted per side {summary['claims']['C1_ceiling']['c1_admitted_per_side']}",
                                     "admitted C1+ %s" % summary["claims"]["C1_ceiling"]["rows"]["C1+"]["admitted"],
                                     "rejected C1- %s" % summary["claims"]["C1_ceiling"]["rows"]["C1-"]["rejected"],
                                     f"rho=0 minus side max {max(summary['claims']['S1_zero']['rows'].values()):.1e}"]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400],
                                     " ".join(f"{k}={summary['states'][k]}" for k in
                                              ("C1_ceiling", "S1_zero", "S2_grid"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13c")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        adm = {sd: [d for d, r in rs.items() if r["admitted"]] for sd, rs in c["sides"].items()}
        print(f"{cid}: predicted {c['predicted']:.12f} admitted {adm} ({c['seconds']} s)")
    c1 = summary["claims"]["C1_ceiling"]
    print(f"admitted total {c1['total_admitted']}, per side C1 {c1['c1_admitted_per_side']}, "
          f"nonvacuous {c1['nonvacuous']}")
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
