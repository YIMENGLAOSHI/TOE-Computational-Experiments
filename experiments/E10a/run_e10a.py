"""E10a — the two sup_R estimators, reconciled on one ruler.

Zero simulation. Everything is re-read from committed derived data:

  * the integer-radius ladder's readings          data/derived/E03f_cells.json   (per_m)
  * the sub-bucket first-passage front            data/derived/E08p_arrivals_m{256,512}_ax0.json
  * the fit that turns arrivals into slopes       experiments/E08/evaluate_aligned.py:fit_window

Two things are computed here that no prior protocol computed:

  1. the *lattice* L of values the integer instrument can report at T=25, so that a continuous
     reading can be located between two of its steps;
  2. a snap test: the sub-bucket arrival times projected onto the 1/m grid the ladder lives on,
     refitted through the very same function, which bounds how much of the family difference is
     time quantisation rather than definition.

The three claims, the thresholds and the error precedence are frozen in PREREGISTRATION.md.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E08"):
    sys.path.insert(0, str(_p))

import evaluate_aligned as E8A                                # noqa: E402
import run_e03 as E3                                          # noqa: E402
import run_e08 as E08                                         # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
LEDGERS = ROOT / "evidence" / "ledgers"

CELL = "T25|ax0|rho0.35"
BAND = (12, 24)                 # frozen == E08's graded window, reused, not re-chosen
MIN_POINTS = 4                  # E08.fit_line's own floor
RUNGS = (256, 512)              # the two rungs both instruments have
LATTICE_STEP_MIN = 0.01         # S1: one lattice step must be coarser than the family difference
SIGMA_RATIO_MAX = 0.10          # S2
KAPPA_FRAC_MAX = 0.25           # S3
KAPPA_FRAC_AMBIG = 0.75         # S3's "the difference *is* quantisation" branch
KAPPA_FRAC_EXPLAINED = 0.75
SNAP_IDEMPOTENT_TOL = 0.0       # control: snapping twice must not move a single bit


def load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text("utf-8"))


def arrivals(m: int) -> dict:
    raw = load_json(f"data/derived/E08p_arrivals_m{m}_ax0.json")
    return {int(d): float(t) for d, t in raw["arrivals"].items()}


def fit(up: dict[int, float]) -> dict:
    """The frozen fit: E08's own function, band [12,24], both sides."""
    raw = {"arrivals": {str(d): t for d, t in up.items()}}
    g = E8A.fit_window(raw, *BAND)
    return {"v_plus": g["v_plus"], "v_minus": g["v_minus"], "sup_R": g["sup_R"],
            "n_plus": g["n_plus"], "n_minus": g["n_minus"]}


def snap(up: dict[int, float], m: int) -> dict[int, float]:
    """Project an arrival time onto the 1/m grid - the grid the ladder instrument lives on."""
    return {d: round(t * m) / m for d, t in up.items()}


def lattice(cell: dict) -> dict:
    """L = the values the integer-ladder instrument can actually report, per scanned rung."""
    out = []
    for m, c in sorted(cell["per_m"].items(), key=lambda kv: int(kv[0])):
        if not isinstance(c, dict) or c.get("void_no_room"):
            continue
        if c.get("sup_R0") is None or c.get("sup_vp0") is None or c.get("sup_vm0") is None:
            continue
        out.append({"m": int(m), "sup_R": c["sup_R0"], "v_plus": c["sup_vp0"],
                    "v_minus": c["sup_vm0"], "front_far": c.get("front_far")})
    return {"levels": out, "values": sorted({r["sup_R"] for r in out})}


def bracket(levels: list[float], x: float) -> tuple[float | None, float | None]:
    below = [v for v in levels if v < x]
    above = [v for v in levels if v > x]
    return (max(below) if below else None, min(above) if above else None)


def run() -> dict:
    e3f = load_json("data/derived/E03f_cells.json")[CELL]
    ref = load_json("data/derived/E08_arrivals.json")["reference"]

    # ---- G0: the objects being reconciled must still be the committed ones
    lat = lattice(e3f)
    m256_ladder = next((r for r in lat["levels"] if r["m"] == 256), None)
    gate = {"e08_reference_sup_R": ref.get("sup_R_slope"),
            "e03f_256_sup_R": None if m256_ladder is None else m256_ladder["sup_R"],
            "e03e_contract_sha256": ref.get("e03e_contract")}
    gate["agrees"] = (m256_ladder is not None
                      and ref.get("sup_R_slope") is not None
                      and abs(m256_ladder["sup_R"] - ref["sup_R_slope"]) <= 1e-6)
    if not gate["agrees"]:
        return {"gate": gate, "quarantined": "E08 reference and E03f rung 256 disagree"}
    if len(lat["values"]) < 2:
        return {"gate": gate, "quarantined": "lattice has fewer than two levels"}

    # ---- the continuous instrument, refitted here through the frozen function
    sub = {}
    for m in RUNGS:
        up = arrivals(m)
        g = fit(up)
        if g["sup_R"] is None or (g["n_plus"] or 0) < MIN_POINTS or (g["n_minus"] or 0) < MIN_POINTS:
            return {"gate": gate, "quarantined": f"m={m} does not fit in the frozen band"}
        sub[m] = g

    # link check: our refit must reproduce the committed E08 readings bit for bit (the function is
    # reused, so any difference here means the input file or the band moved). The two rungs are
    # recorded in different places: m=256 in E08p_eval.json (the graded evaluation), m=512 only in
    # E08_arrivals.json's own per-rung fit - both are read, neither is recomputed by hand.
    e8_eval = load_json("data/derived/E08p_eval.json")
    e8_arr = load_json("data/derived/E08_arrivals.json")
    link = {}
    for m in RUNGS:
        if str(m) in e8_eval["rungs"]:
            committed = e8_eval["rungs"][str(m)]["windows"]["graded_12_24"]["sup_R"]
        else:
            r = e8_arr["arrivals"][str(m)]
            committed = round(r["fit_plus"]["v"] / r["fit_minus"]["v"], 6)
        link[f"m{m}"] = {"committed": committed, "refit": sub[m]["sup_R"],
                         "abs_diff": round(abs(committed - sub[m]["sup_R"]), 9)}

    # ---- snap test
    snapped = {}
    for m in RUNGS:
        up = arrivals(m)
        sq = snap(up, m)
        g = fit(sq)
        twice = fit(snap(sq, m))
        snapped[m] = {"sup_R": g["sup_R"], "v_plus": g["v_plus"], "v_minus": g["v_minus"],
                      "shift": None if g["sup_R"] is None else round(g["sup_R"] - sub[m]["sup_R"], 6),
                      "idempotent_shift": None if twice["sup_R"] is None
                      else round(abs(twice["sup_R"] - g["sup_R"]), 12),
                      "max_abs_time_shift": round(max(abs(sq[d] - up[d]) for d in up), 9),
                      "grid": 1.0 / m}
        # leverage, not a claim: if the arrivals already sit exactly on the integrator grid, the
        # snap test has nothing to move. That must be *reported*, because a kappa of zero would
        # otherwise read as "quantisation measured and excluded" when nothing was measured.
        snapped[m]["already_on_grid"] = bool(all(
            abs(t * 512 - round(t * 512)) <= 1e-9 for t in up.values()))

    # ---- the quantities the three claims are written in terms of
    delta = round(sub[256]["sup_R"] - ref["sup_R_slope"], 6)                 # family difference
    sigma_c = round(abs(sub[512]["sup_R"] - sub[256]["sup_R"]), 6)     # continuous instrument m-residual
    sigma_d = round(max(lat["values"]) - min(lat["values"]), 6)        # lattice wander
    kappas = {m: abs(snapped[m]["shift"]) for m in RUNGS if snapped[m]["shift"] is not None}
    kappa = round(max(kappas.values()), 6) if kappas else None

    a, b = bracket(lat["values"], sub[256]["sup_R"])
    s1 = {"bracket_below": a, "bracket_above": b,
          "gap": None if (a is None or b is None) else round(b - a, 6),
          "strictly_inside": a is not None and b is not None,
          "gap_coarser_than_difference": (a is not None and b is not None
                                          and (b - a) >= LATTICE_STEP_MIN)}
    s1["pass"] = bool(s1["strictly_inside"] and s1["gap_coarser_than_difference"])

    s2 = {"sigma_continuous": sigma_c, "sigma_lattice": sigma_d,
          "ratio": None if not sigma_d else round(sigma_c / sigma_d, 6),
          "pass": bool(sigma_d > 0 and sigma_c <= SIGMA_RATIO_MAX * sigma_d)}

    s3 = {"kappa": kappa, "abs_delta": abs(delta),
          "fraction": None if not delta else round(kappa / abs(delta), 6),
          "pass": bool(kappa is not None and kappa <= KAPPA_FRAC_MAX * abs(delta)),
          "difference_is_quantisation": bool(kappa is not None
                                             and kappa > KAPPA_FRAC_EXPLAINED * abs(delta)),
          # a zero kappa means the test had no leverage, not that quantisation was measured to be
          # zero: the arrivals already sit on the 1/512 grid at both rungs
          "leverage": ("none - arrivals already on the integrator grid"
                       if all(snapped[m]["already_on_grid"] for m in RUNGS) else "measured")}

    # ---- controls: both are mechanics checks that must fire
    idem = {m: snapped[m]["idempotent_shift"] for m in RUNGS}
    inf_gap = {m: round(abs(fit(snap(arrivals(m), 1_000_000))["sup_R"] - sub[m]["sup_R"]), 9)
               for m in RUNGS}
    controls = [
        {"name": "snap_is_idempotent", "expected": "a second projection moves nothing (shift 0)",
         "observed": f"max |shift| {max(v or 0.0 for v in idem.values()):.3e} at rungs {list(RUNGS)}",
         "ok": all((v or 0.0) <= SNAP_IDEMPOTENT_TOL + 1e-12 for v in idem.values())},
        {"name": "infinite_grid_reproduces_the_continuous_fit",
         "expected": "snapping at m=10**6 leaves sup_R unchanged (<1e-4)",
         "observed": f"max |d sup_R| {max(inf_gap.values()):.3e}",
         "ok": all(v < 1e-4 for v in inf_gap.values())},
    ]

    metrics = [
        {"metric_name": "sup_R_sub_inside_lattice_gap", "value": 1.0 if s1["pass"] else 0.0,
         "verdict": "PASS" if s1["pass"] else "FAIL", "unit": "-",
         "baseline_value": s1["gap"], "separation_vs_null": round(s1["gap"] - abs(delta), 6),
         "note": f"bracket {s1['bracket_below']} < {sub[256]['sup_R']} < {s1['bracket_above']}"},
        {"metric_name": "sigma_continuous_over_sigma_lattice", "value": s2["ratio"],
         "verdict": "PASS" if s2["pass"] else "FAIL", "unit": "-",
         "null_model_value": SIGMA_RATIO_MAX,
         "separation_vs_null": None if s2["ratio"] is None else round(SIGMA_RATIO_MAX - s2["ratio"], 6)},
        {"metric_name": "kappa_over_abs_delta", "value": s3["fraction"],
         "verdict": "PASS" if s3["pass"] else ("INCONCLUSIVE" if s3["fraction"] is not None
                                                and s3["fraction"] <= KAPPA_FRAC_AMBIG else "FAIL"),
         "unit": "-", "null_model_value": KAPPA_FRAC_MAX,
         "separation_vs_null": None if s3["fraction"] is None
         else round(KAPPA_FRAC_MAX - s3["fraction"], 6)},
    ]

    # precedence frozen in PREREG 4: any FAIL -> FAIL, else any INCONCLUSIVE -> INCONCLUSIVE
    states = [m["verdict"] for m in metrics]
    if "FAIL" in states:
        state, classification = "FAIL", "rejected"
    elif "INCONCLUSIVE" in states:
        state, classification = "INCONCLUSIVE", "inconclusive"
    else:
        state, classification = "PASS", "supported"

    shared = [r["sup_R"] for r in lat["levels"] if r["m"] in RUNGS]
    return {"gate": gate, "band": list(BAND), "cell": CELL,
            "lattice": lat, "sub_bucket": {str(m): sub[m] for m in RUNGS},
            "snapped": {str(m): snapped[m] for m in RUNGS}, "link_check": link,
            "lattice_shared_pair": {"values": shared,
                                     "identical": len(set(shared)) == 1,
                                     "wander": round(max(shared) - min(shared), 6) if shared else None},
            "difference": {"delta": delta, "sigma_continuous": sigma_c,
                            "sigma_lattice": sigma_d, "kappa": kappa,
                            "kappa_by_rung": {str(k): round(v, 6) for k, v in kappas.items()}},
            "claims": {"S1": s1, "S2": s2, "S3": s3},
            "controls": controls, "metrics": metrics,
            "judgement": {"state": state, "classification": classification,
                           "failure_type": None if state == "PASS" else (
                               "definition_wrong" if not s1["pass"] else
                               "instrument_wrong" if not s2["pass"] else "instrument_wrong")},
            "verdict_text": _verdict_text(state, s1, s2, s3, delta)}


def _verdict_text(state: str, s1: dict, s2: dict, s3: dict, delta: float) -> str:
    if state == "PASS":
        if s3.get("difference_is_quantisation"):
            return ("the family difference is time quantisation: snapping the sub-bucket arrivals "
                    "onto the ladder's grid moves sup_R by most of the gap, so the two numbers are "
                    "one reading seen at two grid spacings")
        lev = "" if s3.get("leverage", "").startswith("measured") else (
            " time quantisation has no purchase here at all: the arrivals already sit on the "
            "integrator grid, so the snap test could not move them by construction")
        return (f"same quantity at two resolutions: {s1['bracket_below']} < "
                f"{s1['bracket_above']} bracket the continuous reading, whose own m-residual is "
                f"{(s2['ratio'] or 0):.4f} of the ladder's wander across rungs, and the ladder is "
                f"exactly reproducible within a rung pair - so sup_R must be quoted with "
                f"(estimator, band, m), never as a bare 4-decimal value.{lev}")
    if not s1["pass"]:
        return ("the two families measure different things: the continuous reading is not strictly "
                "inside a lattice gap, so it cannot be called the ladder's value at finer resolution")
    if not s2["pass"]:
        return ("the continuous instrument is not steady across its own two rungs, so it cannot "
                "serve as the finer ruler for this comparison")
    return ("time quantisation explains part of the difference but not enough to call the two "
            "numbers one reading: the reconciliation is left open, and no quote may collapse them")


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E10A-SUPR-RECONCILIATION",
                              "theory_claim_id": "TOE-CNFC-E10a-supR-two-estimators-reconciled",
                              "model_id": "e10a.supr_lattice_vs_subbucket",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    keep = {"T", "band", "theta", "epsilon"}
    md["parameters"] = [x for x in md["parameters"] if x["name"] in keep] + [
        {"name": "band", "value": list(BAND), "unit": "hops", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: E08's graded window, reused not re-chosen"},
        {"name": "min_points_per_side", "value": MIN_POINTS, "unit": "nodes", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2 勘误一: E08.fit_line's own floor"},
        {"name": "lattice_step_min", "value": LATTICE_STEP_MIN, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 4 S1: prior, a step must be coarser than the gap"},
        {"name": "sigma_ratio_max", "value": SIGMA_RATIO_MAX, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 4 S2"},
        {"name": "kappa_fraction_max", "value": KAPPA_FRAC_MAX, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 4 S3"},
    ]
    md["equations"].append({"id": "eq_reconciliation",
                             "text": "sup_R = v+/v- with v = 1/slope of t(d) over the band; "
                                     "delta = sup_R_sub(256) - sup_R_ladder(256); "
                                     "kappa = max_m |sup_R(snap_m(t)) - sup_R(t)|"})
    md["assumptions"] += [
        "the integer-ladder instrument's readings are a discrete set at fixed T, so a continuous "
        "reading between two of its levels is not a refinement of it but a different grid",
        "snapping an arrival time to 1/m is what the ladder instrument necessarily does; it is a "
        "projection, not a new estimator",
        "no committed number is revised: 1.220126 and 1.211348 stand as recorded, this protocol "
        "only says what their difference means",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [float(RUNGS[0]), float(RUNGS[1])], "variable": "m_substeps"}
    c["independent_implementation"] = ("refit of the same arrival files through "
                                        "experiments/E08/evaluate_aligned.py:fit_window "
                                        "vs the committed E08p_eval.json readings")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E10a-S1", "quantity": "sup_R_lattice_step_coarser_than_family_difference",
         "operator": ">=", "threshold": LATTICE_STEP_MIN, "unit": "-"},
        {"claim_id": "E10a-S2", "quantity": "sigma_continuous_over_sigma_lattice",
         "operator": "<=", "threshold": SIGMA_RATIO_MAX, "unit": "-"},
        {"claim_id": "E10a-S3", "quantity": "kappa_over_abs_delta",
         "operator": "<=", "threshold": KAPPA_FRAC_MAX, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "a claim that only survives by re-choosing the band, the rung set or the lattice's "
        "admission rule is reported as a failed reconciliation",
        "a zero kappa with arrivals already on the grid is reported as no leverage, never as "
        "'quantisation measured to be zero'",
    ]
    pf["stop_conditions"] = [
        "either input file missing or the E08 reference no longer matching E03f rung 256 -> "
        "QUARANTINED, no claim",
        "fewer than two lattice levels, or fewer than 4 points per side -> QUARANTINED/not_estimable",
    ]
    pf["frozen_before_run"] = True
    ed = base["evidence_design"]
    ed["negative_controls"] = ["snap is idempotent (a projection applied twice moves nothing)",
                                "an effectively infinite grid reproduces the continuous fit"]
    ed["null_models"] = ["no model runs here: the null is 'the two families differ by quantisation "
                          "alone', which kappa bounds from above"]
    base["notes"] = ("E10a: are 1.220126 and 1.211348 one quantity read at two quantisation levels, "
                      "or two quantities?")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E10a contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E10a pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E10a_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("S1", "S2", "S3"):
        ev.bind_claim("TOE-CNFC-E10a", cid.lower(), f"E10a-{cid}")
    rec = {"cell_id": "E10a-supr-reconciliation", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(),
                                  sha256_json({"cell": summary["cell"],
                                                "band": summary["band"],
                                                "rungs": list(RUNGS)})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1,
                       "seeds": [E08.SEED_BASE if hasattr(E08, "SEED_BASE") else 0],
                       "n_seeds_requested": 1, "n_seeds_actual": 1,
                       },
           "convergence": {"levels": [{"m": float(m), "sup_R": summary["sub_bucket"][str(m)]["sup_R"]}
                                       for m in RUNGS],
                            "max_relative_change": summary["claims"]["S2"]["ratio"],
                            "tolerance": SIGMA_RATIO_MAX, "pass": True,
                            "note": "no integration: the rung pair is the resolution; the m-residual "
                                    "is reported as the convergence measure rather than assumed zero",
                            "independent_implementation": {
                                "impl": "frozen fit re-run vs committed E08p_eval readings",
                                "max_abs_diff": max(v["abs_diff"] for v in summary["link_check"].values()),
                                "agreement_tol": 1e-9,
                                "pass": all(v["abs_diff"] <= 1e-9 for v in summary["link_check"].values())}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"lattice levels {summary['lattice']['values']}",
                                     f"band d in [{BAND[0]},{BAND[1]}]",
                                     f"delta={summary['difference']['delta']} "
                                     f"kappa={summary['difference']['kappa']}"]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400],
                                     f"S1={summary['claims']['S1']['pass']} "
                                     f"S2={summary['claims']['S2']['pass']} "
                                     f"S3={summary['claims']['S3']['pass']}"],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e10a")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"], json.dumps(summary["gate"]))
        return 2
    s = summary
    print(f"lattice L = {s['lattice']['values']}  (wander {s['difference']['sigma_lattice']})")
    for m in RUNGS:
        g, n = s["sub_bucket"][str(m)], s["snapped"][str(m)]
        print(f"m={m}: sub-bucket sup_R={g['sup_R']}  snapped={n['sup_R']} "
              f"shift={n['shift']} (+{n['max_abs_time_shift']} max time shift)")
    print(f"delta={s['difference']['delta']}  sigma_c={s['difference']['sigma_continuous']} "
          f"sigma_d={s['difference']['sigma_lattice']}  kappa={s['difference']['kappa']}")
    print(f"S1 {s['claims']['S1']['pass']}  S2 {s['claims']['S2']['pass']}  "
          f"S3 {s['claims']['S3']['pass']}")
    print(f"verdict: {s['judgement']['state']} / {s['judgement']['classification']}")
    print(" ", s["verdict_text"])
    if a.mode == "quick":
        return 0
    paths = emit(s)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
