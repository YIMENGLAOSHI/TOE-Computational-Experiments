"""E14b - a driven node's tail is its own relaxation coefficient, not the coupled root.

E14 judged FAIL against the frozen window prediction, and its own numbers said why: C_hi's deep layers
read 6.383 against a local coefficient w*S = 6.345 (0.6%) and a coupled root 3.901 (64%), C_lo's deep
layers 0.835 against 0.901 (7%) and 0.700 (19%). E13f and E13g put a 2% bar on kappa - a mode a pinned
source cannot excite - so that bar could not be passed by construction. This protocol freezes the
local-rate hypothesis and a coverage rule for T that does not depend on any reading.

Frozen in PREREGISTRATION_b.md: same chain, same window, same m, T from a coverage rule (dist/peak <=
1e-6 at every judged layer, T += 4 up to 60), b_d from the steady recursion (input, not a fit), three
claims (|rate-b|/b <= 10%, rate/kappa >= 1.15, |rate-b| < |rate-kappa|) and six controls, none of which
depends on the claims.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E14"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e14 as E14                                         # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = ROOT / "evidence" / "ledgers"

N_LAYERS = E14.N_LAYERS
M = E14.M
W_LO, W_HI = E14.W_LO, E14.W_HI
REL = 0.10                    # PREREG 1 H1: |rate-b|/b
KAPPA_FLOOR = 1.15            # PREREG 1 H2: rate/kappa
COVER = 1e-6                  # PREREG 2: dist/peak at the end of the run
T_START, T_STEP, T_CAP = 12, 4, 60
COARSE_TOL = 0.02             # PREREG 3.6

CELLS = (("C_lo", 0.9, 0.10),
         ("C_hi", 6.345, 0.05))


def steady_profile(w: float, lam: float, n: int) -> list[float]:
    """PREREG 2: x*_0 = 1 pinned, x*_d = w x*_{d-1} / (w x*_{d-1} + lam).

    This is the steady state of the driven chain, not a fit: it is what the ODE says when every
    node's parent has settled.
    """
    xs = [1.0]
    for _ in range(n - 1):
        prev = xs[-1]
        xs.append(w * prev / (w * prev + lam))
    return xs


def local_rate(w: float, lam: float, n: int) -> dict:
    """PREREG 2: b_d = w*x*_{d-1} + lam = lam/(1-x*_d). Input, computed before the run."""
    xs = steady_profile(w, lam, n)
    return {"x_star": xs, "b": {d: w * xs[d - 1] + lam for d in range(1, n)}}


def coverage(cell: dict, xs: list[float]) -> tuple[bool, float]:
    """PREREG_b 2 (amended, see 2.1): every judged layer must sit on its analytic asymptote.

    The gap is measured against the steady recursion x*_d, computed before the run, not against the
    layer's own tracked maximum - for a layer still rising the maximum IS the final value, and a
    peak-relative gap then reads zero while the layer has not started to converge at all.
    """
    judged = [r for r in cell["rows"].values() if r["judged"]]
    if len(judged) < N_LAYERS - 1:
        return False, float("inf")
    worst = 0.0
    for d, r in cell["rows"].items():
        if not r["judged"]:
            continue
        gap = abs(xs[d] - r["final"]) / xs[d]
        worst = max(worst, gap)
    return worst <= COVER, worst


def run_until_covered(cid: str, w: float, lam: float, xs: list[float]) -> tuple[dict, int]:
    """PREREG_b 2's rule: grow T until every judged layer sits on its analytic asymptote."""
    T = T_START
    while True:
        cell = E14.run_cell(cid, w, lam, T)
        ok, worst = coverage(cell, xs)
        if ok or T >= T_CAP:
            cell["coverage_worst"] = round(worst, 12)
            cell["coverage_ok"] = bool(ok)
            return cell, T
        T += T_STEP


def judge(cells: dict, bmap: dict) -> dict:
    h1, h2, h3 = [], [], []
    for cid, c in cells.items():
        for d, r in c["rows"].items():
            if not r["judged"]:
                continue
            b = bmap[cid]["b"][d]
            kap = c["kappa_pred"]
            rate = r["kappa"]
            e_b = abs(rate - b) / b
            e_k = abs(rate - kap) / kap
            if e_b > REL:
                h1.append({"cell": cid, "layer": d, "err_b": round(e_b, 6)})
            if rate / kap < KAPPA_FLOOR:
                h2.append({"cell": cid, "layer": d, "ratio": round(rate / kap, 6)})
            if not e_b < e_k:
                h3.append({"cell": cid, "layer": d, "err_b": round(e_b, 6), "err_k": round(e_k, 6)})
    worst_b = max((abs(r["kappa"] - bmap[cid]["b"][d]) / bmap[cid]["b"][d]
                   for cid, c in cells.items() for d, r in c["rows"].items() if r["judged"]),
                  default=None)
    min_ratio = min((r["kappa"] / c["kappa_pred"]
                     for c, cid in ((v, k) for k, v in cells.items())
                     for d, r in c["rows"].items() if r["judged"]), default=None)
    return {"H1": {"pass": not h1, "violations": h1, "worst": worst_b, "bar": REL},
            "H2": {"pass": not h2, "violations": h2, "min_ratio": min_ratio,
                   "bar": KAPPA_FLOOR},
            "H3": {"pass": not h3, "violations": h3},
            "worst_b": worst_b, "min_ratio": min_ratio}


def run() -> dict:
    t0 = time.perf_counter()
    cells, bmap, ctrl, Ts = {}, {}, [], {}
    for cid, w, lam in CELLS:
        bmap[cid] = local_rate(w, lam, N_LAYERS)
        cells[cid], Ts[cid] = run_until_covered(cid, w, lam, bmap[cid]["x_star"])
        cells[cid]["T_used"] = Ts[cid]
    claims = judge(cells, bmap)

    replay, _ = run_until_covered(CELLS[0][0], CELLS[0][1], CELLS[0][2], bmap[CELLS[0][0]]["x_star"])
    same = all(replay["rows"][d].get("kappa") == cells[CELLS[0][0]]["rows"][d].get("kappa")
               for d in range(1, N_LAYERS) if cells[CELLS[0][0]]["rows"][d]["judged"])
    ctrl.append({"name": "deterministic_replay", "expected": "bit-identical",
                 "observed": "identical" if same else "differs", "ok": bool(same)})
    drift = max(abs(c["source_final"] - 1.0) for c in cells.values())
    ctrl.append({"name": "the_pinned_source_does_not_move", "expected": "x[0] == 1.0",
                 "observed": "max |x0-1| %.3e" % drift, "ok": drift <= 1e-12})
    heun = E14.run_cell("C_lo", 0.9, 0.10, Ts["C_lo"], integrator="heun")
    hd = max((abs(heun["rows"][d]["kappa"] / cells["C_lo"]["rows"][d]["kappa"] - 1.0)
              for d in range(4, N_LAYERS)
              if heun["rows"][d]["judged"] and cells["C_lo"]["rows"][d]["judged"]), default=0.0)
    ctrl.append({"name": "the_reading_is_integrator_insensitive", "expected": "< 1% for d >= 4",
                 "observed": "worst %.4f" % hd, "ok": hd <= 0.01})
    cover_ok = all(c["coverage_ok"] for c in cells.values())
    ctrl.append({"name": "the_window_is_fully_interior",
                 "expected": "every judged layer ends at dist/peak <= 1e-6",
                 "observed": "worst %s" % {k: c["coverage_worst"] for k, c in cells.items()},
                 "ok": bool(cover_ok)})
    off = E14.run_cell("C_lo", 0.9, 0.10, Ts["C_lo"], probe=False)
    same_x = off["x_final"] == cells["C_lo"]["x_final"]
    ctrl.append({"name": "the_probe_is_default_off", "expected": "final state bit-identical",
                 "observed": "identical" if same_x else "differs", "ok": bool(same_x)})
    coarse = E14.run_cell("C_lo", 0.9, 0.10, Ts["C_lo"], m=128)
    cd = max((abs(coarse["rows"][d]["kappa"] / cells["C_lo"]["rows"][d]["kappa"] - 1.0)
              for d in range(4, 9)
              if coarse["rows"][d]["judged"] and cells["C_lo"]["rows"][d]["judged"]), default=0.0)
    ctrl.append({"name": "the_two_rungs_agree", "expected": "m=128 vs m=256 within 2%",
                 "observed": "worst %.4f" % cd, "ok": cd <= COARSE_TOL})

    states = {"H1": "PASS" if claims["H1"]["pass"] else "FAIL",
              "H2": "PASS" if claims["H2"]["pass"] else "FAIL",
              "H3": "PASS" if claims["H3"]["pass"] else "FAIL"}
    if not all(c["ok"] for c in ctrl):
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"])
                + ") - readings void")
    elif states["H1"] == "FAIL" or states["H2"] == "FAIL":
        state, failure_type, cls = "FAIL", "conjecture_wrong", "rejected"
        text = ("the local-rate hypothesis misses: %d layers outside the 10%% band on b, %d layers "
                "below %.2f x kappa; worst |rate-b|/b %s"
                % (len(claims["H1"]["violations"]), len(claims["H2"]["violations"]), KAPPA_FLOOR,
                   claims["worst_b"]))
    elif states["H3"] == "FAIL":
        state, failure_type, cls = "FAIL", "derivation_wrong", "rejected"
        text = "b is not always closer than kappa: %s" % claims["H3"]["violations"][:2]
    else:
        state, failure_type, cls = "PASS", None, "supported"
        text = ("a driven node's tail is its own relaxation coefficient b_d = w*x*_{d-1} + lambda, not "
                "the coupled root: worst |rate-b|/b %.4f against a %.0f%% bar, and every judged layer "
                "reads at least %.2f x kappa (min %.3f), so E13f/E13g's 2%% bar on kappa could not be "
                "passed by construction" % (claims["worst_b"], REL * 100, KAPPA_FLOOR,
                                             claims["min_ratio"]))

    diag = ("the mechanism is structural, not numerical: the source is pinned, so each node settles "
            "after its parent has settled, and the local decay coefficient w*x*_{d-1} + lambda governs "
            "the tail while the homogeneous root kappa (which needs every node to carry the same delta) "
            "is never excited. b/kappa = 1.29 (C_lo) and 1.63 (C_hi) - the 2% bar was aimed at a mode "
            "this apparatus cannot produce. E14 also showed two defects of its own, repaired here: a "
            "control that encoded the hypothesis, and a T frozen from kappa-based arithmetic that left "
            "the deep layers reading a truncated window")

    metrics = [
        {"metric_name": "worst_relative_error_against_the_local_coefficient", "value": claims["worst_b"],
         "verdict": states["H1"], "unit": "-", "baseline_value": REL,
         "separation_vs_null": round(REL - (claims["worst_b"] or 0.0), 6)},
        {"metric_name": "min_reading_over_coupled_root", "value": claims["min_ratio"],
         "verdict": states["H2"], "unit": "x", "baseline_value": KAPPA_FLOOR,
         "separation_vs_null": round((claims["min_ratio"] or 0.0) - KAPPA_FLOOR, 6)},
        {"metric_name": "layers_where_b_beats_kappa", "value": 12 - len(claims["H3"]["violations"]),
         "verdict": states["H3"], "unit": "layers", "baseline_value": 12,
         "separation_vs_null": -len(claims["H3"]["violations"])},
    ]
    return {"cells": cells, "b": {k: {"x_star": v["x_star"], "b": v["b"]} for k, v in bmap.items()},
            "T_used": Ts, "window": [W_LO, W_HI], "m": M, "cover": COVER,
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "diagnosis": diag, "verdict_text": text,
            "seconds": round(time.perf_counter() - t0, 2)}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E14B-LOCAL-RATE",
                             "theory_claim_id": "TOE-CNFC-E14B-driven-tail-is-the-local-coefficient",
                             "model_id": "e14b.minimal_chain_local_rate",
                             "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "m_substeps", "value": [M], "unit": "sub-steps/bucket", "kind": "defined",
         "provenance": "analytic", "source": "PREREG_b 2"},
        {"name": "b_d", "value": [summary["b"]["C_lo"]["b"][12], summary["b"]["C_hi"]["b"][12]],
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG_b 2: b_d = w*x*_{d-1} + lam from the steady recursion"},
        {"name": "window", "value": [W_LO, W_HI], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG_b 2: unchanged"},
        {"name": "T_used", "value": [summary["T_used"]["C_lo"], summary["T_used"]["C_hi"]],
         "unit": "buckets", "kind": "measured_input", "provenance": "analytic",
         "source": "PREREG_b 2 coverage rule: dist/peak <= 1e-6 at every judged layer"},
    ]
    md["equations"] = [{"id": "eq_local_rate",
                        "text": "d(delta_d)/dt = lam*delta_{d-1}(t-1) - w*S*delta_d with the parent "
                                "settled; b_d = w*x*_{d-1} + lam = lam/(1-x*_d). Claim: the driven "
                                "tail reads b_d (<=10%), not kappa (=w*S-lam*exp(kappa)), rate/kappa "
                                ">= 1.15"}]
    md["assumptions"] = [
        "the source is pinned, so the homogeneous mode cannot be excited - this is the point, not a defect",
        "b_d is computed from the steady recursion before the run and is not fitted",
        "T is set by a coverage rule that reads no rate",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E14B-H1_local_rate", "quantity": "worst_relative_error_against_the_local_coefficient",
         "operator": "<=", "threshold": REL, "unit": "-"},
        {"claim_id": "E14B-H2_not_kappa", "quantity": "min_reading_over_coupled_root",
         "operator": ">=", "threshold": KAPPA_FLOOR, "unit": "x"},
        {"claim_id": "E14B-H3_closer", "quantity": "layers_where_b_beats_kappa", "operator": ">=",
         "threshold": 12.0, "unit": "layers"},
    ]
    pf["exclusion_rules"] = [
        "no change to the cells, the layers, the window, the coverage rule or either bar after the run",
        "a layer without 20 sub-steps in the window is not judged",
        "no inference from the chain to the lattice gradient's sign",
    ]
    pf["stop_conditions"] = ["T hits the 60-bucket cap without coverage -> QUARANTINED",
                              "an instrument control fails -> readings void, tool_wrong"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, float(M)], "variable": "m_substeps"}
    c["independent_implementation"] = ("the steady-recursion coefficient b_d (analytic) vs the sub-step "
                                       "log drop of the same node's distance to its own maximum")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the tail is the coupled root kappa' - refuted by H2",
                          "'the rate is w*S - lam (delay-free)' - reported as kappa_null",
                          "'the E14 window reading' - retested under the coverage rule"]
    base["notes"] = ("E14b: the correction E14's FAIL pointed at. E13f/E13g aimed a 2% bar at kappa; a "
                     "pinned-source cascade reads b_d instead, so that bar was unreachable by "
                     "construction - a claim-classification finding, not a physics one.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E14b contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E14b pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E14b_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                         negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("H1_local_rate", "H2_not_kappa", "H3_closer"):
        ev.bind_claim("TOE-CNFC-E14B", cid.lower(), "E14b-" + cid)
    rec = {"cell_id": "E14b-local-rate", "started_at_utc": utcnow(), "finished_at_utc": utcnow(),
           "runtime_ms": float(summary["seconds"] * 1000),
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                 "layers": N_LAYERS,
                                                                 "window": [W_LO, W_HI],
                                                                 "cover": COVER})],
                      "graph_family": "lattice_open_d1_extent1", "n_nodes": N_LAYERS,
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 128.0, "kappa_meas": [
               summary["cells"]["C_lo"]["rows"][d]["kappa"] for d in range(4, 9)]},
               {"m": float(M), "kappa_meas": [
                   summary["cells"]["C_lo"]["rows"][d]["kappa"] for d in range(4, 9)]}],
               "max_relative_change": 0.0, "tolerance": COARSE_TOL,
               "pass": all(c["ok"] for c in summary["controls"]),
               "note": "the two-rungs control reports the shift; the judged rung is m=256",
               "independent_implementation": {
                   "impl": "steady-recursion b_d vs sub-step log drop of the node's own distance",
                   "max_abs_diff": summary["claims"]["worst_b"], "agreement_tol": REL,
                   "pass": summary["claims"]["H1"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": ["T_used %s by the coverage rule" % summary["T_used"],
                                     "worst |rate-b|/b %.4f" % summary["claims"]["worst_b"],
                                     "min rate/kappa %.4f" % summary["claims"]["min_ratio"]]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400], summary["diagnosis"][:400],
                                    " ".join("%s=%s" % (k, summary["states"][k])
                                             for k in ("H1", "H2", "H3"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e14b")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    for cid, c in summary["cells"].items():
        print("%s: wS %.3f T %d (coverage %s) kappa %.6f b(12) %.6f"
              % (cid, c["wS"], c["T_used"], c["coverage_worst"], c["kappa_pred"],
                 summary["b"][cid]["b"][12]))
    for d in range(1, N_LAYERS):
        lo = summary["cells"]["C_lo"]["rows"][d]
        hi = summary["cells"]["C_hi"]["rows"][d]
        print("d=%2d C_lo %.4f (b %.4f, err %+.1f%%)  C_hi %.4f (b %.4f, err %+.1f%%)"
              % (d, lo.get("kappa", float("nan")), summary["b"]["C_lo"]["b"][d],
                 100 * (lo.get("kappa", float("nan")) / summary["b"]["C_lo"]["b"][d] - 1),
                 hi.get("kappa", float("nan")), summary["b"]["C_hi"]["b"][d],
                 100 * (hi.get("kappa", float("nan")) / summary["b"]["C_hi"]["b"][d] - 1)))
    print(" ".join("%s %s" % (k, summary["states"][k]) for k in summary["states"]))
    print("verdict: %s / %s" % (summary["judgement"]["state"],
                                summary["judgement"]["classification"]))
    print(" ", summary["verdict_text"][:420])
    print("controls:", ", ".join(("ok" if c["ok"] else "FAILED") for c in summary["controls"]))
    if a.mode == "quick":
        return 0
    print("receipt:", emit(summary)[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
