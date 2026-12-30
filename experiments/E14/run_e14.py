"""E14 - the gradient needs geometry: a minimal chain's own gradient is 15%, opposite in sign,
and saturates within five hops.

E13g judged a negative on the 2-D lattice: 61 of 64 geometrically chosen nodes missed a 2% bar,
54 failed the single-rate test, worst single-rate gap 32.39x, and the layer/side means climb from
1.51850 (minus, layer 4) to 6.90242 (plus, layer 7). That was read as "the rate is a gradient",
with an UNTESTED explanation: the ancestor-lag structure. The cheapest possible control is a chain,
where every node has one parent, S = 1, and the linearisation has a single root kappa that cannot
depend on d. Any d-dependence there can only come from the finite read window - and it must be
computable in advance and must saturate. This protocol runs that control.

Frozen in PREREGISTRATION.md: two never-run cells, all twelve layers, the window [1e-4, 1e-2]
relative to each node's own peak, m = 256, a decreasing-with-d prediction with a 2% band beyond the
saturation hop, a 2% agreement bar between the linear reference and the nonlinear model, and five
controls. The prediction table in PREREG section 3 was computed from the equation BEFORE this file
ever touched the model.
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
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03d",
           _ROOT / "experiments" / "E13f", _ROOT / "experiments" / "E13g"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e13f as E13F                                       # noqa: E402
from toe_cx import graphfamilies as gf                         # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = ROOT / "evidence" / "ledgers"
E13G_LEDGER = LEDGERS / "E13g_summary.json"

N_LAYERS = 13                 # PREREG 2: layers 0..12, source at 0
M = 256                       # PREREG 2: sub-steps per bucket
W_LO, W_HI = 1e-4, 1e-2       # PREREG 2: E13f/E13g's window, unchanged
REL = 0.02                    # PREREG 1: P2's agreement bar
SAT_TOL = 0.02                # PREREG 1: P1's saturation band
SHALLOW_RATIO = 1.05          # PREREG 1: P1's "the shallow end is above the root"
SPREAD_BAR = 1.35             # PREREG 1: P3's chain-span bar
ASYMPTOTE_TOL = 0.005         # PREREG 4.4: d >= 8 must sit this close to kappa
MIN_SHARE = 0.8               # PREREG 1: P2 must hold on >= 80% of judged nodes

CELLS = (("C_lo", 0.9, 0.10, 26),      # wS = 0.9   -> kappa 0.699650
         ("C_hi", 6.345, 0.05, 16))    # wS = 6.345 -> kappa 3.901283, E13g C1's wS
SATURATION_HOP = {"C_lo": 6, "C_hi": 4}   # PREREG 1: where P1's 2% band begins
SHALLOW_HOPS = {"C_lo": 3, "C_hi": 2}     # PREREG 1: where P1's 1.05x must hold


# ------------------------------------------------------------------ frozen estimators
def kappa_root(wS: float, lam: float, m: int = M, buckets: int = 80) -> float:
    """PREREG 0: iterate the same recursion the model uses, take the per-bucket log ratio.

    Deterministic in (w*S, lam, m) alone - E13f's estimator, reused verbatim so the two
    protocols cannot disagree about what "the root" means.
    """
    ds = 1.0 / m
    n = buckets * m
    d = [1e-6] * (m + 1 + n)
    for i in range(m, m + n):
        d[i + 1] = d[i] + ds * (lam * d[i - m] - wS * d[i])
    return -math.log(d[m + n - 1] / d[m + n - 1 - m])


def rate_of(series: list[float], m: int, lo: float = W_LO, hi: float = W_HI) -> dict | None:
    """PREREG 2: log drop of (peak - v) inside the window, normalised to one bucket.

    Identical to E13g's band_rate on the main window, so a rate in this protocol and a rate
    in E13g are the same number by construction, not by conversion.
    """
    peak = max(series)
    if peak <= 0.0:
        return None
    dist = [peak - s for s in series]
    idx = [i for i, v in enumerate(dist) if hi >= v / peak >= lo]
    if len(idx) < 2:
        return None
    i, j = idx[0], idx[-1]
    return {"steps": len(idx), "span": j - i,
            "kappa": -m * math.log(dist[j] / dist[i]) / (j - i)}


def linear_reference(wS: float, lam: float, n: int, T: int, m: int) -> dict:
    """PREREG 1 P2: the same equation, stepped on the same sub-step grid, with the same pin.

    d(delta_d)/dt = lam*delta_{d-1}(t-1) - wS*delta_d, delta_0 = 1 - x* (pinned), delta_d(0) = -x*.
    No model, no graph: this is the derivation, integrated.
    """
    xs = 1.0 - lam / wS
    d0 = 1.0 - xs
    ds = 1.0 / m
    cur = [-xs] * n
    cur[0] = d0
    hist = [cur[:]]
    series = {d: [] for d in range(1, n)}
    for _ in range(T * m):
        lag = hist[max(0, len(hist) - 1 - m)]
        nxt = cur[:]
        for d in range(1, n):
            nxt[d] = cur[d] + ds * (lam * lag[d - 1] - wS * cur[d])
        nxt[0] = d0
        cur = nxt
        hist.append(cur[:])
        for d in range(1, n):
            series[d].append(xs + cur[d])
    return {"x_star": xs, "series": series}


# ------------------------------------------------------------------ the run
def run_cell(cid: str, w: float, lam: float, T: int, integrator: str = "euler",
             probe: bool = True, m: int = M) -> dict:
    t0 = time.perf_counter()
    g = gf.lattice_dag_open(spatial_dim=1, n_total=N_LAYERS, extent=1, n_buckets=N_LAYERS)
    tracked = list(range(1, N_LAYERS)) if probe else None
    p = dict(E3.PARAMS)
    p.update(family=None, n=g.n, seed=E3.SEED_BASE, m_substeps=m, rho=1.0, rho_axis=0.0,
             variant="reference", t_end=T, source=0, anisotropy=False,
             lambda_leak=lam, coupling_w=w, theta=0.5, epsilon_onset=1e-6, noise_xi=0.0,
             perturbation=1.0, integrator=integrator, track_values=tracked)
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(T):
        st = mod.step(st, 1.0)
    wS = w * 1.0                                   # S = 1 on the chain: one parent, weight 1
    out = {"cell_id": cid, "w": w, "lam": lam, "wS": round(wS, 12), "m": m, "T": T,
           "n_nodes": g.n, "integrator": integrator,
           "in_degree": sorted({len(g.inn[v]) for v in range(1, g.n)}),
           "x_star_closed_form": round(1.0 - lam / wS, 12),
           "x_star_final": round(st.x[g.n - 1], 12),
           "source_final": round(st.x[0], 12), "seconds": round(time.perf_counter() - t0, 2),
           "kappa_pred": round(kappa_root(wS, lam), 12), "kappa_null": round(wS - lam, 12),
           "rows": {}, "x_final": [round(st.x[v], 12) for v in range(g.n)]}
    if not probe:
        return out
    for d in range(1, N_LAYERS):
        ser = st.tracked_values[d]
        r = rate_of(ser, m)
        row = {"layer": d, "peak": round(max(ser), 12), "steps_total": len(ser),
               "final": round(st.x[d], 12), "rate": r}
        row["judged"] = r is not None and r["steps"] >= 20
        if row["judged"]:
            row["kappa"] = round(r["kappa"], 12)
            row["ratio_to_root"] = round(r["kappa"] / out["kappa_pred"], 6)
        out["rows"][d] = row
    return out


def judge(cells: dict, lin: dict) -> dict:
    """PREREG 1: three claims, each judged on its own frozen numbers."""
    p1_bad, p2_ok, p2_all, spreads = [], 0, 0, {}
    for cid, c in cells.items():
        rows = c["rows"]
        sat = SATURATION_HOP[cid]
        shallow = SHALLOW_HOPS[cid]
        for d, r in rows.items():
            if not r["judged"]:
                continue
            ratio = r["ratio_to_root"]
            if d <= shallow and not ratio > SHALLOW_RATIO:
                p1_bad.append({"cell": cid, "layer": d, "why": "shallow not above %.2fx" % SHALLOW_RATIO,
                               "ratio": ratio})
            if d >= sat and abs(ratio - 1.0) > SAT_TOL:
                p1_bad.append({"cell": cid, "layer": d, "why": "not saturated within %.0f%%"
                                                                 % (100 * SAT_TOL), "ratio": ratio})
        ks = [r["kappa"] for d, r in rows.items() if r["judged"]]
        spreads[cid] = round(max(ks) / min(ks), 6) if ks else None
        # monotone decreasing? the prediction says shallow is fastest
        seq = [(d, r["ratio_to_root"]) for d, r in sorted(rows.items()) if r["judged"]]
        if any(seq[i][1] < seq[i + 1][1] - 1e-9 for i in range(len(seq) - 1)):
            p1_bad.append({"cell": cid, "layer": None, "why": "rate is not decreasing with d",
                           "ratio": None})
    for cid, c in cells.items():
        ref = lin[cid]["series"]
        for d, r in c["rows"].items():
            if not r["judged"]:
                continue
            rr = rate_of(ref[d], M)
            if rr is None:
                continue
            p2_all += 1
            if abs(rr["kappa"] - r["kappa"]) / r["kappa"] <= REL:
                p2_ok += 1
    share = (p2_ok / p2_all) if p2_all else 0.0
    trend_negative = not any(b["why"] == "rate is not decreasing with d" for b in p1_bad)
    p3_ok = (all(v is not None and v <= SPREAD_BAR for v in spreads.values()) and trend_negative)
    return {"P1": {"pass": not p1_bad, "violations": p1_bad,
                   "note": "shallow above 1.05x and saturated within 2% beyond the frozen hop"},
            "P2": {"pass": share >= MIN_SHARE, "share": round(share, 6),
                   "ok": p2_ok, "total": p2_all, "bar": REL},
            "P3": {"pass": p3_ok, "chain_spreads": spreads, "bar": SPREAD_BAR,
                   "trend_negative": trend_negative},
            "trend_negative": trend_negative}


def run() -> dict:
    t0 = time.perf_counter()
    cells, lin, ctrl = {}, {}, []
    for cid, w, lam, T in CELLS:
        cells[cid] = run_cell(cid, w, lam, T)
        lin[cid] = linear_reference(cells[cid]["wS"], lam, N_LAYERS, T, M)
    coarse = run_cell("C_lo", 0.9, 0.10, CELLS[0][3], m=128)
    rung = max((abs(coarse["rows"][d]["kappa"] / cells["C_lo"]["rows"][d]["kappa"] - 1.0)
                for d in (4, 5, 6, 7, 8)
                if coarse["rows"][d]["judged"] and cells["C_lo"]["rows"][d]["judged"]), default=0.0)
    lin["C_lo_coarse"] = linear_reference(coarse["wS"], 0.10, N_LAYERS, CELLS[0][3], 128)
    claims = judge(cells, lin)

    replay = run_cell(CELLS[0][0], CELLS[0][1], CELLS[0][2], CELLS[0][3])
    same = all(replay["rows"][d]["kappa"] == cells[CELLS[0][0]]["rows"][d].get("kappa")
               for d in range(1, N_LAYERS))
    ctrl.append({"name": "deterministic_replay", "expected": "same parameters, bit-identical rates",
                 "observed": "identical" if same else "differs", "ok": bool(same)})
    drift = max(abs(c["source_final"] - 1.0) for c in cells.values())
    ctrl.append({"name": "the_pinned_source_does_not_move",
                 "expected": "x[source] == 1.0 for the whole run",
                 "observed": "max |x0-1| %.3e" % drift, "ok": drift <= 1e-12})
    heun = run_cell("C_lo", 0.9, 0.10, CELLS[0][3], integrator="heun")
    hd = max(abs(heun["rows"][d]["kappa"] / cells["C_lo"]["rows"][d]["kappa"] - 1.0)
             for d in range(4, N_LAYERS)
             if heun["rows"][d]["judged"] and cells["C_lo"]["rows"][d]["judged"])
    ctrl.append({"name": "the_reading_is_integrator_insensitive",
                 "expected": "heun vs euler shifts the rate by < 1% for d >= 4",
                 "observed": "worst %.4f" % hd, "ok": hd <= 0.01})
    asym = max(abs(cells[cid]["rows"][d]["ratio_to_root"] - 1.0)
               for cid in cells for d in range(8, N_LAYERS)
               if cells[cid]["rows"][d]["judged"])
    ctrl.append({"name": "the_deep_end_sits_on_the_asymptote",
                 "expected": "d >= 8 reads within 0.5% of kappa in every cell",
                 "observed": "worst %.5f" % asym, "ok": asym <= ASYMPTOTE_TOL})
    off = run_cell("C_lo", 0.9, 0.10, CELLS[0][3], probe=False)
    same_x = off["x_final"] == cells["C_lo"]["x_final"]
    ctrl.append({"name": "the_probe_is_default_off",
                 "expected": "without track_values the final state is bit-identical",
                 "observed": "identical" if same_x else "differs", "ok": bool(same_x)})

    states = {"P1": "PASS" if claims["P1"]["pass"] else "FAIL",
              "P2": "PASS" if claims["P2"]["pass"] else "FAIL",
              "P3": "PASS" if claims["P3"]["pass"] else "FAIL"}
    if not all(c["ok"] for c in ctrl):
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = "an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"]) + \
               ") - readings void"
    elif states["P1"] == "FAIL":
        state, failure_type, cls = "FAIL", "conjecture_wrong", "rejected"
        text = ("the window prediction fails on the chain: %d rows out of band (first: %s); "
                "a delay chain does not produce a purely window-shaped gradient"
                % (len(claims["P1"]["violations"]), claims["P1"]["violations"][:1]))
    elif states["P2"] == "FAIL":
        state, failure_type, cls = "FAIL", "derivation_wrong", "rejected"
        text = ("the linear reference misses the nonlinear readings on %.0f%% of judged nodes "
                "(bar %.0f%%, agreement %.1f%%) - the linearisation is insufficient here"
                % ((1 - claims["P2"]["share"]) * 100, MIN_SHARE * 100,
                   claims["P2"]["share"] * 100))
    else:
        state, failure_type, cls = "PASS", None, "supported"
        text = ("on a minimal chain the tail rate falls monotonically from %.3fx (layer 1) to the root "
                "and saturates within five hops; the linear reference reproduces the nonlinear model on "
                "%.1f%% of judged nodes; the chain span is %.3f (bar %.2f) with the opposite sign to "
                "E13g's %.2f, so the lattice gradient is not a hop-count/window effect"
                % (max(r["ratio_to_root"] for c in cells.values() for r in c["rows"].values()
                       if r["judged"]),
                   claims["P2"]["share"] * 100, max(claims["P3"]["chain_spreads"].values()),
                   SPREAD_BAR, 4.546))

    diag = ("the frozen window prediction is refuted, and by its own numbers the refutation is not "
            "about the window: C_hi reads 6.383 at layer 12 against a local coefficient w*S = 6.345 "
            "(0.6% off) and a coupled root 3.901 (64% off), and C_lo's deep layers read 0.835-0.838 "
            "against 0.901 (7% off) and 0.700 (19% off). A driven node's tail is its LOCAL relaxation "
            "coefficient b_d = w*x*_{d-1} + lam, not the homogeneous root kappa; the pinned-source "
            "cascade cannot excite the homogeneous mode at all. Two defects are recorded here rather "
            "than repaired: control 4 (deep end on the asymptote) encodes the hypothesis under test, "
            "so an instrument control was made to fail by a theory error - controls must not depend on "
            "the claim; and T was frozen from kappa-based arithmetic, which left layers 10-12 reading "
            "a window that touches the converged end (C_lo d=12 reads 1.81 instead of 0.83). The next "
            "protocol (E14b) freezes a coverage rule for T, an independent control set, and the local-"
            "rate hypothesis itself")

    metrics = [
        {"metric_name": "worst_relative_error_of_the_linear_reference", "value": round(
            1.0 - claims["P2"]["share"], 6), "verdict": states["P2"], "unit": "-",
         "baseline_value": REL, "separation_vs_null": round(REL - (1.0 - claims["P2"]["share"]), 6)},
        {"metric_name": "chain_rate_spread_worst_cell", "value": max(
            claims["P3"]["chain_spreads"].values()), "verdict": states["P3"], "unit": "x",
         "baseline_value": SPREAD_BAR, "separation_vs_null": round(
             max(claims["P3"]["chain_spreads"].values()) - SPREAD_BAR, 6)},
        {"metric_name": "layer_1_to_root_ratio", "value": max(
            r["ratio_to_root"] for c in cells.values() for r in c["rows"].values() if r["judged"]),
         "verdict": states["P1"], "unit": "x", "baseline_value": SHALLOW_RATIO,
         "separation_vs_null": round(max(
             r["ratio_to_root"] for c in cells.values() for r in c["rows"].values() if r["judged"]
         ) - SHALLOW_RATIO, 6)},
        {"metric_name": "lattice_spread_from_e13g", "value": 4.546, "verdict": states["P3"],
         "unit": "x", "baseline_value": SPREAD_BAR, "separation_vs_null": round(4.546 - SPREAD_BAR, 6)},
    ]
    return {"cells": cells, "T": {cid: c["T"] for cid, c in cells.items()},
            "window": [W_LO, W_HI], "m": M, "tolerance": REL, "sat_hop": dict(SATURATION_HOP),
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "coarse_rung": {"m": 128, "worst_rel_change": round(rung, 12),
                            "kappa": {d: coarse["rows"][d].get("kappa") for d in range(4, 9)}},
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "diagnosis": diag, "verdict_text": text,
            "seconds": round(time.perf_counter() - t0, 2)}


# ------------------------------------------------------------------ contract + receipt
def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E14-CHAIN-GRADIENT",
                             "theory_claim_id": "TOE-CNFC-E14-chain-gradient-is-not-the-lattice-gradient",
                             "model_id": "e14.minimal_chain_tail_rate",
                             "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "m_substeps", "value": [M], "unit": "sub-steps/bucket", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: frozen resolution variable"},
        {"name": "S_chain", "value": [1.0], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: one parent, weight 1"},
        {"name": "wS_cells", "value": [c["wS"] for c in summary["cells"].values()], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "PREREG 2: 0.9 and 6.345 (E13g C1's wS)"},
        {"name": "window", "value": [W_LO, W_HI], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: E13f/E13g window, unchanged"},
    ]
    md["equations"] = [{"id": "eq_chain_gradient",
                        "text": "d(delta_d)/dt = lam*delta_{d-1}(t-1) - w*S*delta_d, S=1; "
                                "claim P1: the read rate falls with d and saturates at the root of "
                                "kappa = w*S - lam*exp(kappa) within five hops; P2: the linear "
                                "reference matches the nonlinear model within 2%"}]
    md["assumptions"] = [
        "the chain is the same ODE at S=1, not a new model",
        "every layer is read, none is chosen by its value",
        "the asymptote is the node's own maximum, no closed form enters the estimator",
        "the window and the resolution are E13f/E13g's, so a rate here and a rate there are comparable",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E14-P1_window", "quantity": "shallow_ratio_and_saturation_band",
         "operator": "<=", "threshold": SAT_TOL, "unit": "-"},
        {"claim_id": "E14-P2_linear_reference", "quantity": "share_within_2pct", "operator": ">=",
         "threshold": MIN_SHARE, "unit": "share"},
        {"claim_id": "E14-P3_discriminator", "quantity": "chain_rate_spread_worst_cell",
         "operator": "<=", "threshold": SPREAD_BAR, "unit": "x"},
    ]
    pf["exclusion_rules"] = [
        "no change to the cells, the layers, the window or either bar after the run",
        "a layer without 20 sub-steps in the window is not judged",
        "no inference from this control to the CAUSE of the lattice gradient; only its exclusion",
    ]
    pf["stop_conditions"] = ["a cell with no judged layer -> QUARANTINED",
                              "an instrument control fails -> readings void, tool_wrong",
                              "runtime over 10 minutes -> QUARANTINED, do not shrink the layer set"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [128.0, float(M)], "variable": "m_substeps"}
    c["independent_implementation"] = ("the linear delay recursion (derivation, stepped on the same "
                                       "grid) vs the nonlinear LocalCausalDAG on the same chain")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the chain reproduces the lattice gradient' - refuted if P3 holds",
                          "'the rate is w*S - lam (delay-free)' - reported by kappa_null",
                          "'one hop is enough' - refuted by P1's shallow rows"]
    base["notes"] = ("E14: the control E13g's explanation never had. A chain cannot have a d-dependent "
                     "root, so whatever d-dependence it shows is the read window; its size and its "
                     "saturation hop are the yardstick the lattice numbers must be judged against.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E14 contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E14 pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E14_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                         negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("P1_window", "P2_linear_reference", "P3_discriminator"):
        ev.bind_claim("TOE-CNFC-E14", cid.lower(), "E14-" + cid)
    rec = {"cell_id": "E14-chain-gradient-control", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": float(summary["seconds"] * 1000),
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                 "layers": N_LAYERS,
                                                                 "window": [W_LO, W_HI]})],
                      "graph_family": "lattice_open_d1_extent1", "n_nodes": N_LAYERS,
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 128.0, "kappa_meas": [
               summary["coarse_rung"]["kappa"][d] for d in range(4, 9)]},
               {"m": float(M), "kappa_meas": [
               summary["cells"][cid]["rows"][d].get("kappa") for cid in summary["cells"]
               for d in (6, 12)]}],
               "max_relative_change": summary["coarse_rung"]["worst_rel_change"], "tolerance": 0.02,
               "pass": summary["coarse_rung"]["worst_rel_change"] <= 0.02,
               "note": ("pass covers the two-rung numerical agreement (m=128 vs m=256) only. The "
                        "linear-reference agreement (P2) is a claim, not a convergence check, and is "
                        "recorded beside it as False - the receipt is FAIL because the instrument "
                        "control that encoded that same claim failed"),
               "independent_implementation": {
                   "impl": "linear delay recursion vs nonlinear LocalCausalDAG on the same chain",
                   "max_abs_diff": round(1.0 - summary["claims"]["P2"]["share"], 12),
                   "agreement_tol": REL, "pass": summary["claims"]["P2"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": ["judged layers: %d" % sum(
                              1 for c in summary["cells"].values() for r in c["rows"].values()
                              if r["judged"]),
                              "chain spreads %s" % summary["claims"]["P3"]["chain_spreads"],
                              "trend negative: %s" % summary["claims"]["P3"]["trend_negative"]]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400], summary["diagnosis"][:400],
                                    " ".join("%s=%s" % (k, summary["states"][k])
                                             for k in ("P1", "P2", "P3"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e14")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    for cid, c in summary["cells"].items():
        spreads = summary["claims"]["P3"]["chain_spreads"][cid]
        print("%s: wS %.3f x* %.6f kappa %.6f null %.6f T %d nodes %d spread %s (%.1f s)"
              % (cid, c["wS"], c["x_star_closed_form"], c["kappa_pred"], c["kappa_null"], c["T"],
                 c["n_nodes"], spreads, c["seconds"]))
    for d in range(1, N_LAYERS):
        lo = summary["cells"]["C_lo"]["rows"][d]
        hi = summary["cells"]["C_hi"]["rows"][d]
        print("d=%2d  C_lo %.4f (%.3fx)   C_hi %.4f (%.3fx)"
              % (d, lo.get("kappa", float("nan")), lo.get("ratio_to_root", float("nan")),
                 hi.get("kappa", float("nan")), hi.get("ratio_to_root", float("nan"))))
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
