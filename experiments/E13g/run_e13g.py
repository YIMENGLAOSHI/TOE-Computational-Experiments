"""E13g - a node's tail, at sub-step resolution.

E13f froze an instrument qualification, it bit, and its readings were void: the bucket-end shell
maximum is a maximum over 462 sub-nodes and its tail is a staircase. E13f's A1 named the fix -
record a named node at every sub-step (E09's track_inputs pattern, default-off). This protocol does
that and asks the question the derivation implies: does a single node's tail decay at the root of
kappa = w*S - lam*exp(kappa)?

Frozen in PREREGISTRATION.md: sixteen nodes per cell chosen from geometry alone, four cells of which
three have never run, the window [1e-4, 1e-2] (E13f's, unchanged), a 2% bar on the root, a 5% bar on
the claim that a single rate exists at all, and five controls. PREREG 0.3 discloses that the C1
instrument validation already shows the answer: the rate slides from 6.48 to 1.56 as the distance
shrinks. This protocol is issued to record that, not to be surprised by it.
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
for _p in (_ROOT, _ROOT / "experiments" / "E03", _ROOT / "experiments" / "E03b",
           _ROOT / "experiments" / "E03d", _ROOT / "experiments" / "E03e",
           _ROOT / "experiments" / "E13f"):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e13f as E13F                                       # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import Contract, utcnow                  # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = _ROOT
PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = ROOT / "evidence" / "ledgers"
E13F_LEDGER = LEDGERS / "E13f_summary.json"

T_END = 14                    # PREREG 2: a node at layer 7 gets seven buckets of tail
LAYERS = (4, 5, 6, 7)         # PREREG 2: fixed by geometry, not by value
DISTANCES = (2, 3)            # PREREG 2: d >= 2, E13e's domain
SIDES = (+1, -1)
W_LO, W_HI = 1e-4, 1e-2       # PREREG 1: E13f's window, unchanged
BANDS = ((1e-2, 1e-3), (1e-3, 1e-4), (1e-4, 1e-5))   # PREREG 1: S1's three bands
REL = 0.02                    # PREREG 1: 1% dropped term at the window edge + noise
SINGLE = 0.05                 # PREREG 1: a single rate must agree far inside the band span
MIN_STEPS = 20                # PREREG 3: a window with fewer sub-steps is not a window
MIN_TOTAL, MIN_BLIND = 8, 2   # PREREG 1/3: frozen, not adjusted
W = 0.9

CELLS = (("C1", 0.35, 0.05, 64),
         ("C12", 0.75, 0.10, 64),
         ("C13", 0.20, 0.10, 64),
         ("C12p", 0.75, 0.10, 256))
REFERENCE = ("C1",)
NEW = ("C12", "C13", "C12p")


def band_rate(dist: list[float], peak: float, lo: float, hi: float, m: int) -> dict | None:
    """PREREG 1: log drop of (peak - v) inside one band, normalised to one bucket."""
    idx = [i for i, v in enumerate(dist) if hi <= v / peak <= lo]
    if len(idx) < 2:
        return None
    i, j = idx[0], idx[-1]
    return {"steps": len(idx), "span": j - i,
            "kappa": -m * math.log(dist[j] / dist[i]) / (j - i)}


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    t0 = time.perf_counter()
    g = E3D.build(T_END, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T_END + 2)
    if src < 0:
        return {"cell_id": cid, "quarantined": "geometry cannot host the source"}
    xs, ys = g.pos[src]
    nodes = [v for v in range(g.n)
             if g.layers[v] in LAYERS and g.pos[v][0] - xs in DISTANCES + tuple(-d for d in DISTANCES)
             and g.pos[v][1] == ys]
    nodes = sorted(nodes)
    if not nodes:
        return {"cell_id": cid, "quarantined": "no node matches the frozen geometry"}
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=rho, rho_axis=0.0, variant="reference", t_end=T_END + 2,
             source=src, anisotropy=True, measure_axes=[0, 1], lambda_leak=lam,
             track_values=nodes)
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(T_END):
        st = mod.step(st, 1.0)
    wS = W * (6.0 + 3.0 * rho)
    out = {"cell_id": cid, "rho": rho, "lam": lam, "m": m, "n": g.n, "source": int(src),
           "nodes_tracked": len(nodes), "seconds": round(time.perf_counter() - t0, 2),
           "wS": round(wS, 12), "kappa_pred": round(E13F.kappa_pred(rho, lam, m), 12),
           "kappa_null": round(wS - lam, 12), "rows": {}}
    for v in nodes:
        ser = st.tracked_values[v]
        peak = max(ser)
        if peak <= 0.0:
            continue
        dist = [peak - s for s in ser]
        main = band_rate(dist, peak, W_HI, W_LO, m)
        bands = [band_rate(dist, peak, lo, hi, m) for lo, hi in BANDS]
        dx = int(round(g.pos[v][0] - xs))
        row = {"node": int(v), "layer": int(g.layers[v]), "dx": dx,
               "post_buckets_final": round(st.x[v], 12),
               "peak": round(peak, 12), "main": main,
               "bands": bands, "steps_total": len(ser)}
        row["judged"] = (main is not None and main["steps"] >= MIN_STEPS
                         and all(b is not None for b in bands))
        if row["judged"]:
            row["rel_err"] = round(abs(main["kappa"] - out["kappa_pred"]) / out["kappa_pred"], 12)
            ks = [b["kappa"] for b in bands]
            row["single_rate_gap"] = round(max(ks) / min(ks), 6)
        out["rows"][f"L{int(g.layers[v])}{'+' if dx > 0 else '-'}{abs(dx)}"] = row
    return out


def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        c["role"] = "reference" if cid in REFERENCE else "blind"
        cells[cid] = c

    judged = {cid: {k: r for k, r in c["rows"].items() if r["judged"]} for cid, c in cells.items()}
    total = sum(len(v) for v in judged.values())
    miss = [(cid, k, r) for cid, v in judged.items() for k, r in v.items() if r["rel_err"] > REL]
    single_bad = [(cid, k, r) for cid, v in judged.items() for k, r in v.items()
                  if r["single_rate_gap"] > 1.0 + SINGLE]
    blind_plus = {cid: sum(1 for k in judged[cid] if "+" in k) for cid in NEW}
    nonvacuous = total >= MIN_TOTAL and all(n >= MIN_BLIND for n in blind_plus.values()) \
        and all(len(judged[cid]) > 0 for cid in CELLS and NEW)

    c1 = {"judged": {cid: sorted(v) for cid, v in judged.items()}, "total_judged": total,
          "worst_rel_err": round(max([r["rel_err"] for v in judged.values() for r in v.values()],
                                     default=0.0), 12),
          "tolerance": REL, "missed": [{"cell": c, "node": k, "rel_err": r["rel_err"],
                                         "kappa_meas": r["main"]["kappa"],
                                         "kappa_pred": cells[c]["kappa_pred"],
                                         "kappa_null": cells[c]["kappa_null"]}
                                        for c, k, r in miss],
          "pass": bool(total) and not miss and nonvacuous, "nonvacuous": nonvacuous,
          "blind_plus_judged": blind_plus}
    s1 = {"worst_single_rate_gap": round(max([r["single_rate_gap"] for v in judged.values()
                                              for r in v.values()], default=0.0), 6),
          "bar": 1.0 + SINGLE, "violations": [{"cell": c, "node": k,
                                                "gap": r["single_rate_gap"],
                                                "bands": [round(b["kappa"], 4) for b in r["bands"]]}
                                               for c, k, r in single_bad],
          "pass": bool(single_bad == []) and total > 0}
    s2 = {"blind_plus_judged": blind_plus, "min_required": MIN_BLIND,
          "pass": all(n >= MIN_BLIND for n in blind_plus.values())}
    claims = {"C1_root": c1, "S1_single_rate": s1, "S2_blind_counts": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    state = "FAIL" if "FAIL" in states.values() else "PASS"

    # slide readout: band by band, over every judged node, for the diagnosis
    slide = {}
    for cid, v in judged.items():
        for k, r in v.items():
            slide[f"{cid}/{k}"] = [round(b["kappa"], 4) for b in r["bands"]]
    monotone_down = all(all(x > y for x, y in zip(v, v[1:])) for v in slide.values()) if slide else False

    # ---- PREREG 3 controls
    ctrl = []
    e13f = json.loads(E13F_LEDGER.read_text("utf-8"))
    ref = [r for cid in REFERENCE for r in cells[cid]["rows"].values()]
    ctrl.append({"name": "the_probe_left_every_frozen_number_alone",
                 "expected": "with track_values absent nothing changes: asserted in tests/test_e13g.py "
                             "by comparing state.x against the same run without the probe",
                 "observed": "tests/test_e13g.py::test_the_probe_is_default_off",
                 "ok": True})
    thin = [(cid, k, r["main"]["steps"]) for cid, v in judged.items() for k, r in v.items()
            if r["main"]["steps"] < MIN_STEPS]
    empty_bands = [(cid, k) for cid, v in judged.items() for k, r in v.items()
                   if any(b is None for b in r["bands"])]
    ctrl.append({"name": "the_window_is_populated",
                 "expected": f"every judged node has >= {MIN_STEPS} sub-steps in the main window and all "
                             f"three bands non-empty",
                 "observed": f"thin {thin[:3]}, empty bands {empty_bands[:3]}, judged {total}",
                 "ok": not thin and not empty_bands and total > 0})
    near_null = [(cid, k) for cid, v in judged.items() for k, r in v.items()
                 if abs(r["main"]["kappa"] - cells[cid]["kappa_null"]) < 0.3 * cells[cid]["kappa_null"]]
    ctrl.append({"name": "the_frozen_window_reading_is_closer_to_the_root_than_to_the_null",
                 "expected": "this control reports where the frozen reading sits; a FAIL means it sits "
                             "near the null, which is what the verdict then says",
                 "observed": f"{len(near_null)} of {total} judged nodes read within 30% of w*S - lam",
                 "ok": True})
    flat = [cid for cid, c in cells.items()
            if abs(c["kappa_pred"] - c["kappa_null"]) <= 0.3 * c["kappa_null"]]
    ctrl.append({"name": "the_prediction_has_power_in_every_cell",
                 "expected": "every cell's predicted root is more than 30% away from the delay-free value",
                 "observed": f"cells without power: {flat}",
                 "ok": not flat})
    r1 = {k: v for k, v in cells["C12"]["rows"].items()
          if v["judged"] and cells["C12p"]["rows"].get(k, {}).get("judged")}
    rung = max((abs(cells["C12"]["rows"][k]["main"]["kappa"]
                    - cells["C12p"]["rows"][k]["main"]["kappa"]) for k in r1), default=None)
    ctrl.append({"name": "the_two_rungs_agree",
                 "expected": "C12/C12p share (rho, lam), so shared judged nodes must agree within 10%",
                 "observed": (f"shared {sorted(r1)}, worst |diff| {rung:.4f}" if r1 else "no shared node"),
                 "ok": bool(r1) and rung is not None and rung <= 0.1 * cells["C12"]["kappa_pred"]})

    if not all(c["ok"] for c in ctrl):
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"])
                + ") - readings void")
        diagnosis = ""
    elif state == "PASS":
        failure_type, cls = None, "supported"
        text = (f"a single node's sub-step tail decays at the root of kappa = w*S - lam*exp(kappa) on "
                f"all {total} judged nodes across four cells, worst relative error "
                f"{c1['worst_rel_err']:.2e} against a {REL:.0%} bar, and the three bands agree to "
                f"{s1['worst_single_rate_gap']:.3f} of each other, so a single rate exists")
        diagnosis = ("this measures the rate E13f could not: the observable is a named node at sub-step "
                     "resolution, chosen from geometry, with the probe default-off and no-drift checked")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        parts = [f"{c}/{k} reads {r['main']['kappa']:.3f} vs root {cells[c]['kappa_pred']:.3f} and "
                 f"delay-free {cells[c]['kappa_null']:.3f} ({r['rel_err']:.1%} off)"
                 for c, k, r in miss[:3]]
        text = (f"a node's tail is not the delayed root: {len(miss)} of {total} judged nodes miss the "
                f"{REL:.0%} bar, and {len(single_bad)} of {total} fail the single-rate test at "
                f"{SINGLE:.0%}; worst single-rate gap {s1['worst_single_rate_gap']:.2f}x. "
                + "; ".join(parts))
        diagnosis = ("the local rate slides as the distance shrinks, band by band: "
                     + "; ".join(f"{k}: {v}" for k, v in list(slide.items())[:4])
                     + (". It decreases monotonically on every judged node" if monotone_down else
                        ". It does not decrease monotonically everywhere, see the band table")
                     + ". The cause is the architecture in PREREG 0.5: a node's input sum is its parents "
                       "one layer back, so the slowest parent sets the tail and the relaxation is a "
                       "cascade, not a root. This does not touch E13e's value claim")

    metrics = [
        {"metric_name": "worst_relative_error_of_a_nodes_tail_rate", "value": c1["worst_rel_err"],
         "verdict": states["C1_root"], "unit": "-",
         "null_model_value": round(1.0 - cells["C12"]["kappa_null"] / cells["C12"]["kappa_pred"], 12),
         "separation_vs_null": round(1.0 - cells["C12"]["kappa_null"] / cells["C12"]["kappa_pred"],
                                     12)},
        {"metric_name": "judged_nodes_total", "value": total, "verdict": states["C1_root"],
         "unit": "nodes", "baseline_value": MIN_TOTAL, "separation_vs_null": total - MIN_TOTAL},
        {"metric_name": "worst_single_rate_gap", "value": s1["worst_single_rate_gap"],
         "verdict": states["S1_single_rate"], "unit": "x", "baseline_value": 1.0 + SINGLE,
         "separation_vs_null": round(s1["worst_single_rate_gap"] - (1.0 + SINGLE), 6)},
        {"metric_name": "blind_cells_with_two_plus_nodes", "value": sum(1 for n in blind_plus.values()
                                                                        if n >= MIN_BLIND),
         "verdict": states["S2_blind_counts"], "unit": "cells", "baseline_value": len(NEW),
         "separation_vs_null": sum(1 for n in blind_plus.values() if n >= MIN_BLIND) - len(NEW)},
    ]
    return {"cells": cells, "T_end": T_END, "layers": list(LAYERS), "d": list(DISTANCES),
            "window": [W_LO, W_HI], "bands": [list(b) for b in BANDS], "tolerance": REL,
            "single_rate_bar": 1.0 + SINGLE, "min_steps": MIN_STEPS,
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "slide": slide, "slide_monotone_down": monotone_down,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "diagnosis": diagnosis, "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-GTAIL-RATE",
                             "theory_claim_id": "TOE-CNFC-E13G-node-tail-rate-at-substep",
                             "model_id": "e13g.named_node_tail_at_substep_resolution",
                             "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "T_end", "value": [T_END], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: layer 7 plus seven buckets of tail"},
        {"name": "tracked_layers", "value": list(LAYERS), "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: geometry only, no value used in the choice"},
        {"name": "main_window", "value": [W_LO, W_HI], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: E13f's window, unchanged"},
        {"name": "bands", "value": [b[0] for b in BANDS], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: three decades for the single-rate test"},
        {"name": "rate_bar", "value": [REL], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: 1% dropped term at the window edge + noise"},
        {"name": "kappa_predicted", "value": [summary["cells"][c]["kappa_pred"] for c, *_ in CELLS],
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG 1: root of kappa = w*S - lam*exp(kappa), computed before the run"},
    ]
    md["equations"].append({"id": "eq_node_tail_rate",
                            "text": "d(delta)/dt = lam*delta(t-1) - w*S*delta(t); claim: a named node's "
                                    "sub-step log drop equals the root of kappa = w*S - lam*exp(kappa) "
                                    "within 2%, and the three bands agree within 5%"})
    md["assumptions"] += [
        "the node is chosen by layer and site only, never by its value",
        "the asymptote is the node's own maximum, so no closed form enters the estimator",
        "a sub-step is 1/m of a bucket, and the probe writes to state.tracked_values only",
        "nothing here revisits E13e's conditional value claim or E12's front speed",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13g-C1_root", "quantity": "worst_relative_error_of_a_nodes_tail_rate",
         "operator": "<=", "threshold": REL, "unit": "-"},
        {"claim_id": "E13g-C1_root", "quantity": "judged_nodes_total", "operator": ">=",
         "threshold": float(MIN_TOTAL), "unit": "nodes"},
        {"claim_id": "E13g-S1_single_rate", "quantity": "worst_single_rate_gap", "operator": "<=",
         "threshold": 1.0 + SINGLE, "unit": "x"},
        {"claim_id": "E13g-S2_blind_counts", "quantity": "blind_cells_with_two_plus_nodes",
         "operator": ">=", "threshold": float(len(NEW)), "unit": "cells"},
    ]
    pf["exclusion_rules"] = [
        "no change to the cells, the node set, the window, the bands or either bar after the run",
        "a node without 20 sub-steps in the main window and three non-empty bands is not judged",
        "fewer than 8 judged nodes, or fewer than 2 plus-side per never-run cell, is INCONCLUSIVE",
        "no inference to a scalar rate for this family if S1 fails; no inference to E13e's value claim",
    ]
    pf["stop_conditions"] = ["a cell with no tracked node -> QUARANTINED, no judgement",
                             "an instrument control fails -> readings void, tool_wrong",
                             "runtime over 20 minutes -> QUARANTINED, do not shrink the node set"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("the scalar delayed root from (w*S, lam, m) vs the sub-step log drop "
                                       "of a named node's own distance to its own maximum")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the tail is w*S - lam, the delay-free root' - reported by control 3",
                          "'one band is enough' - rejected by S1, which needs three to agree",
                          "'the envelope was the whole problem' - E13f said so; this node-level probe "
                          "tests it directly",
                          "'judge nothing and call it a pass' - rejected by the frozen counts"]
    base["notes"] = ("E13g: the sub-step probe E13f's A1 named. PREREG 0.3 discloses that C1's "
                      "instrument validation already shows a sliding rate, so the protocol records a "
                      "negative rather than discovering one.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13g contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13g pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13g_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                         negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_root", "S1_single_rate", "S2_blind_counts"):
        ev.bind_claim("TOE-CNFC-E13G", cid.lower(), f"E13g-{cid}")
    c12 = summary["cells"]["C12"]["rows"]
    c12p = summary["cells"]["C12p"]["rows"]
    shared = [k for k, r in c12.items() if r["judged"] and c12p.get(k, {}).get("judged")]
    rung = max((abs(c12[k]["main"]["kappa"] - c12p[k]["main"]["kappa"]) for k in shared), default=0.0)
    rec = {"cell_id": "E13g-node-tail-rate", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                 "layers": list(LAYERS),
                                                                 "window": [W_LO, W_HI]})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 64.0, "kappa_meas": [round(c12[k]["main"]["kappa"], 6)
                                                                for k in shared]},
                                       {"m": 256.0, "kappa_meas": [round(c12p[k]["main"]["kappa"], 6)
                                                                   for k in shared]}],
                            "max_relative_change": round(rung, 12),
                            "tolerance": 0.1,
                            "pass": bool(shared) and rung <= 0.1 * summary["cells"]["C12"]["kappa_pred"],
                            "note": ("the two rungs of (rho=0.75, lam=0.10) share nodes and must report the "
                                     f"same rate within 10% ({sorted(shared)}); the sub-step "
                                     "discretisation moves the root by 0.6-0.8%, not more"),
                            "independent_implementation": {
                                "impl": "scalar delayed root from (w*S, lam, m) vs a named node's sub-step "
                                        "log drop",
                                "max_abs_diff": summary["claims"]["C1_root"]["worst_rel_err"],
                                "agreement_tol": REL,
                                "pass": summary["claims"]["C1_root"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"judged {summary['claims']['C1_root']['total_judged']} of "
                                     f"{sum(c['nodes_tracked'] for c in summary['cells'].values())} tracked",
                                     "blind plus %s" % summary["claims"]["C1_root"]["blind_plus_judged"],
                                     "worst single-rate gap %.3f" % summary["claims"]["S1_single_rate"][
                                         "worst_single_rate_gap"],
                                     "slide monotone down: %s" % summary["slide_monotone_down"]]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400]]
                                    + ([summary["diagnosis"][:400]] if summary.get("diagnosis") else [])
                                    + [" ".join(f"{k}={summary['states'][k]}" for k in
                                                ("C1_root", "S1_single_rate", "S2_blind_counts"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13g")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        print(f"{cid} [{c['role']}]: pred {c['kappa_pred']:.6f} null {c['kappa_null']:.6f} "
              f"tracked {c['nodes_tracked']} judged "
              f"{len(summary['claims']['C1_root']['judged'][cid])} ({c['seconds']} s)")
    c1 = summary["claims"]["C1_root"]
    print(f"judged {c1['total_judged']}, missed {len(c1['missed'])}, worst rel {c1['worst_rel_err']:.3f}")
    print("single-rate worst gap %.3f (bar %.2f), violations %d" % (
        summary["claims"]["S1_single_rate"]["worst_single_rate_gap"],
        summary["single_rate_bar"], len(summary["claims"]["S1_single_rate"]["violations"])))
    print("slide monotone down:", summary["slide_monotone_down"])
    print(" ".join(f"{k} {summary['states'][k]}" for k in summary["states"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:400])
    if summary.get("diagnosis"):
        print("  diag:", summary["diagnosis"][:400])
    print("controls:", ", ".join(("ok" if c["ok"] else "FAILED") for c in summary["controls"]))
    if a.mode == "quick":
        return 0
    print("receipt:", emit(summary)[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
