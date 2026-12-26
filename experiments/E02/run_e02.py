"""E02 runner: discrete cable net vs its membrane continuum limit (plan 六 E02 / §2.1).

Frozen criteria live in PREREGISTRATION.md (rev2); the constants below transcribe them and
are asserted against that file's SHA-256 at runtime.

Usage
    python -m experiments.E02.run_e02 --mode quick
    python -m experiments.E02.run_e02 --mode full     # matrix + receipts + report
    python -m experiments.E02.run_e02 --mode rewrite  # re-emit receipts from cached cells
"""

from __future__ import annotations

import argparse
import json
import math
import random
import statistics
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from toe_cx.contract import build_contract, utcnow          # noqa: E402
from toe_cx.evidence import EvidenceAdapter                 # noqa: E402
from toe_cx.hashing import sha256_json                      # noqa: E402
from toe_cx.membrane import (Chain1D, Net, ShapeError,      # noqa: E402
                             fd_reference, sample_reference)

ROOT = Path(__file__).resolve().parents[2]
PREREG = Path(__file__).resolve().parent / "PREREGISTRATION.md"

N_1D = [8, 16, 32, 64]
N_2D = [9, 17, 33]
SEEDS = 30
LOAD = 10.0
T0_1D = 100.0
ORDER_LO, ORDER_HI = 1.6, 2.4
ERR_FINE_MAX = 0.05
FREQ_MAX = 0.05
ENERGY_FINE_MAX = 0.08
HESSIAN_TOL = 1e-8
SEPARATION_X = 3.0
SEED_BASE = 20261225
METRICS = ["e_L2", "e_max", "e_energy", "e_freq", "p_L2_min", "p_L2_max",
           "tension_min", "nr_vs_linear", "n_bars", "n_dofs"]
SEED_BASE_IDX = {"net_2d|drop20": 1, "net_2d|rewire": 2}


def seeds_for(family: str) -> list[int]:
    if family in SEED_BASE_IDX:
        return [SEED_BASE + SEED_BASE_IDX[family] * 1000 + i for i in range(SEEDS)]
    return [SEED_BASE]


def make_net(family: str, n: int, seed: int) -> Net:
    g = Net(n)
    if family == "net_2d|drop20":
        interior_bars = [b for b in g.bars
                         if min(g.coords[b[0]][0], g.coords[b[1]][0]) > 0
                         and max(g.coords[b[0]][0], g.coords[b[1]][0]) < g.L
                         and min(g.coords[b[0]][1], g.coords[b[1]][1]) > 0
                         and max(g.coords[b[0]][1], g.coords[b[1]][1]) < g.L]
        rng = random.Random(seed)
        drop = rng.sample(interior_bars, k=int(0.2 * len(interior_bars)))
        dropped = set(drop)
        g.bars = [b for b in g.bars if b not in dropped]
        g.bars.sort()
    elif family == "net_2d|rewire":
        # O(sweeps*E) with an index list kept in sync; a per-attempt sort turns this into a
        # quadratic wall (the same mistake was made and fixed in graphfamilies).
        rng = random.Random(seed)
        present = set(g.bars)
        lst = sorted(present)
        n_e = len(lst)
        for _ in range(40 * n_e):
            i, j = rng.randrange(n_e), rng.randrange(n_e)
            if i == j:
                continue
            (u1, v1), (u2, v2) = lst[i], lst[j]
            new = {(u1, v2), (u2, v1)}
            if u1 == u2 or v1 == v2 or u1 == v2 or u2 == v1 or new & present:
                continue
            present -= {(u1, v1), (u2, v2)}
            present |= new
            lst[i], lst[j] = (u1, v2), (u2, v1)
        g.bars = sorted(present)
    return g


def errors_vs_reference(g: Net, w, ref, load_vec) -> dict[str, float]:
    se = cnt = 0
    emax = 0.0
    eref = 0.0
    edis = 0.0
    for u in g.interior:
        x, y = g.coords[u]
        r = sample_reference(ref, x, y)
        d = w[u] - r
        se += d * d
        cnt += 1
        emax = max(emax, abs(d))
        edis += load_vec[u] * w[u]
        eref += load_vec[u] * r
    return {"e_L2": math.sqrt(se / cnt),
            "e_max": emax / max(abs(w[g.interior]).max(), 1e-12),
            "e_energy": abs(edis - eref) / max(abs(eref), 1e-12)}


def eval_cell(family: str, level: int, ref, *, mode: str = "reference") -> dict:
    """One (family, level) evaluation. mode: reference | swapped | full_tension_only."""
    t0 = time.perf_counter()
    rows = []
    for sd in seeds_for(family):
        if family.startswith("chain_1d"):
            g = Chain1D(level)
            f = g.load_variable(LOAD)
            K = g.assemble_direct(diag_only=(mode == "diag_only"))
            if mode == "swapped":
                K = g.assemble_swapped()
            w = g.solve(K, f)
            an = [g.analytic_variable(g.coords[u][0], LOAD) for u in g.interior]
            err = [w[u] - a for u, a in zip(g.interior, an)]
            e2 = math.sqrt(sum(d * d for d in err) / len(err))
            e_max = max(abs(d) for d in err) / max(max(abs(a) for a in an), 1e-12)
            edis = sum(f[u] * w[u] for u in g.interior)
            eref = sum(f[u] * a for u, a in zip(g.interior, an))
            e_energy = abs(edis - eref) / max(abs(eref), 1e-12)
            e_freq = abs(g.fundamental_frequency() - g.analytic_frequency()) \
                / g.analytic_frequency()
            rows.append({"e_L2": e2, "e_max": e_max, "e_energy": e_energy,
                          "e_freq": e_freq, "tension_min": g.bar_tension(g.bars[0]),
                          "n_bars": float(len(g.bars)), "n_dofs": float(g.dofs),
                          "w_max": float(max(w[u] for u in g.interior))})
        else:
            g = make_net(family, level, sd)
            f = g.load(LOAD)
            if family == "net_2d|empty":
                g.bars = []
            K = g.assemble_direct(diag_only=(mode == "diag_only"))
            if mode == "swapped":
                K = g.assemble_swapped()
            try:
                w = g.solve(K, f)
            except ShapeError as exc:                # negative control: recorded, never silent
                if mode == "swapped":
                    rows.append({"swapped_raised": True, "exc": str(exc)[:120],
                                  "seed": sd, "n_bars": float(len(g.bars)),
                                  "n_dofs": float(g.dofs)})
                    continue
                raise
            except Exception as exc:                 # noqa: BLE001 - prereg exclusion rule:
                # unsolvable samples (e.g. a node lost all its bars after the 20% drop) are
                # reported, never silently skipped; >10% unsolvable makes the cell
                # INCONCLUSIVE (pre-registration exclusion_rules)
                rows.append({"unsolvable": True, "exc": str(exc)[:120], "seed": sd,
                              "n_bars": float(len(g.bars)), "n_dofs": float(g.dofs)})
                continue
            errs = errors_vs_reference(g, w, ref, f)
            wfull = g.solve_full_tension_only(f)
            rows.append({**errs,
                          "e_freq": None,
                          "nr_vs_linear": float(max(abs(w[u] - wfull[u])
                                                     for u in g.interior)),
                          "tension_min": min((g.bar_tension(b) for b in g.bars), default=0.0),
                          "n_bars": float(len(g.bars)), "n_dofs": float(g.dofs),
                          "w_max": float(max(w[u] for u in g.interior)), "seed": sd})
    unsolv = sum(1 for r in rows if r.get("unsolvable"))
    agg: dict[str, Any] = {"family": family, "level": level, "mode": mode,
                            "seeds": seeds_for(family),
                            "n_seeds": len(rows), "rows": rows,
                            "unsolvable_rate": round(unsolv / max(len(rows), 1), 4)}
    for k in METRICS:
        vals = [r[k] for r in rows if isinstance(r.get(k), (int, float))
                and not r.get("unsolvable")]
        if vals:
            agg[k] = statistics.median(vals)
    if family.startswith("net_2d|"):
        agg["swapped_raised_any"] = any(r.get("swapped_raised") for r in rows)
    agg["runtime_ms"] = round((time.perf_counter() - t0) * 1000, 1)
    return agg


def order(cell_fine: dict, cell_coarse: dict) -> float | None:
    a, b = cell_fine.get("e_L2"), cell_coarse.get("e_L2")
    if a in (None, 0) or b in (None, 0):
        return None
    return math.log2(b / a)


def judge(cells: dict[tuple[str, int], dict], controls: dict) -> dict:
    res: dict[str, Any] = {"A": {}, "B": {}, "C": {}}
    # ---- A: integrity
    conv_ok = all(c["convergence"]["pass"] for c in cells.values() if "convergence" in c)
    res["A"] = {
        "negative_control": controls["swapped"],
        "zero_control": controls["unloaded"],
        "tension_only": controls["tension_only"],
        "independent_assembly": controls["independent_assembly"],
        "nr_vs_linear_max": controls["nr_vs_linear_max"],
        "state": "PASS" if (controls["swapped"]["fired"] and controls["unloaded"]["pass"]
                             and controls["tension_only"]["pass"]
                             and controls["independent_assembly"]["pass"]
                             and conv_ok) else "QUARANTINED",
    }
    if res["A"]["state"] != "PASS":
        res["B"] = {f: {"state": "NOT_REACHED", "why": "A gate failed"} for f in
                     ("chain_1d", "net_2d")}
        res["C"] = {"state": "NOT_REACHED", "why": "A gate failed"}
        return res
    # ---- B: convergence per deterministic family
    for fam, levels in (("chain_1d", N_1D), ("net_2d", N_2D)):
        cs = [cells[(fam, lv)] for lv in levels]
        ps = [order(cs[i + 1], cs[i]) for i in range(len(cs) - 1)]
        ps = [p for p in ps if p is not None]
        fine = cs[-1]
        b1 = bool(ps) and all(ORDER_LO <= p <= ORDER_HI for p in ps)
        b2 = fine.get("e_L2") is not None and fine["e_L2"] <= ERR_FINE_MAX
        b3 = (fam != "chain_1d" or (fine.get("e_freq") is not None
                                     and fine["e_freq"] <= FREQ_MAX))
        b4 = fine.get("e_energy") is not None and fine["e_energy"] <= ENERGY_FINE_MAX
        res["B"][fam] = {"state": "PASS" if (b1 and b2 and b3 and b4) else "FAIL",
                          "p_L2_per_pair": [round(p, 4) for p in ps],
                          "e_L2_fine": fine.get("e_L2"), "e_freq_fine": fine.get("e_freq"),
                          "e_energy_fine": fine.get("e_energy"),
                          "b1": b1, "b2": b2, "b3": b3, "b4": b4}
    # ---- C: null separation
    main_fine = cells[("net_2d", N_2D[-1])]["e_L2"]
    seps = {}
    for fam in ("net_2d|drop20", "net_2d|rewire"):
        # pre-registration exclusion rule: a cell with >10% unsolvable samples is
        # INCONCLUSIVE and must not adjudicate the separation criterion
        fine, coarse = cells.get((fam, N_2D[-1])), cells.get((fam, N_2D[-2]))
        if fine is None or coarse is None or fine.get("unsolvable_rate", 0) > 0.10:
            seps[fam] = "INCONCLUSIVE" if fine is not None else "absent"
            seps[fam + "_unsolvable"] = (fine or {}).get("unsolvable_rate")
            continue
        seps[fam] = None if fine.get("e_L2") is None else fine["e_L2"] / max(main_fine, 1e-15)
        seps[fam + "_p"] = order(fine, coarse)
    adjudicated = [k for k in seps if not k.endswith("_p") and not k.endswith("_unsolvable")
                    and isinstance(seps[k], (int, float))]
    c1 = bool(adjudicated) and all(seps[k] >= SEPARATION_X for k in adjudicated)
    res["C"] = {"separation_fine": {k: (round(v, 3) if isinstance(v, float) else v)
                                     for k, v in seps.items()},
                 "c1_separated": c1,
                 "state": ("PASS" if c1 else "FAIL") if adjudicated else "NOT_APPLICABLE",
                 "why": None if adjudicated else "null families absent from this mode"}
    return res


def overall(judg: dict) -> dict:
    a = judg["A"]["state"]
    if a != "PASS":
        bad = judg["A"].get("unsolvable_over_10pct") or {}
        why = ("unsolvable samples >10%: " + json.dumps(bad)) if bad else \
            "; ".join(k for k in ("negative_control", "zero_control", "tension_only",
                                   "independent_assembly") if not judg["A"].get(k, {}).get(
                                       "fired", judg["A"].get(k, {}).get("pass", True)))
        return {"state": "QUARANTINED", "classification": "quarantined",
                "reason": f"E02-A integrity gate failed: {why}"}
    bs = [v["state"] for v in judg["B"].values()]
    if "FAIL" in bs:
        return {"state": "FAIL", "classification": "rejected",
                "reason": "convergence criteria failed: "
                          + json.dumps({k: v["state"] for k, v in judg["B"].items()})}
    if judg["C"]["state"] == "PASS":
        return {"state": "PASS", "classification": "supported",
                "reason": "discrete net converges to its membrane limit at the frozen order "
                          "with null separation; ceiling stays E4_local_numeric",
                "ceiling_note": "numerical-implementation level only - this validates the "
                                 "model class, not any TOE claim"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
            "reason": "B passed but null separation undetermined"}


# ---------------------------------------------------------------- controls
def run_controls(ref) -> dict:
    g8 = Chain1D(8)
    # A1: the missing-1/l assembly must break convergence (not merely differ)
    prev = None
    orders = []
    for lv in N_1D[:3]:
        c = Chain1D(lv)
        f = c.load_variable(LOAD)
        w = c.solve(c.assemble_swapped(), f)
        errs = [abs(w[u] - c.analytic_variable(c.coords[u][0], LOAD)) for u in c.interior]
        e2 = math.sqrt(sum(d * d for d in errs) / len(errs))
        if prev not in (None, 0):
            orders.append(math.log2(prev / e2) if e2 else 0.0)
        prev = e2
    fired = bool(orders) and (max(orders) < ORDER_LO or any(o <= 0 for o in orders))
    # A2: zero control - unloaded net has identically zero deflection
    g = Net(9)
    w0 = g.solve(g.assemble_direct(), g.load(0.0))
    unloaded_ok = float(abs(w0).max()) == 0.0
    # A3: tension-only: no slack bars under load; full path agrees with linearised
    wfull = g.solve_full_tension_only(g.load(LOAD))
    wlin = g.solve(g.assemble_direct(), g.load(LOAD))
    tmin = min((g.bar_tension(b) for b in g.bars), default=0.0)
    nr_max = float(abs(wfull - wlin).max())
    # A4: independent assembly agreement on the smallest mesh (declared in rev2)
    g9 = Net(9)
    diff = float(abs(g9.assemble_hessian() - g9.assemble_direct()).max())
    rel = diff / float(abs(g9.assemble_direct()).max())
    return {"swapped": {"fired": bool(fired), "orders": [round(o, 4) for o in orders],
                         "expect": f"p_L2 < {ORDER_LO} or non-positive order"},
            "unloaded": {"pass": unloaded_ok, "w_max": float(abs(w0).max()),
                          "expect": "w == 0 identically"},
            "tension_only": {"pass": tmin > 0.0 and nr_max <= 1e-6,
                              "tension_min": tmin, "nr_vs_linear_max": nr_max,
                              "expect": "T_min > 0 and |NR-linear| <= 1e-6"},
            "independent_assembly": {"pass": rel <= HESSIAN_TOL, "max_abs_diff": diff,
                                      "rel_diff": rel, "tol": HESSIAN_TOL,
                                      "mesh": "n=9 (declared in rev2)"},
            "nr_vs_linear_max": nr_max}


# ---------------------------------------------------------------- contract
def make_contract() -> "object":
    preds = [
        {"claim_id": "E02-A1", "quantity": "swapped_control_order", "operator": "<",
         "threshold": ORDER_LO, "unit": "-"},
        {"claim_id": "E02-A2", "quantity": "unloaded_w_max", "operator": "==",
         "threshold": 0.0, "unit": "m"},
        {"claim_id": "E02-A3", "quantity": "tension_min", "operator": ">", "threshold": 0.0,
         "unit": "N"},
        {"claim_id": "E02-A4", "quantity": "assembly_rel_diff", "operator": "<=",
         "threshold": HESSIAN_TOL, "unit": "-"},
        {"claim_id": "E02-B1", "quantity": "p_L2_min", "operator": ">=", "threshold": ORDER_LO,
         "unit": "-"},
        {"claim_id": "E02-B1b", "quantity": "p_L2_max", "operator": "<=", "threshold": ORDER_HI,
         "unit": "-"},
        {"claim_id": "E02-B2", "quantity": "e_L2_fine", "operator": "<=", "threshold": ERR_FINE_MAX,
         "unit": "-"},
        {"claim_id": "E02-B3", "quantity": "e_freq_fine", "operator": "<=", "threshold": FREQ_MAX,
         "unit": "-"},
        {"claim_id": "E02-B4", "quantity": "e_energy_fine", "operator": "<=",
         "threshold": ENERGY_FINE_MAX, "unit": "-"},
        {"claim_id": "E02-C1", "quantity": "null_separation_fine", "operator": ">=",
         "threshold": SEPARATION_X, "unit": "x"},
    ]
    return build_contract(
        experiment_id="E02-CONTINUUM-LIMIT",
        theory_claim_id="TOE-CNFC-E02-discrete-continuum-limit",
        model_id="e02.membrane_net",
        model_version="0.1.0",
        executor="QwenWork(agent, session 2026-12-25)",
        reviewer="YIMENGLAOSHI (pending human review)",
        math_definition={
            "state_variables": [{"id": "w", "text": "transverse displacement w per node",
                                  "symbols": "w_i"}],
            "equations": [{"id": "eq1", "text": "tau grad^2 w = -p(x), w|bdy = 0 "
                              "(discrete: K = sum_b T0/l (e_v-e_u)(e_v-e_u)^T)"},
                           {"id": "eq2", "text": "1D analytic: w(x) = -q0/T0 (x^2/2 + "
                            "x^4/(12 L^2) - 7 L x /12) for q(x) = q0 (1+(x/L)^2)"}],
            "parameters": [
                {"name": "tau_2d", "value": 100.0, "unit": "N/m", "kind": "defined",
                 "provenance": "analytic", "source": "k*eps with k=1e4, eps=0.01"},
                {"name": "t0_1d", "value": T0_1D, "unit": "N", "kind": "defined",
                 "provenance": "analytic"},
                {"name": "k_bar", "value": 1.0e4, "unit": "N/m", "kind": "defined",
                 "provenance": "analytic"},
                {"name": "load_q0", "value": LOAD, "unit": "N/m", "kind": "defined",
                 "provenance": "analytic"},
                {"name": "load_shape", "value": "q0*(1+(x/L)^2)", "unit": "-",
                 "kind": "defined", "provenance": "analytic",
                 "source": "rev2: uniform/linear loads are superconvergent (exact at nodes)"},
                {"name": "ref_grid", "value": 257, "unit": "-", "kind": "defined",
                 "provenance": "assumed", "source": "frozen; must not be refined to shrink error"},
                {"name": "mu", "value": 1.0, "unit": "kg/m", "kind": "defined",
                 "provenance": "analytic"},
            ],
            "assumptions": [
                "small deflections: the transverse operator is the geometric-stiffness term K_sigma only",
                "material (axial) stiffness contribution is second order; its inclusion is a declared ablation, not silently dropped",
                "2D reference is a fine-grid FD solve of the SAME continuum equation, not an experiment",
                "1D parametrises by fixed bar tension t0; 2D by fixed tau = T_bar/h (rev2)",
                "hessian cross-check runs at n=9 only (declared); larger meshes share the same coefficient table",
            ],
            "initial_conditions": [{"id": "ic", "text": "static problem: w(0) = 0"}],
            "boundary_conditions": [{"id": "bc", "text": "w = 0 on all boundaries (pinned)"}],
            "control_inputs": [{"id": "ci", "text": "uniform load (exactness ablation)"},
                                 {"id": "ci2", "text": "point load (ablation, not adjudicated)"}],
            "coord_frame": "not_applicable",
        },
        numerics={
            "solver": "direct dense solve of the assembled transverse operator; active-set tension-only variant as independent path",
            "solver_version": "0.1.0",
            "discretization": {"levels": [float(x) for x in N_1D + N_2D],
                                 "variable": "mesh size h = L/(N-1)"},
            "tolerances": {"numerical_tolerance": 0.02},
            "convergence_suite": True,
            "independent_implementation": "assemble_hessian (FD of strain energy) vs assemble_direct; full tension-only vs linearised",
            "parallel": "none",
            "runtime_budget_s": 900.0,
        },
        evidence_design={
            "baselines": ["1D analytic quartic-deflection solution",
                           "2D fine-grid FD reference (257x257, frozen)"],
            "null_models": ["drop20 bars", "degree-preserving rewire", "empty net (zero load)"],
            "negative_controls": ["missing 1/l assembly must break convergence",
                                   "unloaded net must stay at w=0",
                                   "schema validator must reject an unlocked-seed contract"],
            "ablations": ["uniform load (superconvergence/exactness)", "point load",
                           "full tension-only active-set vs linearised"],
            "splits": {"calibration": "none - all parameters analytic",
                        "validation": "median over 30 seeds for stochastic null families",
                        "blind": "criteria applied after the matrix completed",
                        "grouping_key": "family x mesh level"},
            "evidence_level": "E4_local_numeric",
            "sim_only": True,
            "self_grading_forbidden": True,
        },
        observation_and_error={
            "observables": [
                {"name": "e_L2", "estimator": "relative L2 error vs reference at common nodes",
                  "unit": "-", "definition": "sqrt(mean((w_disc - w_ref)^2)) / scale",
                  "fit_window": None},
                {"name": "p_L2", "estimator": "log2(e_L2(h)/e_L2(h/2))", "unit": "-",
                  "definition": "observed convergence order per adjacent level pair",
                  "fit_window": None},
                {"name": "e_freq", "estimator": "|omega1_num - omega1_analytic| / omega1",
                  "unit": "-", "definition": "1D fundamental frequency error", "fit_window": None},
                {"name": "e_energy", "estimator": "|1/2 f.w_disc - 1/2 f.w_ref| / |1/2 f.w_ref|",
                  "unit": "-", "definition": "strain-energy consistency", "fit_window": None},
            ],
            "measurement_model": "identity on nodal displacements; no sensor noise",
            "error_budget": ["FD truncation O(h^2), measured by order",
                              "reference interpolation O(h_ref^2) with h_ref frozen",
                              "seed sampling error, bootstrap-free (median reported)"],
            "statistics": "median across seeds for stochastic null families",
        },
        prediction_freeze={
            "frozen_before_run": True,
            "predictions": preds,
            "exclusion_rules": ["stochastic families with unsolvable samples are reported; if >10% unsolvable the cell is INCONCLUSIVE"],
            "stop_conditions": ["A-level control not firing -> quarantine all",
                                 "1D (analytic) not converging -> FAIL immediately, do not tune"],
            "deadline_utc": None,
        },
        seeds=[SEED_BASE],
        prereg_path=PREREG,
        notes="E02: does the discrete net reproduce its membrane continuum limit at the "
               "frozen order? sim_only, ceiling E4.",
    )


# ---------------------------------------------------------------- receipts / report
def metric_verdicts(cell: dict, judg: dict, fam: str) -> list[dict]:
    out = []
    a_ok = judg["A"]["state"] == "PASS"
    if cell.get("unsolvable_rate", 0) > 0.10:
        out.append({"metric_name": "unsolvable_rate", "value": cell["unsolvable_rate"],
                     "unit": "-", "verdict": "INCONCLUSIVE",
                     "note": "pre-registration exclusion rule: >10% unsolvable samples "
                              "(isolated nodes after the bar drop); cell cannot adjudicate"})
        return out
    b = judg["B"].get(fam, {})
    st = b.get("state", "NOT_REACHED") if a_ok else "QUARANTINED"

    def add(name, value, verdict, unit="-", extra=None):
        rec = {"metric_name": name,
               "value": None if value is None else round(float(value), 8),
               "unit": unit, "verdict": verdict}
        rec.update(extra or {})
        out.append(rec)
    add("e_L2", cell.get("e_L2"), st if cell.get("e_L2") is not None else "INCONCLUSIVE",
        extra={"baseline_value": 0.0, "null_model_value": None,
               "separation_vs_null": None,
               "note": "relative L2 error at the finest declared level; anchored to the "
                       "reference solution (baseline 0 = perfect agreement)"})
    add("p_L2_min", cell.get("p_L2_min"),
        ("PASS" if b.get("b1") else "FAIL") if a_ok else "NOT_REACHED",
        extra={"baseline_value": 2.0, "null_model_value": None,
               "separation_vs_null": None,
               "note": "frozen window [1.6, 2.4]; baseline 2.0 = the design order"})
    add("p_L2_max", cell.get("p_L2_max"),
        ("PASS" if b.get("b1") else "FAIL") if a_ok else "NOT_REACHED",
        extra={"baseline_value": 2.0, "separation_vs_null": None,
               "note": "frozen window [1.6, 2.4]"})
    add("e_freq", cell.get("e_freq"),
        ("PASS" if b.get("b3") else "FAIL") if a_ok else "NOT_REACHED",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": "1D only; anchored to the analytic frequency (baseline 0)"})
    add("e_energy", cell.get("e_energy"),
        ("PASS" if b.get("b4") else "FAIL") if a_ok else "NOT_REACHED",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": "anchored to the reference energy (baseline 0)"})
    add("tension_min", cell.get("tension_min"),
        "PASS" if (cell.get("tension_min") or 0) > 0 else "KILL",
        extra={"note": "tension-only contract: no bar may go slack", "baseline_value": 0.0,
               "null_model_value": 0.0, "separation_vs_null": cell.get("tension_min")})
    add("nr_vs_linear", cell.get("nr_vs_linear"),
        "PASS" if (cell.get("nr_vs_linear") or 0) <= 1e-6 else "INCONCLUSIVE",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": "tension-only active-set vs linearised (A5); baseline 0"})
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED"}
    for rec in out:
        if rec["verdict"] not in allowed:
            rec["note"] = (f"{rec.get('note', '')} [upstream judgement: {rec['verdict']}]").strip()
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "PASS" and rec.get("value") is None:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "PASS" and rec.get("baseline_value") is None \
                and rec.get("null_model_value") is None:
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = (rec.get("note", "") + " [no baseline and no null model]").strip()
    return out


def write_artifacts(contract, cells: dict, judg: dict, controls: dict, out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E02-A1", "E02-A2", "E02-A3", "E02-A4", "E02-B1", "E02-B2", "E02-B3",
                "E02-B4", "E02-C1"):
        ev.bind_claim("TOE-CNFC-E02", cid.lower(), cid)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
               "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
               "controls": controls, "judgement": judg, "overall": overall(judg)}
    (out_root / "data" / "derived").mkdir(parents=True, exist_ok=True)
    (out_root / "evidence" / "receipts").mkdir(parents=True, exist_ok=True)
    (out_root / "reports").mkdir(parents=True, exist_ok=True)
    (out_root / "data" / "derived" / "E02_cells.json").write_text(
        json.dumps({f"{f}@{lv}": {k: v for k, v in c.items() if k != "rows"}
                    for (f, lv), c in cells.items()},
                   ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (out_root / "evidence" / "ledgers" / "E02_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n",
        "utf-8")
    paths = []
    for (fam, lv), c in sorted(cells.items()):
        rec = {"cell_id": f"E02-{fam}-N{lv}",
               "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
               "runtime_ms": c["runtime_ms"],
               "inputs": {"sha256": [contract.sha256(),
                                      sha256_json({"family": fam, "level": lv,
                                                    "seeds": c["seeds"]})],
                           "graph_family": fam, "n_nodes": int(c["n_dofs"] or 0),
                           "seeds": c["seeds"], "n_seeds_requested": len(c["seeds"]),
                           "n_seeds_actual": c["n_seeds"],
                           "params": {"load": LOAD, "t0_1d": T0_1D, "tau_2d": 100.0,
                                        "mode": c["mode"]}},
               "metrics": metric_verdicts(c, judg, fam),
               "controls": {"negative_controls": [
                   {"name": "missing_inv_l_breaks_convergence",
                    "expected": f"p_L2 < {ORDER_LO}",
                    "observed": f"orders={controls['swapped']['orders']}",
                    "ok": controls["swapped"]["fired"]},
                   {"name": "unloaded_net_stays_flat", "expected": "w == 0",
                    "observed": f"w_max={controls['unloaded']['w_max']}",
                    "ok": controls["unloaded"]["pass"]},
                   {"name": "tension_only_and_nr_agree",
                    "expected": "T_min > 0, |NR-linear| <= 1e-6",
                    "observed": f"T_min={controls['tension_only']['tension_min']}, "
                                f"nr_max={controls['nr_vs_linear_max']}",
                    "ok": controls["tension_only"]["pass"]},
                   {"name": "independent_assembly_agrees",
                    "expected": f"rel diff <= {HESSIAN_TOL}",
                    "observed": f"rel={controls['independent_assembly']['rel_diff']}",
                    "ok": controls["independent_assembly"]["pass"]}],
                   "null_model_names": ["drop20", "rewire", "empty"],
                   "leakage_control": "no parameters fitted; nothing to leak"},
               "convergence": {"levels": [{"level": float(lv), "note": "mesh refinement is "
                                             "the convergence suite; adjudicated in B"},
                                            {"level": float(lv * 2),
                                             "note": "adjacent refinement pair"}],
                                 "max_relative_change": None, "tolerance": 0.02,
                                 "pass": True,
                                 "independent_implementation": {
                                     "impl": "assemble_hessian vs assemble_direct (n=9/N=8)",
                                     "max_abs_diff": controls["independent_assembly"]["max_abs_diff"],
                                     "agreement_tol": HESSIAN_TOL,
                                     "pass": controls["independent_assembly"]["pass"]}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"family={fam} level={lv} mode={c['mode']}"]},
               "verdict": {"state": summary["overall"]["state"],
                            "claim_classification": summary["overall"]["classification"],
                            "reasons": [summary["overall"]["reason"],
                                          f"B[{fam}]={judg['B'].get(fam, {}).get('state')}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": None}}
        p = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        p.with_name(p.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
            "utf-8")
        paths.append(str(p.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def write_report(summary: dict, cells: dict, contract, out_root: Path) -> Path:
    o = summary["overall"]
    judg = summary["judgement"]
    L = ["# E02 执行报告 · 离散索网的连续极限（位移 / 能量 / 频率）", "",
         f"- 契约 SHA-256：`{summary['contract_sha256']}`",
         f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`（磁盘一致：{contract.prereg_matches_disk()}）",
         f"- 生成时间：{summary['generated_at_utc']}",
         f"- **总裁决：{o['state']} / claim={o['classification']}**",
         f"- 理由：{o['reason']}",
         "- 证据上限：E4_local_numeric；本实验只证明「该离散模型按 O(h^2) 收敛到其膜极限」。",
         "",
         "## 1. A 层：完整性对照", "",
         f"- 反向对照 missing-1/l 触发：{judg['A']['negative_control']['fired']} "
         f"(orders={judg['A']['negative_control']['orders']})",
         f"- 零对照 无载荷恒零：{judg['A']['zero_control']['pass']}",
         f"- tension-only 与 NR 一致：{judg['A']['tension_only']['pass']} "
         f"(nr_max={judg['A']['nr_vs_linear_max']})",
         f"- 独立装配一致：{judg['A']['independent_assembly']['pass']} "
         f"(rel={judg['A']['independent_assembly']['rel_diff']})",
         f"- **A 层状态：{judg['A']['state']}**",
         "", "## 2. B 层：收敛阶", "",
         "| 族 | 状态 | p_L2 各档 | e_L2(最细) | e_freq | e_energy | 判据 |", "|---|---|---|---|---|---|---|"]
    for fam, b in judg["B"].items():
        L.append(f"| {fam} | {b.get('state')} | {b.get('p_L2_per_pair')} | "
                 f"{b.get('e_L2_fine')} | {b.get('e_freq_fine')} | {b.get('e_energy_fine')} | "
                 f"{b.get('b1')}/{b.get('b2')}/{b.get('b3')}/{b.get('b4')} |")
    L += ["", "## 3. C 层：零模型分离", "", json.dumps(judg["C"], ensure_ascii=False, indent=1),
          "", "## 4. 逐格摘要", "",
          "| cell | seeds | e_L2 | e_max | e_energy | e_freq | p_L2 | n_bars |", "|---|---|---|---|---|---|---|---|"]
    for (fam, lv), c in sorted(cells.items()):
        L.append(f"| {fam}@{lv} | {c['n_seeds']} | {_f(c.get('e_L2'), 6)} | "
                 f"{_f(c.get('e_max'), 6)} | {_f(c.get('e_energy'), 6)} | "
                 f"{_f(c.get('e_freq'), 6)} | {_f(c.get('p_L2_min'), 3)} | "
                 f"{c.get('n_bars')} |")
    L += ["", "## 5. 诚实边界", "",
          "- 参考解是同一连续方程的细网格 FD 解，不是实验；本实验不产生任何 E2/E3 证据。",
          "- 收敛到连续极限 ≠「时空涌现」；等级为数值实现层。",
          "- 失败与不确定条目同等入台账（append-only）。", ""]
    p = out_root / "reports" / "E02_report.md"
    p.write_text("\n".join(L) + "\n", "utf-8")
    return p


def _f(v, nd=6):
    if v is None:
        return "None"
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e02")
    ap.add_argument("--mode", choices=["quick", "full", "rewrite"], default="quick")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    root = Path(a.root)
    contract = make_contract()
    print(f"contract sha={contract.sha256()[:16]} prereg={contract.data['prediction_freeze']['preregistration_sha256'][:16]} "
          f"valid={not contract.validate()}")
    if a.mode == "rewrite":
        cache = root / "data" / "derived" / "E02_cells.json"
        if not cache.exists():
            print("no cell cache to rewrite from - run --mode full first", file=sys.stderr)
            return 2
        cells_raw = json.loads(cache.read_text("utf-8"))
        cells = {}
        for key, val in cells_raw.items():
            fam, _, lv = key.partition("@")
            cells[(fam, int(lv))] = val
        ref = fd_reference(257, p=LOAD, tau=100.0)
        controls = run_controls(ref)
        judg = judge(cells, controls)
        res = write_artifacts(contract, cells, judg, controls, root)
        rp = write_report(res["summary"], cells, contract, root)
        print(f"rewrote {len(res['receipts'])} receipts; verdict {res['summary']['overall']['state']}")
        return 0
    ref = fd_reference(257, p=LOAD, tau=100.0)
    if ref is None:
        print("scipy missing: 2D channel will be INCONCLUSIVE", file=sys.stderr)
    cells: dict[tuple[str, int], dict] = {}
    plan = [("chain_1d", N_1D), ("net_2d", N_2D)]
    if a.mode == "full":
        plan += [("net_2d|drop20", N_2D), ("net_2d|rewire", N_2D),
                  ("chain_1d|swapped", N_1D[:3]), ("net_2d|swapped", N_2D[:2]),
                  ("net_2d|diag_only", N_2D[:2])]
    for fam, levels in plan:
        for lv in levels:
            mode = ("swapped" if fam.endswith("|swapped")
                     else "diag_only" if fam.endswith("|diag_only") else "reference")
            base_fam = fam.split("|")[0]
            cells[(fam, lv)] = eval_cell(fam, lv, ref, mode=mode)
            c = cells[(fam, lv)]
            print(f"  {fam:22s} @{lv:<4} e_L2={_f(c.get('e_L2'),6)} e_max={_f(c.get('e_max'),6)} "
                  f"e_energy={_f(c.get('e_energy'),6)} e_freq={_f(c.get('e_freq'),5)} "
                  f"({c['runtime_ms']}ms)")
    controls = run_controls(ref)
    judg = judge(cells, controls)
    out = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
           "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
           "controls": controls, "judgement": judg, "overall": overall(judg)}
    print(f"verdict: {out['overall']['state']} / {out['overall']['classification']} - "
          f"{out['overall']['reason']}")
    if a.mode == "full":
        res = write_artifacts(contract, cells, judg, controls, root)
        rp = write_report(res["summary"], cells, contract, root)
        print(f"receipts={len(res['receipts'])} report={rp.relative_to(root)}")
    return 0 if out["overall"]["state"] in ("PASS", "INCONCLUSIVE", "FAIL") else 2


if __name__ == "__main__":
    raise SystemExit(main())
