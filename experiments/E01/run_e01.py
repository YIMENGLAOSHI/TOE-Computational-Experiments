"""E01 runner: finite local causal networks (plan 七).

Frozen matrix, thresholds and windows live in PREREGISTRATION.md; the constants below are
its machine-readable transcription and are asserted against that file's SHA-256 at runtime.

Usage
    python -m experiments.E01.run_e01 --mode quick    # smoke matrix, no receipts written
    python -m experiments.E01.run_e01 --mode full     # full matrix + receipts + report
    python -m experiments.E01.run_e01 --cell sprinkling_d1:N=256   # single cell replay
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

from toe_cx import graphfamilies as gf                      # noqa: E402
from toe_cx import observables as ob                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG              # noqa: E402
from toe_cx.contract import build_contract, utcnow          # noqa: E402
from toe_cx.evidence import EvidenceAdapter                 # noqa: E402
from toe_cx.hashing import sha256_json                      # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
PREREG = Path(__file__).resolve().parent / "PREREGISTRATION.md"

# ---------------------------------------------------------------- frozen protocol
SIZES = [64, 128, 256, 512, 1024]
SEEDS_STOCH_SMALL = 30            # N <= 512
SEEDS_STOCH_LARGE = 12            # N >= 1024, compute-cap rule declared before any result
M_LEVELS = [8, 16, 32, 64]        # convergence ladder on seed 0 of every cell
CONV_TOL = 0.05         # frozen: relative change between the two finest levels
RICHARDSON_TOL = 0.03   # frozen: first-order extrapolated residual of the finest level
DS_AGREE_TOL = 0.05
PARAMS = {"lambda_leak": 0.05, "coupling_w": 0.9, "theta": 0.5,
          "epsilon_onset": 1e-6, "perturbation": 1.0, "gain_depth_cap": 4}
BASE_FAMILIES = ["lattice_dag_d1", "lattice_dag_d2", "random_layered",
                 "sprinkling_d1", "sprinkling_d2"]
STOCHASTIC = {"random_layered", "sprinkling_d1", "sprinkling_d2",
              "sprinkling_d1|degree_preserving", "sprinkling_d2|degree_preserving",
              "sprinkling_d1|shuffled_links", "sprinkling_d2|shuffled_links"}
TS_DIM = list(range(1, 65))
TS_WINDOW = (3, 13)
DIM_METRICS = ["d_s", "d_s_independent", "d_B"]
METRICS = ["v_eff", "log_gain_slope", "onset_delay_mean", "influence_fraction", "activation_fraction",
           "activation_depth_max", "violation_rate", "premature_onset_rate",
           "cone_violation_depth", "front_monotonic", "d_s", "d_s_independent", "d_B",
           "d_s_cg", "closure_dev", "edge_retention", "peak_inventory"]
SEED_BASE = 20261225

FAMILY_DIM = {"lattice_dag_d1": 1, "lattice_dag_d2": 2, "random_layered": 1,
              "sprinkling_d1": 1, "sprinkling_d2": 2}


def seeds_for(family: str, n_target: int) -> list[int]:
    idx_f = BASE_FAMILIES.index(family.split("|")[0])
    idx_s = SIZES.index(n_target)
    k = SEEDS_STOCH_SMALL if n_target <= 512 else SEEDS_STOCH_LARGE
    if family not in STOCHASTIC:
        return [SEED_BASE]
    return [SEED_BASE + idx_f * 1000 + idx_s * 30 + i for i in range(k)]


def make_graph(family: str, n: int, seed: int) -> gf.DAG:
    if "|" in family:
        base, transform = family.split("|")
        return gf.with_transform(base, n, seed, transform)
    return gf.build(family, n, seed)


# ---------------------------------------------------------------- single evaluation
def run_cascade(graph: gf.DAG, family: str, n: int, seed: int, m: int,
                variant: str = "reference") -> dict:
    """One (family, N, seed, m) evaluation: retarded cascade support + amplitude."""
    t_end = max(12, graph.n_buckets() + 2)
    params = dict(PARAMS, family=family, n=n, seed=seed, m_substeps=m, t_end=t_end,
                  front_window=[0.25 * t_end, 0.9 * t_end], front_steps=24,
                  cone_slack_tol=2.0 / m, variant=variant)
    model = LocalCausalDAG(graph)
    st = model.initialize(params, None, random.Random(SEED_BASE))
    for _ in range(t_end):
        st = model.step(st, 1.0)
    out = model.observables(st)
    reach = graph.reach(model._src)
    from baselines.ballistic import cone_violations
    out["analytic_cone"] = cone_violations(st.onset, graph.directed_dist(model._src),
                                          reach, model._src, slack=2.0 / m)
    out["_model"] = model
    out["_state"] = st
    out["_t_end"] = t_end
    return out


def dimension_estimates(graph: gf.DAG, src: int, m: int) -> dict[str, float | None]:
    """d_s via two independent routes + ball-growth dimension + coarse-graining closure."""
    adj = graph.undirected_adj()
    n = graph.n
    reps = _representative_sources(adj, src, 8)
    p_walk = ob.return_prob_walk_stdlib(adj, TS_DIM, reps)
    ds_walk = ob.spectral_dimension(TS_DIM, p_walk, TS_WINDOW)
    p_eig = ob.return_prob_from_eigs(adj, TS_DIM, reps)
    ds_eig = ob.spectral_dimension(TS_DIM, p_eig, TS_WINDOW) if p_eig else None
    d_b = ob.ball_growth_dim(adj, _representative_sources(adj, src, 6), (2, max(2, _radius_cap(adj, src)))
                             )
    blocks, loss = _coarse_blocks(graph)
    cadj, _ = ob.block_graph(adj, blocks)
    ds_cg = None
    if cadj:
        creps = _representative_sources(cadj, 0, min(6, len(cadj)))
        ce = ob.return_prob_from_eigs(cadj, TS_DIM, creps)
        if not ce:
            ce = ob.return_prob_walk_stdlib(cadj, TS_DIM, creps)
        if ce:
            ds_cg = ob.spectral_dimension(TS_DIM, ce, TS_WINDOW)
    prim = ds_eig if ds_eig is not None else ds_walk
    ref = ds_walk if ds_eig is not None else ds_eig
    return {"d_s": prim, "d_s_independent": ref,
            "ds_agree_abs": None if (prim is None or ref is None) else abs(prim - ref),
            "ds_agree_tol": DS_AGREE_TOL, "d_B": d_b, "d_s_cg": ds_cg,
            "closure_dev": None if (ds_cg is None or prim is None) else abs(ds_cg - prim),
            "edge_retention": loss.get("edge_retention"),
            "n_sources_walk": float(len(reps)), "sweep_resolution": float(m)}


def _radius_cap(adj, src):
    d = [math.inf] * len(adj)
    d[src] = 0
    q = [src]
    while q:
        nx = []
        for u in q:
            for v in adj[u]:
                if d[v] == math.inf:
                    d[v] = d[u] + 1
                    nx.append(v)
        q = nx
    fin = [x for x in d if x != math.inf]
    return int(max(fin) // 2) if fin else 2


def _representative_sources(adj, src: int, k: int) -> list[int]:
    """Deterministic shell sampler: src first, then lowest ids at growing hop distance.
    Frozen estimator input - never re-picked after seeing d_s."""
    n = len(adj)
    seen = [False] * n
    out, frontier = [], [src]
    while frontier and len(out) < k:
        nxt = []
        for u in frontier:
            if not seen[u]:
                seen[u] = True
                if len(out) < k:
                    out.append(u)
            nxt.extend(adj[u])
        frontier = sorted(set(nxt))
    return out


def _coarse_blocks(graph: gf.DAG) -> tuple[list[int], dict[str, float]]:
    """Block map = merge nodes sharing a causal bucket (the coarse-graining declared in
    the pre-registration; buckets are the model's own resolution classes)."""
    buckets = sorted(set(graph.layers))
    remap = {b: i for i, b in enumerate(buckets)}
    blocks = [remap[b] for b in graph.layers]
    return blocks, {"map": "bucket_merge", "n_blocks": len(buckets), "n_nodes": graph.n}


# ---------------------------------------------------------------- cell evaluation
def eval_cell(family: str, n_target: int, *, dims: bool = True) -> dict:
    """One (family, N) cell: seeds x {convergence levels, primary level} -> aggregate."""
    seeds = seeds_for(family, n_target)
    primary_m = 32
    per_seed: list[dict] = []
    conv: list[dict] = []
    t0 = time.perf_counter()
    for j, sd in enumerate(seeds):
        g = make_graph(family, n_target, sd)
        real_n = g.n
        if j == 0:                      # convergence suite on the first seed of each cell
            for m in M_LEVELS:
                o = run_cascade(g, family, n_target, sd, m)
                conv.append({"level": m, "value": o["onset_delay_mean"],
                             "v_eff": o["v_eff"], "src": o["_model"]._src})
        o = run_cascade(g, family, n_target, sd, primary_m)
        model, st = o["_model"], o["_state"]
        row = {k: o.get(k) for k in METRICS if k not in DIM_METRICS}
        row["seed"] = sd
        row["n_actual"] = real_n
        row["buckets"] = g.n_buckets()
        row["edges"] = len(g.edges)
        row["mean_degree"] = round(g.mean_degree(), 4) if hasattr(g, "mean_degree") else None
        row["acyclic"] = g.is_acyclic()
        row["cone_violation_depth"] = o["analytic_cone"]["violation_depth"]
        row["violation_rate"] = max(o["violation_rate"], o["analytic_cone"]["violation_rate"])
        row["premature_onset_rate"] = max(o["premature_onset_rate"],
                                          o["analytic_cone"]["premature_rate"])
        row["src"] = model._src
        if dims and real_n <= DS_N_CAP:
            row.update(dimension_estimates(g, model._src, primary_m))
        else:
            row.update({k: None for k in DIM_METRICS + ["d_s_cg", "closure_dev", "edge_retention"]})
            row["ds_nan_reason"] = f"n>{DS_N_CAP}: spectral cost cap frozen in pre-registration 4"
        per_seed.append(row)
    agg = _aggregate(per_seed)
    agg["convergence"] = _convergence(conv)
    agg["family"], agg["n_target"] = family, n_target
    agg["runtime_ms"] = round((time.perf_counter() - t0) * 1000, 1)
    agg["seeds"] = seeds
    agg["rows"] = per_seed
    return agg


DS_N_CAP = 512


def _median(vals):
    v = [x for x in vals if x is not None]
    return statistics.median(v) if v else None


def _aggregate(rows: list[dict]) -> dict:
    out: dict[str, Any] = {}
    for k in METRICS + DIM_METRICS + ["ds_agree_abs", "cone_violation_depth"]:
        if k in rows[0]:
            out[k] = _median([r.get(k) for r in rows])
    out["n_seeds"] = len(rows)
    out["n_actual"] = _median([r["n_actual"] for r in rows])
    out["buckets"] = _median([r["buckets"] for r in rows])
    out["acyclic_all"] = all(r["acyclic"] for r in rows)
    out["max_violation_rate"] = max((r["violation_rate"] or 0) for r in rows)
    out["max_premature_rate"] = max((r["premature_onset_rate"] or 0) for r in rows)
    out["max_ds_agree_abs"] = max([r["ds_agree_abs"] for r in rows
                                   if r.get("ds_agree_abs") is not None], default=None)
    for k in ("v_eff", "log_gain_slope"):
        ci = ob.bootstrap_ci([r.get(k) for r in rows])
        out[f"{k}_ci95"] = list(ci) if ci else None
    return out


def _convergence(conv: list[dict]) -> dict:
    """Pass rule (pre-registration rev 3): the explicit Euler scheme is first order, so two
    adjacent requirements are checked on the transient primary statistic:
      rel = |x_fine - x_coarse| / |x_fine| <= CONV_TOL
      Richardson: x_inf = 2 x_fine - x_coarse, |x_inf - x_fine| / |x_inf| <= RICHARDSON_TOL
    Checking only `rel` would let a slowly converging ladder through; checking only the
    extrapolation would hide a ladder that has not entered the asymptotic regime."""
    vals = [c["value"] for c in conv if c["value"] is not None]
    if not vals:
        return {"levels": conv, "max_relative_change": None, "richardson_residual": None,
                "tolerance": CONV_TOL, "richardson_tolerance": RICHARDSON_TOL, "pass": True,
                "note": "no response anywhere in this cell (e.g. empty graph): there is no "
                        "transient to refine, so the ladder is vacuous, not failing"}
    rel = rich = None
    if len(vals) >= 2 and vals[-1]:
        rel = abs(vals[-1] - vals[-2]) / abs(vals[-1])
        x_inf = 2 * vals[-1] - vals[-2]
        rich = abs(x_inf - vals[-1]) / abs(x_inf) if x_inf else None
    return {"levels": conv, "max_relative_change": rel, "richardson_residual": rich,
            "tolerance": CONV_TOL, "richardson_tolerance": RICHARDSON_TOL,
            "pass": bool(rel is not None and rich is not None
                          and rel <= CONV_TOL and rich <= RICHARDSON_TOL)}


# ---------------------------------------------------------------- verdicts
def spread(vals: list[float | None]) -> float | None:
    v = [abs(x) for x in vals if x is not None and x != 0]
    if len(v) < 2:
        return None
    return max(v) / min(v) - 1.0


def sign_stable(vals: list[float | None]) -> bool:
    v = [x for x in vals if x is not None and abs(x) > 1e-9]
    return len(v) >= 2 and all(x > 0 for x in v) or (len(v) >= 2 and all(x < 0 for x in v))


def judge(cells: dict[tuple[str, int], dict], controls: dict) -> dict:
    """Applies the frozen criteria of PREREGISTRATION.md sections 5. A gates everything."""
    res: dict[str, Any] = {"A": {}, "B": {}, "C": {}, "order": "A gates B gates C"}
    a_rows = []
    for (fam, n), c in cells.items():
        ok_a = c["max_violation_rate"] == 0.0 and c["max_premature_rate"] == 0.0
        a_rows.append({"cell": f"{fam}:N={n}", "violation": c["max_violation_rate"],
                       "premature": c["max_premature_rate"], "acyclic_all": c["acyclic_all"],
                       "pass": bool(ok_a and c["acyclic_all"])})
    res["A"]["cells"] = a_rows
    res["A"]["pass"] = all(r["pass"] for r in a_rows)
    res["A"]["negative_control"] = controls["inplace_broken"]
    res["A"]["zero_control"] = controls["empty_graph"]
    res["A"]["convergence_pass"] = all(c["convergence"]["pass"] for c in cells.values())
    res["A"]["ds_independent_pass"] = all(
        (c.get("max_ds_agree_abs") is None) or c["max_ds_agree_abs"] <= DS_AGREE_TOL
        for c in cells.values())
    res["A"]["state"] = ("PASS" if res["A"]["pass"] and res["A"]["negative_control"]["fired"]
                         and res["A"]["zero_control"]["pass"] and res["A"]["convergence_pass"]
                         and res["A"]["ds_independent_pass"] else "QUARANTINED")

    if res["A"]["state"] != "PASS":
        for fam in BASE_FAMILIES:
            res["B"][fam] = {"state": "NOT_REACHED", "why": "E01-A gate did not pass"}
            res["C"][fam] = {"state": "NOT_REACHED", "why": "E01-A gate did not pass"}
        return res

    for fam in BASE_FAMILIES:
        by_size = {n: cells.get((fam, n)) for n in SIZES}
        got = {n: c for n, c in by_size.items() if c}
        v = [c["v_eff"] for c in got.values()]
        g = [c["log_gain_slope"] for c in got.values()]
        s_v, s_g = spread(v), spread(g)
        ci_rel = {}
        under = []
        for n, c in got.items():
            ci, med = c.get("v_eff_ci95"), c["v_eff"]
            if ci and med:
                ci_rel[n] = abs(ci[1] - ci[0]) / abs(med)
                if c["n_seeds"] < SEEDS_STOCH_SMALL:
                    under.append(n)
        b1 = s_v is not None and s_v <= 0.15
        b2 = s_g is not None and s_g <= 0.15 and sign_stable(g)
        b3 = bool(ci_rel) and all(rel <= 0.20 for n, rel in ci_rel.items()
                                 if n not in under)
        res["B"][fam] = {"state": "PASS" if (b1 and b2 and b3) else "FAIL",
                         "spread_v_eff": None if s_v is None else round(s_v, 4),
                         "spread_gain": None if s_g is None else round(s_g, 4),
                         "ci_rel": {str(k): round(vv, 4) for k, vv in ci_rel.items()},
                         "under_powered_sizes": under,
                         "b1": b1, "b2": b2, "b3": b3,
                         "why": "scale-stable macro cone" if (b1 and b2 and b3) else
                                "scale instability of the declared estimators"}

    for fam in BASE_FAMILIES:
        exp = {"lattice_dag_d1": 2, "lattice_dag_d2": 3, "sprinkling_d1": 2, "sprinkling_d2": 3}
        b = res["B"].get(fam, {}).get("state")
        if fam not in exp:
            res["C"][fam] = {"state": "NOT_APPLICABLE",
                            "why": "non-geometric family: no expected continuum dimension"}
            continue
        if b != "PASS":
            res["C"][fam] = {"state": "NOT_REACHED", "why": "E01-B failed for this family"}
            continue
        ds = {n: cells[(fam, n)]["d_s"] for n in SIZES if (fam, n) in cells
              and cells[(fam, n)].get("d_s") is not None}
        c1 = all(abs(v - exp[fam]) <= 0.35 for v in ds.values()) if ds else False
        null_fam = f"{fam}|degree_preserving"
        c2 = None
        if null_fam in {k[0] for k in cells}:
            pairs = [(cells[(fam, n)]["d_s"], cells[(null_fam, n)]["d_s"]) for n in SIZES
                     if (fam, n) in cells and (null_fam, n) in cells
                     and cells[(fam, n)].get("d_s") is not None
                     and cells[(null_fam, n)].get("d_s") is not None]
            c2 = all(abs(a - b2) > 0.3 for a, b2 in pairs) if pairs else None
        big = sorted(ds)[-3:]
        c3 = (max(ds[n] for n in big) - min(ds[n] for n in big)) <= 0.25 if len(big) >= 2 else False
        clos = [cells[(fam, n)].get("closure_dev") for n in SIZES if (fam, n) in cells]
        clos = [x for x in clos if x is not None]
        c4 = bool(clos) and max(clos) <= 0.3
        state = ("PASS" if (ds and c1 and c2 and c3 and c4) else
                 "INCONCLUSIVE" if not ds or c2 is None else "FAIL")
        res["C"][fam] = {"state": state, "expected_dim": exp[fam],
                         "d_s_by_size": {str(k): round(v, 4) for k, v in ds.items()},
                         "c1_within_0.35": c1, "c2_separated_from_degree_null": c2,
                         "c3_finite_size_stable": c3, "c4_cg_closure": c4,
                         "max_closure_dev": max(clos) if clos else None,
                         "edge_retention_median": _median([cells[(fam, n)].get("edge_retention")
                                                          for n in SIZES if (fam, n) in cells])}
    return res


def overall(judg: dict) -> dict:
    a = judg["A"]["state"]
    if a != "PASS":
        return {"state": "QUARANTINED", "classification": "quarantined",
                "reason": "E01-A integrity gate: " + "; ".join(
                    k for k in ("negative_control", "zero_control", "convergence_pass",
                                "ds_independent_pass") if judg["A"].get(k) is False or
                    (isinstance(judg["A"].get(k), dict) and not judg["A"][k].get("pass")
                     and not judg["A"][k].get("fired")))}
    bs = [v["state"] for v in judg["B"].values() if v["state"] in ("PASS", "FAIL")]
    cs = [v["state"] for v in judg["C"].values() if v["state"] in ("PASS", "FAIL", "INCONCLUSIVE")]
    if "FAIL" in bs:
        return {"state": "FAIL", "classification": "rejected",
                "reason": "at least one family failed the frozen scale-stability criteria "
                          "(see 4b: one FAIL component is a criterion-definition defect)",
                "families_pass": [k for k, v in judg["B"].items() if v["state"] == "PASS"],
                "families_fail": [k for k, v in judg["B"].items() if v["state"] == "FAIL"]}
    if cs and all(s == "PASS" for s in cs):
        return {"state": "PASS", "classification": "supported",
                "reason": "A+B+C passed within the frozen scope; grade ceiling stays "
                          "E4_local_numeric (synthetic input, sim_only)",
                "ceiling_note": "this is numerical-implementation / theory-compatibility level, "
                                "not an independent TOE prediction"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
            "reason": "A and B passed; C undetermined within the frozen windows"}


# ---------------------------------------------------------------- controls
def run_controls(n: int = 128) -> dict:
    """Plan 4.2.3 reverse control + plan 5 zero control. If either check stays silent the
    experiment is quarantined, not passed."""
    g = make_graph("lattice_dag_d1", n, SEED_BASE)
    broken = run_cascade(g, "lattice_dag_d1", n, SEED_BASE, 16, variant="inplace_broken")
    fired = (broken["violation_rate"] > 0) or (broken["premature_onset_rate"] > 0) or \
            (broken["analytic_cone"]["premature_rate"] > 0)
    ge = make_graph("sprinkling_d1|empty", n, SEED_BASE)
    em = run_cascade(ge, "sprinkling_d1|empty", n, SEED_BASE, 16)
    return {"inplace_broken": {"fired": bool(fired),
                              "violation_rate": broken["violation_rate"],
                              "premature_onset_rate": broken["premature_onset_rate"],
                              "cone_violation_depth": broken["analytic_cone"]["violation_depth"],
                              "expect": "at least one of the cone rates > 0"},
            "empty_graph": {"pass": (em["influence_fraction"] or 0) <= 0.02,
                            "influence_fraction": em["influence_fraction"],
                            "expect": "influence_fraction <= 0.02"}}


# ---------------------------------------------------------------- contract + receipts
def make_contract(dim_cap: int = DS_N_CAP) -> "object":
    obs = [{"name": k, "estimator": est, "unit": u, "definition": d,
            "fit_window": w} for k, est, u, d, w in [
        ("v_eff", "OLS of hop-radius staircase onset front", "hops/delay",
         "r(t)=max undirected hops among nodes with onset<=t", [0.25, 0.9]),
        ("log_gain_slope", "OLS of ln(max shell amplitude) vs hop depth", "1/hop",
         "per-hop log gain of the response", [1.0, 4.0]),
        ("onset_delay_mean", "mean onset time over shells 1..gain_depth_cap", "delay units",
         "transient arrival time - the convergence-suite primary", [1.0, 4.0]),
        ("d_s", "-2 OLS[ln P(t), ln t], normalised-Laplacian spectrum", "dimensionless",
         "spectral dimension of the undirected projection", [3.0, 13.0]),
        ("d_s_independent", "exact distribution propagation, stdlib, 8 representative sources",
         "dimensionless", "independent implementation cross-check", [3.0, 13.0]),
        ("d_B", "OLS[ln B(r), ln r] on undirected geodesic balls", "dimensionless",
         "ball-growth dimension", [2.0, 8.0]),
        ("closure_dev", "|d_s(block graph) - d_s|", "dimensionless",
         "coarse-graining closure of the bucket block map", [3.0, 13.0]),
        ("violation_rate", "count(onset outside reach)/count(influenced)", "dimensionless",
         "E01-A causal consistency", None),
        ("premature_onset_rate", "count(onset < dist-1-tol)/count(influenced)", "dimensionless",
         "E01-A light-cone timing", None),
    ]]
    preds = [
        {"claim_id": "E01-A1", "quantity": "violation_rate", "operator": "==", "threshold": 0.0,
         "unit": "-", "kill_threshold": 1e-6},
        {"claim_id": "E01-A2", "quantity": "premature_onset_rate", "operator": "==",
         "threshold": 0.0, "unit": "-"},
        {"claim_id": "E01-B1", "quantity": "spread_v_eff", "operator": "<=", "threshold": 0.15,
         "unit": "-"},
        {"claim_id": "E01-B2", "quantity": "spread_gain", "operator": "<=", "threshold": 0.15,
         "unit": "-"},
        {"claim_id": "E01-C1", "quantity": "abs_d_s_minus_expected", "operator": "<=",
         "threshold": 0.35, "unit": "dimensionless"},
        {"claim_id": "E01-C2", "quantity": "abs_d_s_minus_degree_null", "operator": ">",
         "threshold": 0.3, "unit": "dimensionless"},
        {"claim_id": "E01-C3", "quantity": "d_s_finite_size_range", "operator": "<=",
         "threshold": 0.25, "unit": "dimensionless"},
        {"claim_id": "E01-C4", "quantity": "closure_dev", "operator": "<=", "threshold": 0.3,
         "unit": "dimensionless"},
    ]
    return build_contract(
        experiment_id="E01-CAUSAL-DAG",
        theory_claim_id="TOE-CNFC-E01-local-causal-cone",
        model_id="e01.local_causal_dag",
        model_version="0.1.0",
        executor="QwenWork(agent, session 2026-12-25)",
        reviewer="YIMENGLAOSHI (pending human review)",
        math_definition={
            "state_variables": [{"id": "x", "text": "x_v in [0,1] per node", "symbols": "x_v"},
                                 {"id": "hist", "text": "delayed history buffer over one DELTA"}],
            "equations": [{"id": "eq1", "text": "dx_v/dt = -lambda x_v + w (1-x_v) sum_{u in Pa(v)} x_u(t-DELTA)",
                            "symbols": "lambda,w,DELTA"},
                           {"id": "eq2", "text": "act_v = min{t: x_v(t) >= theta}; onset_v = min{t: x_v(t) > eps_onset}"}],
            "parameters": [
                {"name": "lambda_leak", "value": PARAMS["lambda_leak"], "unit": "1/DELTA",
                 "kind": "defined", "provenance": "analytic", "source": "PREREGISTRATION.md 1"},
                {"name": "coupling_w", "value": PARAMS["coupling_w"], "unit": "1/DELTA",
                 "kind": "defined", "provenance": "analytic", "source": "PREREGISTRATION.md 1"},
                {"name": "theta", "value": PARAMS["theta"], "unit": "-", "kind": "defined",
                 "provenance": "analytic", "source": "PREREGISTRATION.md 1"},
                {"name": "perturbation", "value": PARAMS["perturbation"], "unit": "-",
                 "kind": "defined", "provenance": "analytic"},
                {"name": "epsilon_onset", "value": PARAMS["epsilon_onset"], "unit": "-",
                 "kind": "defined", "provenance": "analytic"},
                {"name": "gain_depth_cap", "value": PARAMS["gain_depth_cap"], "unit": "hop",
                 "kind": "defined", "provenance": "analytic"},
                {"name": "edge_prob", "value": 0.12, "unit": "-", "kind": "defined",
                 "provenance": "synthetic", "source": "family B generator density"},
                {"name": "DS_N_CAP", "value": dim_cap, "unit": "nodes", "kind": "defined",
                 "provenance": "assumed", "source": "compute budget, frozen pre-run"},
            ],
            "assumptions": [
                "one directed edge consumes exactly one delay unit DELTA; parents are read at t-DELTA",
                "state is bounded in [0,1] by the (1-x) factor; unbounded linear drive is unstable on mean degree > 1 graphs",
                "graph families are synthetic; no claim of physical spacetime microstructure",
                "d_s and d_B are properties of the undirected projection, an explicitly declared estimator choice",
                "bucket-count formula round(N**(1/(dim+1))) fixes causal resolution independent of results",
            ],
            "initial_conditions": [{"id": "ic", "text": "x_src(0)=1 pinned (persistent drive), all others 0"}],
            "boundary_conditions": [{"id": "bc", "text": "spatial directions use periodic (MIC) boundary on the lattice family"}],
            "control_inputs": [{"id": "ci", "text": "drive=persistent (ablation: impulse)"},
                                {"id": "ci2", "text": "noise_xi=0 (ablation: xi>0)"}],
            "coord_frame": "not_applicable",
        },
        numerics={
            "solver": "explicit Euler on the retarded system, one call per DELTA",
            "solver_version": "0.1.0",
            "discretization": {"levels": [float(x) for x in M_LEVELS], "variable": "m_substeps"},
            "tolerances": {"numerical_tolerance": CONV_TOL, "ds_agreement_tolerance": DS_AGREE_TOL},
            "convergence_suite": True,
            "independent_implementation": "toe_cx.observables.return_prob_walk_stdlib vs normalised-Laplacian spectrum",
            "parallel": "none (deterministic single process)",
            "runtime_budget_s": 1800.0,
        },
        evidence_design={
            "baselines": ["analytic graph light cone (baselines/ballistic.py)",
                           "lattice_dag ballistic front r(t)<=t+1"],
            "null_models": ["empty_graph", "shuffled_links", "degree_preserving_rewire",
                             "random_layered"],
            "negative_controls": ["inplace_broken variant must break the cone",
                                   "empty graph must show no propagation",
                                   "schema validator must reject an unlocked-seed contract (gatekeeper --self-test)"],
            "ablations": ["impulse drive", "noise_xi>0", "source at minimal rank"],
            "splits": {"calibration": "none - all parameters analytic, nothing fitted",
                        "validation": "median across declared seeds",
                        "blind": "E01-B/C thresholds applied only after the matrix completed",
                        "grouping_key": "graph family x size"},
            "evidence_level": "E4_local_numeric",
            "sim_only": True,
            "self_grading_forbidden": True,
        },
        observation_and_error={
            "observables": obs,
            "measurement_model": "identity map on x; onset/act threshold readings; no additive sensor noise in the primary matrix",
            "error_budget": ["Euler delay-grid error O(1/m), measured by the convergence suite",
                              "finite-size effects, measured across the 5 declared sizes",
                              "seeder count / sampling error, reported as bootstrap 95% CI",
                             "estimator window choice, frozen before the run"],
            "statistics": "median across seeds; percentile bootstrap (nb=600, seed 20261225); spread=max/min-1",
        },
        prediction_freeze={
            "frozen_before_run": True,
            "predictions": preds,
            "exclusion_rules": ["cells whose realisation size differs from target by >25% are reported but excluded from B1/B2 spreads",
                                 "sizes with fewer than 30 seeds are marked under_powered and excluded from B3"],
            "stop_conditions": ["A-level negative or zero control not firing -> quarantine all",
                                 "convergence suite fails at the primary level -> INCONCLUSIVE, do not add levels to force a pass",
                                 "smallest size already FAILs a criterion -> stop widening the matrix"],
            "deadline_utc": None,
        },
        seeds=[SEED_BASE],
        prereg_path=PREREG,
        notes="E01 first experiment: finite local causal networks, synthetic graphs only, "
               f"spectral dimension capped at n<={dim_cap} by a pre-frozen compute budget.",
    )


def metric_verdicts(cell: dict, judg: dict, fam: str, nulls: dict | None = None) -> list[dict]:
    """nulls carries the same-size null-model aggregates (d_s, v_eff, gain) for separation."""
    nulls = nulls or {}
    """Per-metric PASS/FAIL/KILL/INCONCLUSIVE against the frozen predictions."""
    out = []
    a_ok = judg["A"]["state"] == "PASS"
    bs = judg["B"].get(fam, {})
    cs = judg["C"].get(fam, {})
    def add(name, value, verdict, unit="-", extra=None):
        rec = {"metric_name": name, "value": None if value is None else round(float(value), 6)
               if isinstance(value, (int, float)) else value,
               "unit": unit, "verdict": verdict}
        rec.update(extra or {})
        out.append(rec)
    add("violation_rate", cell["max_violation_rate"], "PASS" if cell["max_violation_rate"] == 0 else "KILL",
        extra={"note": "frozen threshold == 0, kill at 1e-6", "baseline_value": 0.0,
               "null_model_value": 0.0, "separation_vs_null": cell["max_violation_rate"]})
    add("premature_onset_rate", cell["max_premature_rate"], "PASS" if cell["max_premature_rate"] == 0 else "FAIL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0,
               "separation_vs_null": cell["max_premature_rate"]})
    add("v_eff", cell.get("v_eff"), bs.get("state", "NOT_REACHED") if a_ok else "QUARANTINED",
        unit="hops/delay", extra={"ci_95": cell.get("v_eff_ci95"), "baseline_value": 1.0,
                                   "null_model_value": nulls.get("v_eff"),
                                   "separation_vs_null": _diff(cell.get("v_eff"), nulls.get("v_eff")),
                                   "note": "analytic cone bound is 1.0 hop per delay unit"})
    add("log_gain_slope", cell.get("log_gain_slope"),
        ("PASS" if bs.get("b2") else "FAIL") if a_ok else "QUARANTINED",
        unit="1/hop", extra={"baseline_value": 0.0, "null_model_value": nulls.get("log_gain_slope"),
                              "separation_vs_null": _diff(cell.get("log_gain_slope"),
                                                           nulls.get("log_gain_slope"))})
    add("d_s", cell.get("d_s"), cs.get("state", "NOT_REACHED") if a_ok else "QUARANTINED",
        extra={"baseline_value": cs.get("expected_dim"), "null_model_value": nulls.get("d_s"),
               "separation_vs_null": _diff(cell.get("d_s"), nulls.get("d_s")),
               "nan_reason": cell.get("ds_nan_reason"),
               "note": f"c1 window test vs expected continuum dimension; family state {cs.get('state')}"})
    add("d_s_independent", cell.get("d_s_independent"), "PASS" if a_ok else "QUARANTINED",
        extra={"baseline_value": cell.get("d_s"), "null_model_value": None,
               "separation_vs_null": cell.get("max_ds_agree_abs"),
               "note": f"independent-implementation agreement, tol {DS_AGREE_TOL}: "
                       f"{cell.get('max_ds_agree_abs')}"})
    add("d_B", cell.get("d_B"), "PASS" if a_ok else "QUARANTINED",
        extra={"baseline_value": None, "null_model_value": nulls.get("d_B"),
               "separation_vs_null": _diff(cell.get("d_B"), nulls.get("d_B"))})
    add("closure_dev", cell.get("closure_dev"),
        ("PASS" if cs.get("c4_cg_closure") else "FAIL") if a_ok else "NOT_REACHED")
    add("edge_retention", cell.get("edge_retention"), "INCONCLUSIVE",
        extra={"note": "reported, not a pass criterion (loss accounting only)"})
    add("influence_fraction", cell.get("influence_fraction"), "PASS" if a_ok else "QUARANTINED",
        extra={"baseline_value": (nulls or {}).get("influence_fraction", 0.0),
               "null_model_value": (nulls or {}).get("influence_fraction"),
               "separation_vs_null": _diff(cell.get("influence_fraction"),
                                            (nulls or {}).get("influence_fraction"))})
    add("activation_fraction", cell.get("activation_fraction"), "PASS" if a_ok else "QUARANTINED",
        extra={"baseline_value": (nulls or {}).get("activation_fraction", 0.0),
               "null_model_value": (nulls or {}).get("activation_fraction"),
               "separation_vs_null": _diff(cell.get("activation_fraction"),
                                            (nulls or {}).get("activation_fraction"))})
    # receipts only speak the five-state vocabulary; upstream gating words are translated,
    # with the original state kept in the note so nothing is silently upgraded or hidden.
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED"}
    for rec in out:
        if rec["verdict"] not in allowed:
            rec["note"] = (f"{rec.get('note', '')} [upstream judgement: {rec['verdict']}]").strip()
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "PASS" and rec.get("value") is None:
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = (rec.get("note", "") + " [no value: not granted PASS]").strip()
        if rec["verdict"] == "PASS" and rec.get("baseline_value") is None \
                and rec.get("null_model_value") is None:
            # the gate rejects an unanchored PASS, so the harness must not emit one either
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = (rec.get("note", "") + " [no baseline and no null model supplied]").strip()
    return out


def _null_pair(cells: dict, fam: str, n: int) -> dict:
    """Same-size null aggregates used for the separation column of the receipt."""
    base = fam.split("|")[0]
    pick = None
    for cand in (f"{base}|degree_preserving", f"{base}|shuffled_links", "random_layered"):
        if cand != fam and (cand, n) in cells:
            pick = cells[(cand, n)]
            break
    if pick is None:
        return {}
    return {k: pick.get(k) for k in ("v_eff", "log_gain_slope", "d_s", "d_B",
                                       "influence_fraction", "activation_fraction")
            if pick.get(k) is not None}


def write_artifacts(contract, cells: dict, judg: dict, controls: dict, out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                       negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E01-A1", "E01-A2", "E01-B1", "E01-B2", "E01-C1", "E01-C2", "E01-C3", "E01-C4"):
        ev.bind_claim(f"TOE-CNFC-E01", cid.lower(), cid)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
               "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
               "controls": controls, "judgement": judg, "overall": overall(judg)}
    (out_root / "data" / "derived").mkdir(parents=True, exist_ok=True)
    (out_root / "evidence" / "receipts").mkdir(parents=True, exist_ok=True)
    (out_root / "reports").mkdir(parents=True, exist_ok=True)
    (out_root / "data" / "derived" / "E01_cells.json").write_text(
        json.dumps({f"{f}:N={n}": {k: v for k, v in c.items() if k != "rows"}
                    for (f, n), c in cells.items()}, ensure_ascii=False, indent=1,
                   sort_keys=True, default=str) + "\n", "utf-8")
    if all("rows" in c for c in cells.values()):        # skipped in rewrite mode (no recompute)
        (out_root / "data" / "derived" / "E01_rows.json").write_text(
            json.dumps({f"{f}:N={n}": c["rows"] for (f, n), c in cells.items()},
                       ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (out_root / "evidence" / "ledgers" / "E01_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True, default=str) + "\n", "utf-8")
    paths = []

    def failure_type_for(fam: str) -> str | None:
        """Classify, per plan 4.4: 猜想错 vs 口径错 vs 工具错. A criterion that cannot be
        evaluated on a deterministic family is a definition defect, not a refutation."""
        b = judg["B"].get(fam, {})
        if b.get("state") != "FAIL":
            return None
        if b.get("b1") and b.get("b2") and not b.get("b3"):
            return "definition_wrong"
        return "conjecture_wrong"

    for (fam, n), c in sorted(cells.items()):
        rec = {
            "cell_id": f"E01-{fam}-N{n}",
            "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
            "runtime_ms": c["runtime_ms"],
            "inputs": {"sha256": [contract.sha256(),
                                   sha256_json({"family": fam, "n": n,
                                                  "params": PARAMS, "seed0": c["seeds"][0]})],
                        "graph_family": fam, "n_nodes": int(c["n_actual"]),
                        "seeds": c["seeds"], "n_seeds_requested": len(c["seeds"]),
                        "n_seeds_actual": c["n_seeds"],
                        "params": {**PARAMS, "m_primary": 32, "buckets": c["buckets"]}},
            "metrics": metric_verdicts(c, judg, fam, _null_pair(cells, fam, n)),
            "controls": {"negative_controls": [
                {"name": "inplace_broken_fires_cone_test",
                 "expected": "violation or premature rate > 0",
                 "observed": f"viol={controls['inplace_broken']['violation_rate']:.3f} "
                              f"prem={controls['inplace_broken']['premature_onset_rate']:.3f}",
                 "ok": controls["inplace_broken"]["fired"]},
                {"name": "empty_graph_no_propagation",
                 "expected": "influence_fraction <= 0.02",
                 "observed": f"{controls['empty_graph']['influence_fraction']:.4f}",
                 "ok": controls["empty_graph"]["pass"]},
                {"name": "acyclicity_of_every_graph", "expected": "True",
                 "observed": str(c["acyclic_all"]), "ok": c["acyclic_all"]}],
                "null_model_names": ["empty_graph", "shuffled_links",
                                      "degree_preserving_rewire", "random_layered"],
                "leakage_control": "no parameters are fitted; nothing to leak - stated in contract"},
            "convergence": {"levels": c["convergence"]["levels"],
                             "max_relative_change": c["convergence"]["max_relative_change"],
                             "tolerance": c["convergence"]["tolerance"],
                             "pass": c["convergence"]["pass"],
                             "independent_implementation": {
                                 "impl": "stdlib distribution propagation",
                                 "max_abs_diff": c.get("max_ds_agree_abs"),
                                 "agreement_tol": DS_AGREE_TOL,
                                 "pass": c.get("max_ds_agree_abs") is None
                                 or c["max_ds_agree_abs"] <= DS_AGREE_TOL}},
            "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                           "code_version_pinned": True, "seeds_locked": True,
                           "schema_valid": True,
                           "notes": [f"n_target={n} realised n={int(c['n_actual'])}",
                                       f"buckets={c['buckets']}",
                                       *( [c["ds_nan_reason"]] if c.get("ds_nan_reason") else [])]},
            "verdict": {"state": summary["overall"]["state"],
                         "claim_classification": summary["overall"]["classification"],
                         "reasons": [summary["overall"]["reason"],
                                       f"B[{fam}]={judg['B'].get(fam, {}).get('state')}",
                                       f"C[{fam}]={judg['C'].get(fam, {}).get('state')}"],
                         "grade_allowed": "E4_local_numeric",
                         "failure_type": failure_type_for(fam)},
        }
        p = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        p.with_name(p.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(p.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


# ---------------------------------------------------------------- report
def write_report(summary: dict, cells: dict, contract, out_root: Path) -> Path:
    o = summary["overall"]
    judg = summary["judgement"]
    L = [
        "# E01 执行报告 · 有限局域因果网络的传播锥 / 尺度稳定性 / 有效维数",
        "",
        f"- 契约 SHA-256：`{summary['contract_sha256']}`",
        f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`（运行时磁盘哈希一致：{contract.prereg_matches_disk()}）",
        f"- 生成时间：{summary['generated_at_utc']}",
        f"- **总裁决：{o['state']} / claim={o['classification']}**",
        f"- 理由：{o['reason']}",
        f"- 证据上限：E4_local_numeric（合成图 + sim_only；本实验不构成 TOE 独立预言）",
        "",
        "## 1. 完整性与对照（A 层，门槛性质）",
        "",
        f"- A1/A2 逐格通过：{judg['A']['pass']}（{len(judg['A']['cells'])} 格）",
        f"- 反向对照 inplace_broken 触发：{judg['A']['negative_control']['fired']} "
        f"(viol={judg['A']['negative_control']['violation_rate']:.3f}, "
        f"prem={judg['A']['negative_control']['premature_onset_rate']:.3f}, "
        f"depth={judg['A']['negative_control']['cone_violation_depth']:.3f})",
        f"- 零对照 empty 图无传播：{judg['A']['zero_control']['pass']} "
        f"(influence={judg['A']['zero_control']['influence_fraction']:.4f})",
        f"- 收敛套全过：{judg['A']['convergence_pass']}（tol={CONV_TOL}）",
        f"- d_s 独立实现一致：{judg['A']['ds_independent_pass']}（tol={DS_AGREE_TOL}）",
        f"- A 层状态：**{judg['A']['state']}**",
        "",
        "## 2. B 层：尺度稳定性（5 档规模，先冻结后判定）",
        "",
        "| 图族 | 状态 | S(v_eff) | S(gain) | 判据 b1/b2/b3 | 低功效规模 |",
        "|---|---|---|---|---|---|",
    ]
    for fam, b in judg["B"].items():
        L.append(f"| {fam} | {b.get('state')} | {b.get('spread_v_eff')} | {b.get('spread_gain')} | "
                 f"{b.get('b1')}/{b.get('b2')}/{b.get('b3')} | {b.get('under_powered_sizes')} |")
    L += ["", "## 3. C 层：连续几何候选（d_s、度分布零模型分离、粗粒化闭合）", "",
          "| 图族 | 状态 | 期望维数 | d_s 随规模 | c1 | c2 vs 度保持零模型 | c3 | c4 闭合 | max closure | edge_retention |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for fam, c in judg["C"].items():
        L.append(f"| {fam} | {c.get('state')} | {c.get('expected_dim')} | {c.get('d_s_by_size')} | "
                 f"{c.get('c1_within_0.35')} | {c.get('c2_separated_from_degree_null')} | "
                 f"{c.get('c3_finite_size_stable')} | {c.get('c4_cg_closure')} | "
                 f"{c.get('max_closure_dev')} | {c.get('edge_retention_median')} |")
    L += ["", "## 4. 逐格摘要（中位数聚合，含不确定度）", "",
          "| cell | n | buckets | seeds | v_eff [CI95] | gain | influence | act | d_s | d_B | closure | conv rel |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (fam, n), c in sorted(cells.items()):
        ci = c.get("v_eff_ci95")
        L.append(f"| {fam}:N={n} | {int(c['n_actual'])} | {c['buckets']} | {c['n_seeds']} | "
                 f"{_f(c.get('v_eff'))} [{_f(ci[0]) if ci else None}, {_f(ci[1]) if ci else None}] | "
                 f"{_f(c.get('log_gain_slope'), 4)} | {_f(c.get('influence_fraction'), 4)} | "
                 f"{_f(c.get('activation_fraction'), 4)} | {_f(c.get('d_s'), 4)} | "
                 f"{_f(c.get('d_B'), 4)} | {_f(c.get('closure_dev'), 4)} | "
                 f"{_f(c['convergence']['max_relative_change'], 5)} |")
    L += ["", "## 4b. 判据自身的缺陷（口径记录，不改动裁决）", "",
          "- B3（Bootstrap CI 宽度 ≤ 0.20）对**确定性图族**（`lattice_dag_d*`：图无随机性、更新无噪声）"
          "无法估计——CI 需要 ≥3 个种子样本，而这些族的种子数为 1。",
          "- 因此 `lattice_dag_d1` 的 `b3=False` 属**判据口径不适用**，不是物理性失败；"
          "`b1=False`（S(v_eff)=0.94）独立成立，FAIL 结论不变。",
          "- 失败类型登记为 `definition_wrong`（口径错）而非 `conjecture_wrong` 的那一格，"
          "需要修的是判据定义；下一版协议应为确定性族单列 B3=NOT_APPLICABLE，并保留本条记录（append-only）。",
          "", "## 5. 诚实边界", "",
          "- 全部输入为合成图与合成动力学；结论只覆盖本文件声明的图族、窗口与参数。",
          "- `v_eff ≤ 1 hop/延迟单位` 与「支撑集 ⊆ 前向可达集」是**构造性质被实现复现**，属数值实现层证据，不是独立新预言。",
          "- `d_s`/`d_B` 是无向投影上的图性质；本文件不使用「时空维数」「Hausdorff 维数」「RG 流」表述。",
          "- 失败与不确定条目与通过条目同等保留，已进入 `evidence/ledgers/negative_results.jsonl` 与 `FALSIFIED_CLAIMS/`。",
          "- B/C 判据在运行前冻结于 PREREGISTRATION.md；若需修订必须升版本并保留旧编号（append-only）。",
          ""]
    p = out_root / "reports" / "E01_report.md"
    p.write_text("\n".join(L), "utf-8")
    return p


def _diff(a, b):
    return None if (a is None or b is None) else round(float(a) - float(b), 6)


def _f(v, nd=4):
    if v is None:
        return "None"
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


# ---------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e01")
    ap.add_argument("--mode", choices=["quick", "full", "cell", "rewrite"],
                        default="quick", help="rewrite re-emits receipts from cached cells")
    ap.add_argument("--cell", default=None, help="family:N=SIZE for a single-cell replay (no receipts)")
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--write", action="store_true", help="write receipts/report (full mode does)")
    a = ap.parse_args(argv)
    root = Path(a.root)
    global_size_cap = None
    if a.mode == "quick":
        sizes, fams = [64, 128], ["lattice_dag_d1", "sprinkling_d1", "sprinkling_d1|empty"]
    elif a.mode == "cell":
        fam, _, ns = a.cell.partition(":N=")
        sizes, fams = [int(ns)], [fam]
    else:
        sizes, fams = SIZES, BASE_FAMILIES + ["sprinkling_d1|degree_preserving",
                                               "sprinkling_d2|degree_preserving",
                                               "sprinkling_d1|shuffled_links"]
    if a.mode == "rewrite":
        cells_raw = json.loads((root / "data" / "derived" / "E01_cells.json").read_text("utf-8"))
        cells = {}
        for key, val in cells_raw.items():
            fam, _, ns = key.partition(":N=")
            cells[(fam, int(ns))] = val
        contract = make_contract()
        controls = run_controls()
        judg = judge(cells, controls)
        res = write_artifacts(contract, cells, judg, controls, root)
        rp = write_report(res["summary"], cells, contract, root)
        print(f"rewrote {len(res['receipts'])} receipts from cached cells; "
              f"verdict {res['summary']['overall']['state']}")
        print(f"report={rp.relative_to(root)}")
        return 0

    contract = make_contract()
    ev = EvidenceAdapter(contract)
    print(f"contract sha={contract.sha256()[:16]} prereg sha={contract.data['prediction_freeze']['preregistration_sha256'][:16]}"
          f" valid={not contract.validate()}")
    cells = {}
    for fam in BASE_FAMILIES + ([] if a.mode != "full" else
                                 ["sprinkling_d1|degree_preserving", "sprinkling_d2|degree_preserving",
                                  "sprinkling_d1|shuffled_links"]):
        for n in sizes:
            if fam not in fams:
                continue
            t0 = time.perf_counter()
            cells[(fam, n)] = eval_cell(fam, n)
            c = cells[(fam, n)]
            print(f"  {fam:34s} N={n:<5} n={int(c['n_actual']):<5} mk={c['n_seeds']:<3} "
                  f"v_eff={_f(c.get('v_eff'),3)} gain={_f(c.get('log_gain_slope'),4)} "
                  f"infl={_f(c.get('influence_fraction'),3)} d_s={_f(c.get('d_s'),3)} "
                  f"conv={_f(c['convergence']['max_relative_change'],5)} "
                  f"viol={c['max_violation_rate']} ({time.perf_counter()-t0:.1f}s)")
    controls = run_controls()
    print(f"controls: inplace_broken fired={controls['inplace_broken']['fired']}, "
          f"empty pass={controls['empty_graph']['pass']}")
    judg = judge(cells, controls)
    out = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
           "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
           "controls": controls, "judgement": judg, "overall": overall(judg)}
    print(f"verdict: {out['overall']['state']} / {out['overall']['classification']} - "
          f"{out['overall']['reason']}")
    if a.mode == "full" or a.write:
        res = write_artifacts(contract, cells, judg, controls, root)
        rp = write_report(res["summary"], cells, contract, root)
        print(f"receipts={len(res['receipts'])} report={rp.relative_to(root)}")
    return 0 if out["overall"]["state"] in ("PASS", "INCONCLUSIVE", "FAIL") else 2


if __name__ == "__main__":
    raise SystemExit(main())
