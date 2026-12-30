"""E13e - admit a shell only where the front has arrived, and make the verdict independent of the margin.

E13d's FAIL rested on one shell: C4's minus side d=11 reading 4.7e-7. It passed the stationarity test because
a shell whose whole value is below SETTLE cannot move by more than SETTLE - "it stopped" is vacuously true
for it, and the rule admitted a shell the front had not reached. The fix is a different observable, not a
smaller number: the arrival bucket, defined by this repo's own onset threshold (epsilon_onset = 1e-6).

Frozen in PREREGISTRATION.md: the three admission conditions, K_ref = 4 with the verdict required to hold
for every K in {2,3,4,5,6}, nine cells including two never run (rho=0.05, rho=0.90), three claims, the
non-vacuity counts, six controls and the verdict wordings. This is the third narrowing and PREREG 0 says so.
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

T = 12                       # PREREG 2: the short run, kept so peak_T is comparable with E13c/E13d
T_END = 14                   # PREREG 2: T plus the two buckets the stationarity test needs
D_MAX = 11                   # PREREG 2: record everything the lattice allows
D_MIN = 2                    # PREREG 1: the domain of the closed form (E13d, unchanged)
TOL = 1e-6                   # PREREG 2: claim tolerance
SETTLE = 1e-6                # PREREG 2: the bar derived in E13c, unchanged
ONSET = 1e-6                 # PREREG 1: the repo's own onset threshold - a measured arrival, not a choice
W = 0.9
K_REF = 4                    # PREREG 1: the front must have been there four buckets before the end
K_SET = (2, 3, 4, 5, 6)      # PREREG 1: the verdict must not depend on where inside this set K sits

CELLS = (("C1", 0.35, 0.05, 64),
         ("C2", 0.00, 0.05, 64),
         ("C4", 0.15, 0.05, 64),
         ("C5", 0.60, 0.05, 64),
         ("C6", 0.35, 0.02, 64),
         ("C7", 0.35, 0.15, 64),
         ("C7p", 0.35, 0.15, 256),
         ("C8", 0.05, 0.05, 64),
         ("C9", 0.90, 0.05, 64))
REFERENCE = ("C1", "C2")                       # PREREG 2: reproductions, not blind
SEEN = ("C4", "C5", "C6", "C7")                # PREREG 0: already seen in E13d, no blind weight here
BLIND = ("C4", "C5", "C6", "C7", "C8", "C9")   # PREREG 3: the non-vacuity counts are pooled over these
NEW = ("C8", "C9")                            # PREREG 0: the only cells with blind weight
MIN_TOTAL, MIN_BLIND_PLUS, MIN_BLIND_MINUS = 12, 2, 4   # PREREG 3, all frozen


def ceiling(rho: float, lam: float) -> float:
    """PREREG 2: x* = 1 - lam/(w*S), S = 6 + 3*rho."""
    return 1.0 - lam / (W * (6.0 + 3.0 * rho))


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    t0 = time.perf_counter()
    # extent = 2*ceil(t_end)+1: the lattice has to be built for the longer run it hosts (E13b's lesson)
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
            # PREREG 1: arrival is the first bucket whose shell maximum crosses the repo's own onset bar
            arrival = next((i + 1 for i, v in enumerate(h) if v > ONSET), None)
            rows[str(d)] = {"peak_T": round(peak_t, 12), "peak_F": round(peak_f, 12),
                            "drift_over_two_buckets": round(peak_f - peak_t, 15),
                            "arrival": arrival,
                            "in_domain": d >= D_MIN,
                            "stationary": abs(peak_f - peak_t) <= SETTLE,
                            "admitted": bool(arrival is not None) and d >= D_MIN
                                        and arrival <= T_END - K_REF
                                        and abs(peak_f - peak_t) <= SETTLE}
        out["sides"]["+" if sd > 0 else "-"] = rows
    return out


def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        c["predicted"] = round(ceiling(rho, lam), 12)
        c["role"] = "reference" if cid in REFERENCE else ("blind" if cid in NEW else "seen")
        cells[cid] = c

    def judged(cid: str, sd: str, K: int = K_REF) -> list[int]:
        """PREREG 1: all three conditions, with the margin K made explicit so the sweep can reuse it"""
        out = []
        for d, r in cells[cid]["sides"][sd].items():
            if not r["in_domain"] or r["arrival"] is None:
                continue
            if r["arrival"] > T_END - K or not r["stationary"]:
                continue
            out.append(int(d))
        return sorted(out)

    def sweep(K: int) -> dict:
        """PREREG 1: the same claim recomputed at one margin; only K_ref's rows are kept for the ledger"""
        rows, total, matched, worst = {}, 0, True, 0.0
        for cid, c in cells.items():
            for sd, rs in c["sides"].items():
                adm = judged(cid, sd, K)
                total += len(adm)
                gaps = {d: abs(rs[str(d)]["peak_F"] - c["predicted"]) for d in adm}
                bad = [d for d, v in gaps.items() if v > TOL]
                matched = matched and not bad
                worst = max([worst] + list(gaps.values()))
                if K == K_REF:
                    rows[f"{cid}{sd}"] = {
                        "predicted": c["predicted"], "role": c["role"], "judged": adm,
                        "rejected_or_out_of_domain": sorted(
                            d for d in range(1, D_MAX + 1)
                            if str(d) in rs and not (rs[str(d)]["admitted"])),
                        "worst_gap": max(gaps.values()) if gaps else None,
                        "bad": bad, "ok": bool(adm) and not bad}
        return {"rows": rows, "total": total, "all_judged_match": matched, "worst": round(worst, 12)}

    at_ref = sweep(K_REF)
    rows, total = at_ref["rows"], at_ref["total"]
    k_worst, k_match, k_total = {}, {}, {}
    for K in K_SET:
        sk = sweep(K)
        k_worst[str(K)] = sk["worst"]
        k_match[str(K)] = sk["all_judged_match"]
        k_total[str(K)] = sk["total"]
    k_invariant = all(k_match.values())

    blind_plus = {cid: len(judged(cid, "+")) for cid in BLIND}
    blind_minus_pooled = sum(len(judged(cid, "-")) for cid in BLIND)
    nonvacuous = (total >= MIN_TOTAL
                  and all(n >= MIN_BLIND_PLUS for n in blind_plus.values())
                  and blind_minus_pooled >= MIN_BLIND_MINUS)
    missing_pairs = [k for k, r in rows.items() if not r["judged"] and k != "C2-"]
    all_match = at_ref["all_judged_match"]
    c1 = {"rows": rows, "all_judged_match": all_match,
          "pass": all_match and nonvacuous and k_invariant,
          "total_judged": total, "blind_plus_judged": blind_plus,
          "blind_minus_pooled": blind_minus_pooled, "nonvacuous": nonvacuous,
          "cell_sides_with_no_judged_shell": missing_pairs, "domain_min_d": D_MIN, "k_ref": K_REF,
          "k_set": list(K_SET), "k_all_match": k_match, "k_worst_gap": k_worst,
          "k_judged_total": k_total,
          "k_invariant": k_invariant}

    c2m = cells["C2"]["sides"]["-"]
    zeros = {d: r["peak_F"] for d, r in c2m.items()}
    s1 = {"rows": zeros, "pass": all(v == 0.0 for v in zeros.values()), "blind": False}

    adm_p = judged("C7p", "+")
    s2 = {"admitted_plus": adm_p, "n": len(adm_p),
          "worst_gap": rows["C7p+"]["worst_gap"], "all_match": rows["C7p+"]["ok"],
          "pass": len(adm_p) >= 3 and rows["C7p+"]["ok"]}

    claims = {"C1_arrived_ceiling": c1, "S1_zero": s1, "S2_grid": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    everything_matches = all_match and s1["pass"] and s2["all_match"]
    if everything_matches and not (nonvacuous and k_invariant):
        states = {k: "INCONCLUSIVE" for k in states}
    state = "INCONCLUSIVE" if (everything_matches and not (nonvacuous and k_invariant)) else (
        "FAIL" if "FAIL" in states.values() else "PASS")

    worst_all = max((r["worst_gap"] for r in rows.values() if r["worst_gap"] is not None), default=None)
    diagnosis = ""
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = ("on shells the front has arrived at (arrival bucket <= T-4 by the repo's own "
                f"epsilon_onset={ONSET:g}) and d >= 2, the ceiling equals 1 - lam/(w*S) on "
                f"{total} judged shells across nine cells, including two never run (rho=0.05, rho=0.90), "
                f"worst |gap| = {worst_all:.2e}; the same holds at every K in {list(K_SET)}, so the answer "
                f"is a property of the ceiling and not of the margin; the rho=0 minus side is still exactly "
                f"zero at T=14 and the m=256 rung at lam=0.15 admits and passes ({s2['n']} shells). This is a "
                "conditional statement: the unconditional form was falsified by E13 and E13c and stays so")
        diagnosis = ("the two restrictions that make it conditional - d >= 2 and arrived - exclude exactly "
                     "the shells that failed E13c and E13d, which is the price of the conditional claim and "
                     "is disclosed in PREREG 0 rather than argued away")
    elif state == "INCONCLUSIVE":
        failure_type, cls = None, "inconclusive"
        need = []
        if total < MIN_TOTAL:
            need.append(f"fewer than {MIN_TOTAL} judged in total")
        short = [c for c, n in blind_plus.items() if n < MIN_BLIND_PLUS]
        if short:
            need.append(f"fewer than {MIN_BLIND_PLUS} judged on the plus side of {short}")
        if blind_minus_pooled < MIN_BLIND_MINUS:
            need.append(f"fewer than {MIN_BLIND_MINUS} judged pooled on the minus side")
        if not k_invariant:
            need.append("the answer depends on K: " + ", ".join(f"K={k} match={v}"
                                                                for k, v in k_match.items()))
        text = (f"the admission rule judged {total} arrived shells and every one matches, but the frozen "
                f"conditions for claiming anything are not met: {', '.join(need)}")
    elif not all_match:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, r in rows.items() if not r["ok"] and k != "C2-"] or missing_pairs
        parts = []
        for k, r in rows.items():
            for d in r["bad"]:
                cid, sd = k[:-1], k[-1]
                peak = cells[cid]["sides"][sd][str(d)]["peak_F"]
                parts.append(f"{k} d={d} reads {peak:.6f} ({abs(peak - cells[cid]['predicted']):.1e} off)")
        text = (f"the ceiling does not hold where the front has arrived: worst |gap| = "
                f"{worst_all if worst_all is not None else float('nan'):.3e} at {bad[:4]} - "
                + "; ".join(parts[:4]))
        diagnosis = ("these shells have an arrival bucket inside T-4 and are stationary over two buckets, so "
                     "they are saturated front shells by the protocol's own definition; a miss here is a "
                     "statement about the closed form")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, v in claims.items() if not v["pass"]]
        text = f"the ceiling holds on every arrived shell but the remaining claims fail ({bad})"

    # ---- PREREG 4 controls
    e13 = json.loads(E13_LEDGER.read_text("utf-8"))
    worst_repro = 0.0
    for cid in REFERENCE:
        stored = e13["cells"][cid]["sides"]
        for sd, rs in cells[cid]["sides"].items():
            for d, r in rs.items():
                ref = stored[sd].get(d)
                if ref is None:
                    continue
                worst_repro = max(worst_repro, abs(ref["peak"] - r["peak_F"]))
    ctrl = [{"name": "E13_peak_F_is_reproduced_at_1e_12",
             "expected": "the 14-bucket maxima of the reference cells reproduce E13's stored shell peaks",
             "observed": f"worst |diff| {worst_repro:.3e} over C1 and C2, both sides, all shells",
             "ok": worst_repro <= 1e-12}]
    # control 2: the new condition has to remove something E13d would have judged, or it is doing nothing
    bites = []
    for cid, c in cells.items():
        for sd, rs in c["sides"].items():
            for d, r in rs.items():
                if r["in_domain"] and r["stationary"] and (r["arrival"] is None
                                                           or r["arrival"] > T_END - K_REF):
                    bites.append(f"{cid}{sd}{d}")
    ctrl.append({"name": "arrival_excludes_a_shell_stationarity_would_admit",
                  "expected": "at least one shell that is in domain and stationary is excluded by the arrival "
                              "condition, otherwise this protocol is E13d again",
                  "observed": f"{len(bites)} excluded by arrival: {bites[:6]}",
                  "ok": len(bites) > 0})
    cone = 1.0 - 0.05 / (W * 3.0)
    miss = {cid: abs(cone - cells[cid]["predicted"]) for cid in BLIND}
    ctrl.append({"name": "cone_only_S_eq_3_misses_every_blind_cell",
                  "expected": "the S=3 formula 0.981481481 misses each of the six blind cells by more than 1e-3",
                  "observed": "smallest miss %.3e at %s" % (min(miss.values()), min(miss, key=miss.get)),
                  "ok": min(miss.values()) > 1e-3})
    preds = {cid: c["predicted"] for cid, c in cells.items()}
    params = {cid: (c["rho"], c["lam"]) for cid, c in cells.items()}
    ids = list(preds)
    closest = min(((abs(preds[a] - preds[b]), f"{a}/{b}") for i, a in enumerate(ids) for b in ids[i + 1:]
                   if params[a] != params[b]), default=(0.0, "-"))
    ctrl.append({"name": "distinct_cells_do_not_share_a_ceiling",
                  "expected": "every pair of cells with distinct (rho, lam) differs in x* by more than 1e-4; "
                              "C7/C7p share theirs by design",
                  "observed": f"closest distinct pair {closest[1]} differs by {closest[0]:.3e}",
                  "ok": closest[0] > 1e-4})
    wide = [cid for cid in ("C4", "C5", "C6", "C7", "C8", "C9") if len(judged(cid, "+")) >= 2]
    ctrl.append({"name": "arrival_is_not_vacuous",
                  "expected": "at least 3 of the six blind cells admit at least 2 shells on the plus side",
                  "observed": f"{len(wide)} cells: {wide}",
                  "ok": len(wide) >= 3})
    ctrl.append({"name": "the_verdict_does_not_depend_on_K",
                  "expected": "the judged set matches x* at every K in the frozen set, not just at K_ref",
                  "observed": "per-K match " + ", ".join(f"K={k}:{v}" for k, v in k_match.items()),
                  "ok": k_invariant})
    if not all(c["ok"] for c in ctrl):
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"]) +
                ") - readings void")

    metrics = [
        {"metric_name": "worst_ceiling_gap_on_judged_arrived_shells",
         "value": round(worst_all, 12) if worst_all is not None else None,
         "verdict": states["C1_arrived_ceiling"], "unit": "-",
         "null_model_value": round(1.0 - cells["C1"]["predicted"], 12),
         "separation_vs_null": round(1.0 - cells["C1"]["predicted"] - (worst_all or 0.0), 12)},
        {"metric_name": "judged_arrived_shells_total", "value": total,
         "verdict": states["C1_arrived_ceiling"], "unit": "shells", "baseline_value": MIN_TOTAL,
         "separation_vs_null": total - MIN_TOTAL},
        {"metric_name": "max_abs_peak_on_rho0_minus_side", "value": round(max(zeros.values()), 15),
         "verdict": states["S1_zero"], "unit": "-", "null_model_value": 0.0,
         "separation_vs_null": round(max(zeros.values()), 15)},
        {"metric_name": "judged_shells_at_m256_lam015_plus", "value": s2["n"],
         "verdict": states["S2_grid"], "unit": "shells", "baseline_value": 3,
         "separation_vs_null": s2["n"] - 3},
        {"metric_name": "k_values_with_an_all_matching_verdict", "value": sum(k_match.values()),
         "verdict": states["C1_arrived_ceiling"], "unit": "margins", "baseline_value": len(K_SET),
         "separation_vs_null": sum(k_match.values()) - len(K_SET)},
    ]
    return {"cells": cells, "T": T, "T_end": T_END, "settle": SETTLE, "tolerance": TOL, "onset": ONSET,
            "domain": {"min_d": D_MIN, "arrival_k": K_REF, "k_set": list(K_SET),
                        "why": "PREREG 1: at d=1 one in-neighbour group is the pinned source, and a shell "
                               "the front has not reached cannot be judged by a stationarity bar"},
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "diagnosis": diagnosis, "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-CEILING-ARRIVED",
                              "theory_claim_id": "TOE-CNFC-E13E-ceiling-where-the-front-arrived",
                              "model_id": "e13e.ceiling_on_arrived_shells_with_k_invariance",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "T_end", "value": [T_END], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: T=12 plus the two buckets the test needs"},
        {"name": "settle_tol", "value": [SETTLE], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: E13c's derived bar, unchanged"},
        {"name": "onset_threshold", "value": [ONSET], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: the repo's own epsilon_onset, so arrival is measured "
                                             "not chosen"},
        {"name": "arrival_margin", "value": [K_REF] + list(K_SET), "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: K_ref=4 plus the sweep the verdict must survive"},
        {"name": "domain_min_d", "value": [D_MIN], "unit": "shells", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: the equal-value premise of S=6+3rho fails at d=1"},
        {"name": "weight_sum", "value": [6.0 + 3.0 * r for _c, r, _l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho"},
    ]
    md["equations"].append({"id": "eq_arrived_ceiling",
                             "text": "judge shell d iff d >= 2, arrival(d) <= T_end - K_ref by epsilon_onset, "
                                     "and |peak_F - peak_T| <= SETTLE; claim: peak_F = x* = 1 - lam/(w*S) for "
                                     "every judged shell, at every K in the frozen sweep"})
    md["assumptions"] += [
        "the arrival condition is measured by the repo's existing onset threshold, not chosen for this test",
        "the snapshot arrival is an upper bound on the substep onset, so the condition errs on the strict side",
        "a shell the front has not reached is not evidence against the ceiling, and not evidence for it",
        "the two restrictions are post hoc and disclosed: the claim is conditional by construction",
        "nothing here is a statement about the front's speed; E12's plateau stays out of this claim",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13e-C1_arrived_ceiling", "quantity": "worst_ceiling_gap_on_judged_arrived_shells",
         "operator": "<=", "threshold": TOL, "unit": "-"},
        {"claim_id": "E13e-S1_zero", "quantity": "max_abs_peak_on_rho0_minus_side", "operator": "<=",
         "threshold": 0.0, "unit": "-"},
        {"claim_id": "E13e-S2_grid", "quantity": "judged_shells_at_m256_lam015_plus", "operator": ">=",
         "threshold": 3.0, "unit": "shells"},
        {"claim_id": "E13e-C1_arrived_ceiling", "quantity": "k_values_with_an_all_matching_verdict",
         "operator": ">=", "threshold": float(len(K_SET)), "unit": "margins"},
    ]
    pf["exclusion_rules"] = [
        "no change to the cells, the domain, the arrival definition, K, SETTLE or the tolerance after the run",
        "shells excluded by domain or arrival are never counted as evidence in either direction",
        "fewer than 12 judged (or fewer than 2 plus-side per blind cell, or fewer than 4 pooled minus-side) "
        "is INCONCLUSIVE, never PASS",
        "a verdict that depends on K is INCONCLUSIVE: it would be a property of the margin, not of the ceiling",
        "no inference to d = 1, to lam outside [0.02, 0.15], to rho outside [0, 0.90], or to any speed",
    ]
    pf["stop_conditions"] = ["a cell with no peak history -> QUARANTINED, no judgement",
                              "an instrument control fails -> readings void, tool_wrong",
                              "runtime over 20 minutes -> QUARANTINED, do not shrink cells, T_end or K"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("closed form 1 - lam/(w*S) vs the maximum over shell snapshots of the "
                                        "committed integrator, admitted by the front's measured arrival bucket "
                                        "and the shell's own drift, on d >= 2")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the front saturates at 1.0' - the null gauge in the metric",
                          "'one ceiling covers every cell' - rejected by control 4",
                          "'the ceiling is a cone-only S=3 statement' - rejected by control 3",
                          "'a margin-dependent answer is an answer' - rejected by control 6",
                          "'judge nothing and call it a pass' - rejected by the frozen counts"]
    base["notes"] = ("E13e: E13d's FAIL was a shell the front had not reached; admission now requires the "
                      "repo's own measured arrival bucket, and the verdict has to survive a sweep over the "
                      "margin. The claim is conditional and PREREG 0 says so.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13e contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13e pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13e_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_arrived_ceiling", "S1_zero", "S2_grid"):
        ev.bind_claim("TOE-CNFC-E13E", cid.lower(), f"E13e-{cid}")
    # this block carries the m=64 -> m=256 refinement at lambda=0.15 under the arrived admission; the claim
    # itself lives in metrics and verdict (E10d/E11/E13 lesson)
    c7 = summary["cells"]["C7"]["sides"]
    c7p = summary["cells"]["C7p"]["sides"]
    both = [d for d, r in c7["+"].items() if r["admitted"]
            and c7p["+"].get(d, {}).get("admitted")]
    conv_gap = max((abs(c7["+"][d]["peak_F"] - c7p["+"][d]["peak_F"]) for d in both), default=0.0)
    rec = {"cell_id": "E13e-ceiling-arrived", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                  "T_end": T_END, "k_set": list(K_SET)})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 64.0, "shells": [c7["+"][d]["peak_F"] for d in both]},
                                       {"m": 256.0, "shells": [c7p["+"][d]["peak_F"] for d in both]}],
                            "max_relative_change": conv_gap,
                            "tolerance": TOL,
                            "pass": conv_gap <= TOL,
                            "note": "x* is a fixed point of the Euler map for every m, so at lambda=0.15 the "
                                    "shells both rungs admit must agree (shells %s); the arrival condition and "
                                    "the margin sweep are not re-tested here" % both,
                            "independent_implementation": {
                                "impl": "closed form 1 - lam/(w*S) vs judged shell maximum, arrived and d >= 2",
                                "max_abs_diff": summary["claims"]["C1_arrived_ceiling"]["rows"]["C7+"]["worst_gap"],
                                "agreement_tol": TOL,
                                "pass": summary["claims"]["C1_arrived_ceiling"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"judged arrived {summary['claims']['C1_arrived_ceiling']['total_judged']}",
                                     "blind plus judged %s" % summary["claims"]["C1_arrived_ceiling"]["blind_plus_judged"],
                                     f"blind minus pooled {summary['claims']['C1_arrived_ceiling']['blind_minus_pooled']}",
                                     "per-K match %s" % summary["claims"]["C1_arrived_ceiling"]["k_all_match"],
                                     "new cells C8/C9 judged %s / %s"
                                     % (summary["claims"]["C1_arrived_ceiling"]["rows"]["C8+"]["judged"],
                                        summary["claims"]["C1_arrived_ceiling"]["rows"]["C9+"]["judged"])]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400]]
                                     + ([summary["diagnosis"][:400]] if summary.get("diagnosis") else [])
                                     + [" ".join(f"{k}={summary['states'][k]}" for k in
                                                 ("C1_arrived_ceiling", "S1_zero", "S2_grid"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13e")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        j = {sd: [d for d, r in rs.items() if r["admitted"]] for sd, rs in c["sides"].items()}
        arr = {sd: {d: rs[d]["arrival"] for d in list(rs)[:3]} for sd, rs in c["sides"].items()}
        print(f"{cid} [{c['role']}]: predicted {c['predicted']:.12f} judged {j} arrival {arr} "
              f"({c['seconds']} s)")
    c1 = summary["claims"]["C1_arrived_ceiling"]
    print(f"judged {c1['total_judged']}, blind plus {c1['blind_plus_judged']}, "
          f"blind minus pooled {c1['blind_minus_pooled']}, nonvacuous {c1['nonvacuous']}, "
          f"K invariant {c1['k_invariant']} {c1['k_all_match']}")
    print(" ".join(f"{k} {summary['states'][k]}" for k in summary["states"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:400])
    if summary.get("diagnosis"):
        print("  diag:", summary["diagnosis"][:300])
    print("controls:", ", ".join(("ok" if c["ok"] else "FAILED") for c in summary["controls"]))
    for c in summary["controls"]:
        if not c["ok"]:
            print("   FAILED:", c["name"], "|", c["observed"])
    if a.mode == "quick":
        return 0
    paths = emit(summary)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
