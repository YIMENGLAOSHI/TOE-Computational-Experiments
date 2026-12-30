"""E13d - the closed form on its own domain, tested where no ceiling is known yet.

E13c judged 29 shells and 28 of them landed on 1 - lam/(w*S) to 2e-9; the 29th, C2's d=1, missed by 4.3e-5.
The reason d=1 sits outside the derivation was written after that number was seen, so E13d freezes it into a
protocol: the claim is stated for d >= 2 only, and the weight of the test is moved onto four cells whose
(rho, lam) this protocol has never run - 0.15, 0.60, 0.02, 0.15. d=1 is still recorded and printed, so the
narrowing is visible instead of hidden.

Frozen in PREREGISTRATION.md: T_end=14, SETTLE=TOL, domain d>=2, seven cells and their ceilings, three
claims, the inherited non-vacuity rule with the counts now frozen, six controls and the verdict wordings.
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

T = 12                       # PREREG 2: the short run, kept so peak_T is comparable with E13c
T_END = 14                   # PREREG 2: T plus exactly the two buckets the stationarity test needs
D_MAX = 11                   # PREREG 2: record everything the lattice allows; admission decides
D_MIN = 2                    # PREREG 1: the domain of the closed form - d = 1 is outside the premise
TOL = 1e-6                   # PREREG 2: claim tolerance
SETTLE = 1e-6                # PREREG 2: derived bar, carried over from E13c unchanged
W = 0.9

CELLS = (("C1", 0.35, 0.05, 64),
         ("C2", 0.00, 0.05, 64),
         ("C4", 0.15, 0.05, 64),
         ("C5", 0.60, 0.05, 64),
         ("C6", 0.35, 0.02, 64),
         ("C7", 0.35, 0.15, 64),
         ("C7p", 0.35, 0.15, 256))
REFERENCE = ("C1", "C2")                 # PREREG 2: already run by E13c, used as reproduction only
BLIND = ("C4", "C5", "C6", "C7")         # PREREG 2: never run under this protocol
MIN_TOTAL, MIN_BLIND_PLUS, MIN_BLIND_MINUS = 10, 2, 3   # PREREG 3, all three frozen


def ceiling(rho: float, lam: float) -> float:
    """PREREG 1: x* = 1 - lam/(w*S), S = 6 + 3*rho."""
    return 1.0 - lam / (W * (6.0 + 3.0 * rho))


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    t0 = time.perf_counter()
    # the lattice has to be built for the longer run it will host (extent = 2*ceil(t_end)+1); the inner light
    # cone - every shell this protocol judges - is unchanged by the larger boundary, and control 1 checks
    # that the reference cells still reproduce E13's stored peaks bit for bit.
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
            rows[str(d)] = {"peak_T": round(peak_t, 12), "peak_F": round(peak_f, 12),
                            "drift_over_two_buckets": round(peak_f - peak_t, 15),
                            "admitted": bool(peak_f > 0.0) and abs(peak_f - peak_t) <= SETTLE,
                            "in_domain": d >= D_MIN}
        out["sides"]["+" if sd > 0 else "-"] = rows
    return out


def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        c["predicted"] = round(ceiling(rho, lam), 12)
        c["role"] = "reference" if cid in REFERENCE else "blind"
        cells[cid] = c

    def judged(cid: str, sd: str) -> list[int]:
        """admitted AND in the domain - the only shells the claim speaks about (PREREG 3)"""
        return sorted(int(d) for d, r in cells[cid]["sides"][sd].items()
                      if r["admitted"] and r["in_domain"])

    # ---- C1_domain_ceiling: every judged shell, all cells, both sides, d >= 2 only
    rows = {}
    total = 0
    for cid, c in cells.items():
        for sd, rs in c["sides"].items():
            adm = judged(cid, sd)
            total += len(adm)
            gaps = {d: abs(rs[str(d)]["peak_F"] - c["predicted"]) for d in adm}
            bad = [d for d, v in gaps.items() if v > TOL]
            rows[f"{cid}{sd}"] = {"predicted": c["predicted"], "role": c["role"],
                                   "judged": adm,
                                   "rejected_or_out_of_domain": sorted(
                                       d for d in range(1, D_MAX + 1)
                                       if str(d) in rs and not (rs[str(d)]["admitted"]
                                                                and rs[str(d)]["in_domain"])),
                                   "worst_gap": max(gaps.values()) if gaps else None,
                                   "bad": bad, "ok": bool(adm) and not bad}
    blind_plus = {cid: len(judged(cid, "+")) for cid in BLIND}
    blind_minus_pooled = sum(len(judged(cid, "-")) for cid in BLIND)
    nonvacuous = (total >= MIN_TOTAL
                  and all(n >= MIN_BLIND_PLUS for n in blind_plus.values())
                  and blind_minus_pooled >= MIN_BLIND_MINUS)
    # C2's minus side has no drive at all; that is the structural fact S1_zero states, not a hole in the test
    missing_pairs = [k for k, r in rows.items() if not r["judged"] and k != "C2-"]
    all_match = all(r["ok"] or not r["judged"] for r in rows.values())
    c1 = {"rows": rows, "all_judged_match": all_match,
          "pass": all_match and nonvacuous,
          "total_judged": total, "blind_plus_judged": blind_plus,
          "blind_minus_pooled": blind_minus_pooled,
          "nonvacuous": nonvacuous, "cell_sides_with_no_judged_shell": missing_pairs,
          "domain_min_d": D_MIN}

    # ---- S1_zero: rho=0 keeps the whole minus side at exactly zero at the longer T (reproduction)
    c2m = cells["C2"]["sides"]["-"]
    zeros = {d: r["peak_F"] for d, r in c2m.items()}
    s1 = {"rows": zeros, "pass": all(v == 0.0 for v in zeros.values()), "blind": False}

    # ---- S2_grid: the m=256 rung at lambda=0.15 admits at least three shells on the plus side and passes
    adm_p = judged("C7p", "+")
    s2 = {"admitted_plus": adm_p, "n": len(adm_p),
          "worst_gap": rows["C7p+"]["worst_gap"], "all_match": rows["C7p+"]["ok"],
          "pass": len(adm_p) >= 3 and rows["C7p+"]["ok"]}

    # ---- out of domain: d=1 is recorded everywhere and judged nowhere
    d1 = {}
    for cid, c in cells.items():
        for sd in ("+", "-"):
            r = c["sides"][sd].get("1")
            if r is None:
                continue
            d1[f"{cid}{sd}"] = {"peak_F": r["peak_F"],
                                 "gap_to_x_star": round(r["peak_F"] - c["predicted"], 12),
                                 "admitted": r["admitted"], "judged": False}

    claims = {"C1_domain_ceiling": c1, "S1_zero": s1, "S2_grid": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    all_match = c1["all_judged_match"] and s1["pass"] and s2["all_match"]
    if all_match and not nonvacuous:
        states = {k: "INCONCLUSIVE" for k in states}
    state = "INCONCLUSIVE" if (all_match and not nonvacuous) else (
        "FAIL" if "FAIL" in states.values() else "PASS")

    worst_all = max((r["worst_gap"] for r in rows.values() if r["worst_gap"] is not None), default=None)
    d1_worst = max((abs(v["gap_to_x_star"]) for v in d1.values()), default=None)
    diagnosis = ""
    if state == "PASS":
        failure_type, cls = None, "supported"
        text = ("on its own domain (d >= 2), with the admission bar derived from the claim (1e-6) and fixed "
                "in advance, the ceiling equals 1 - lam/(w*S) on "
                f"{total} judged shells across seven cells - including four never run under this protocol "
                f"(rho=0.15, rho=0.60, lam=0.02, lam=0.15) - worst |gap| = {worst_all:.2e}; the rho=0 minus "
                f"side is still exactly zero at T=14; and the m=256 rung at lam=0.15 admits and passes "
                f"({s2['n']} shells). d=1 is outside this claim by construction and is reported, not judged: "
                f"it reads up to {d1_worst:.2e} off x*")
    elif state == "INCONCLUSIVE":
        failure_type, cls = None, "inconclusive"
        need = []
        if total < MIN_TOTAL:
            need.append(f"fewer than {MIN_TOTAL} judged in domain")
        short = [c for c, n in blind_plus.items() if n < MIN_BLIND_PLUS]
        if short:
            need.append(f"fewer than {MIN_BLIND_PLUS} judged on the plus side of {short}")
        if blind_minus_pooled < MIN_BLIND_MINUS:
            need.append(f"fewer than {MIN_BLIND_MINUS} judged pooled on the minus side of the blind cells")
        text = (f"the admission rule judged {total} in-domain shells and every one matches the closed form, "
                f"but the frozen counts are not met: {', '.join(need)}")
    elif not c1["all_judged_match"]:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, r in rows.items() if not r["ok"] and k != "C2-"] or missing_pairs
        # the readings that break it are named with their values, because where they sit decides what the
        # FAIL is about: a shell whose entire value is below SETTLE cannot move by more than SETTLE, so
        # stationarity is satisfied vacuously and the rule admits a shell the front has not reached
        parts = []
        for k, r in rows.items():
            for d in r["bad"]:
                cid = k[:-1]
                peak = cells[cid]["sides"][k[-1]][str(d)]["peak_F"]
                parts.append(f"{k} d={d} reads {peak:.3e} ({abs(peak - cells[cid]['predicted']):.1e} off)")
        text = (f"the ceiling does not hold on the domain as frozen: worst |gap| = "
                f"{worst_all if worst_all is not None else float('nan'):.3e} at {bad[:4]} - "
                + "; ".join(parts[:4]))
        # kept out of the verdict sentence so the receipt can carry it whole instead of truncated at 400
        diagnosis = ("that shell reads far below x*, which is a hole in the admission rule and not a ceiling "
                     "that moved: a shell whose entire value is smaller than the settle bar cannot move by "
                     "more than the bar, so stationarity holds vacuously and the front's unarrived tip is "
                     "admitted. The FAIL stands as recorded; defining the domain by the front's arrival is "
                     "left to a new protocol, not to a post-run edit of this one")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, v in claims.items() if not v["pass"]]
        text = (f"the ceiling holds on every judged in-domain shell but the remaining claims fail ({bad})")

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
    n_rej = sum(len(r["rejected_or_out_of_domain"]) for k, r in rows.items() if k != "C2-")
    rej_m = len(rows["C1-"]["rejected_or_out_of_domain"])
    ctrl.append({"name": "admission_rejects_something",
                  "expected": "the stationarity rule rejects at least one shell, and at least one on C1's "
                              "minus side",
                  "observed": f"{n_rej} rejected or out of domain in total, {rej_m} on C1-",
                  "ok": n_rej > 0 and rej_m > 0})
    cone = 1.0 - 0.05 / (W * 3.0)
    miss = {cid: abs(cone - cells[cid]["predicted"]) for cid in BLIND}
    ctrl.append({"name": "cone_only_S_eq_3_misses_every_blind_cell",
                  "expected": "the S=3 formula 0.981481481 misses each of C4..C7 by more than 1e-3",
                  "observed": "smallest miss %.3e at %s" % (min(miss.values()),
                                                            min(miss, key=miss.get)),
                  "ok": min(miss.values()) > 1e-3})
    preds = {cid: c["predicted"] for cid, c in cells.items()}
    params = {cid: (c["rho"], c["lam"]) for cid, c in cells.items()}
    ids = list(preds)
    # C7/C7p are the same (rho, lam) at two rungs and share their ceiling by design (PREREG 4a); only pairs
    # with distinct (rho, lam) are compared, otherwise the control could never pass and would void every run
    closest = min(((abs(preds[a] - preds[b]), f"{a}/{b}") for i, a in enumerate(ids) for b in ids[i + 1:]
                   if params[a] != params[b]), default=(0.0, "-"))
    ctrl.append({"name": "distinct_cells_do_not_share_a_ceiling",
                  "expected": "every pair of cells with distinct (rho, lam) differs in x* by more than 1e-4, "
                              "so one number cannot cover the set; C7/C7p share theirs by design",
                  "observed": f"closest distinct pair {closest[1]} differs by {closest[0]:.3e}",
                  "ok": closest[0] > 1e-4})
    live_d1 = [k for k, v in d1.items() if v["peak_F"] > 0.0 and k.split("-")[0] in BLIND]
    ctrl.append({"name": "out_of_domain_d1_is_live_not_empty",
                  "expected": "at least 3 of the four blind cells carry a non-zero peak at d=1, so the "
                              "domain restriction excludes data rather than nothing",
                  "observed": f"{len(live_d1)} live d=1 readings at blind cells: {sorted(live_d1)}",
                  "ok": len(live_d1) >= 3})
    if not all(c["ok"] for c in ctrl):
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        text = ("an instrument control failed (" + ", ".join(c["name"] for c in ctrl if not c["ok"]) +
                ") - readings void")

    metrics = [
        {"metric_name": "worst_ceiling_gap_on_judged_in_domain_shells",
         "value": round(worst_all, 12) if worst_all is not None else None,
         "verdict": states["C1_domain_ceiling"], "unit": "-",
         "null_model_value": round(1.0 - cells["C1"]["predicted"], 12),
         "separation_vs_null": round(1.0 - cells["C1"]["predicted"] - (worst_all or 0.0), 12)},
        {"metric_name": "judged_in_domain_shells_total", "value": total,
         "verdict": states["C1_domain_ceiling"], "unit": "shells", "baseline_value": MIN_TOTAL,
         "separation_vs_null": total - MIN_TOTAL},
        {"metric_name": "max_abs_peak_on_rho0_minus_side", "value": round(max(zeros.values()), 15),
         "verdict": states["S1_zero"], "unit": "-", "null_model_value": 0.0,
         "separation_vs_null": round(max(zeros.values()), 15)},
        {"metric_name": "judged_shells_at_m256_lam015_plus", "value": s2["n"],
         "verdict": states["S2_grid"], "unit": "shells", "baseline_value": 3,
         "separation_vs_null": s2["n"] - 3},
    ]
    return {"cells": cells, "T": T, "T_end": T_END, "settle": SETTLE, "tolerance": TOL,
            "domain": {"min_d": D_MIN, "why": "PREREG 1: at d=1 one of the three in-neighbour groups is the "
                                               "pinned source, so the equal-value premise fails by construct"},
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "out_of_domain_d1": d1, "diagnosis": diagnosis,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-CEILING-DOMAIN-D-GE-2",
                              "theory_claim_id": "TOE-CNFC-E13D-ceiling-on-domain-d-ge-2",
                              "model_id": "e13d.ceiling_restricted_to_its_own_domain",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "T_end", "value": [T_END], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: T=12 plus the two buckets the test needs"},
        {"name": "settle_tol", "value": [SETTLE], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: the bar derived in E13c, carried over unchanged"},
        {"name": "domain_min_d", "value": [D_MIN], "unit": "shells", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1: the equal-value premise of S=6+3rho fails at d=1"},
        {"name": "weight_sum", "value": [6.0 + 3.0 * r for _c, r, _l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho"},
    ]
    md["equations"].append({"id": "eq_domain_ceiling",
                             "text": "admit shell d iff peak_F(d) > 0 and |peak_F(d) - peak_T(d)| <= "
                                     "SETTLE = TOL; claim: peak_F(d) = x* = 1 - lam/(w*S) for every admitted "
                                     "d >= 2; d = 1 is recorded and not judged"})
    md["assumptions"] += [
        "the admission rule and the domain restriction are both frozen before the run; neither is a window",
        "d = 1 is outside the derivation because its in-neighbourhood contains the pinned source, not "
        "because its reading disagrees - that reading is reported in the ledger",
        "a shell that is still climbing is not evidence against the ceiling, and not evidence for it",
        "peak is a maximum over bucket-end snapshots, hence a lower bound on the intra-bucket maximum",
        "nothing here is a statement about the front's speed; E12's plateau stays out of this claim",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13d-C1_domain_ceiling", "quantity": "worst_ceiling_gap_on_judged_in_domain_shells",
         "operator": "<=", "threshold": TOL, "unit": "-"},
        {"claim_id": "E13d-S1_zero", "quantity": "max_abs_peak_on_rho0_minus_side", "operator": "<=",
         "threshold": 0.0, "unit": "-"},
        {"claim_id": "E13d-S2_grid", "quantity": "judged_shells_at_m256_lam015_plus", "operator": ">=",
         "threshold": 3.0, "unit": "shells"},
    ]
    pf["exclusion_rules"] = [
        "no change to T_end, the admission rule, the domain, the cells or the tolerance after the run",
        "rejected and out-of-domain shells are never counted as evidence in either direction",
        "fewer than 10 judged in domain (or fewer than 2 plus-side per blind cell, or fewer than 3 pooled "
        "minus-side) is INCONCLUSIVE, never PASS",
        "no inference from this ceiling to d = 1, to lambda outside [0.02, 0.15], to rho outside "
        "[0, 0.60], or to any speed, drift or asymptotic statement",
    ]
    pf["stop_conditions"] = ["a cell with no peak history -> QUARANTINED, no judgement",
                              "an instrument control fails -> readings void, tool_wrong",
                              "runtime over 20 minutes -> QUARANTINED, do not shrink cells or T_end"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("closed form 1 - lam/(w*S) vs the maximum over shell snapshots of "
                                        "the committed integrator, with admission decided by the shell's own "
                                        "drift and the domain fixed at d >= 2")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the front saturates at 1.0' - the null gauge in the metric",
                          "'one ceiling covers every cell' - rejected by control 4",
                          "'the ceiling is a cone-only S=3 statement' - rejected by control 3",
                          "'judge nothing and call it a pass' - rejected by the frozen counts"]
    base["notes"] = ("E13d: E13c's FAIL on d=1 is turned into a frozen domain (d >= 2) with a structural "
                      "reason, and the claim is then tested on four (rho, lam) cells that had never been run.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13d contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13d pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13d_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_domain_ceiling", "S1_zero", "S2_grid"):
        ev.bind_claim("TOE-CNFC-E13D", cid.lower(), f"E13d-{cid}")
    # this block carries the m=64 -> m=256 refinement at lambda=0.15, a lambda never run at 256 before;
    # the claim itself lives in metrics and verdict (E10d/E11/E13 lesson)
    c7 = summary["cells"]["C7"]["sides"]
    c7p = summary["cells"]["C7p"]["sides"]
    both = [d for d, r in c7["+"].items() if r["admitted"] and r["in_domain"]
            and c7p["+"].get(d, {}).get("admitted") and c7p["+"][d]["in_domain"]]
    conv_gap = max((abs(c7["+"][d]["peak_F"] - c7p["+"][d]["peak_F"]) for d in both), default=0.0)
    rec = {"cell_id": "E13d-ceiling-domain", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                  "T_end": T_END, "domain_min_d": D_MIN})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 64.0, "shells": [c7["+"][d]["peak_F"] for d in both]},
                                       {"m": 256.0, "shells": [c7p["+"][d]["peak_F"] for d in both]}],
                            "max_relative_change": conv_gap,
                            "tolerance": TOL,
                            "pass": conv_gap <= TOL,
                            "note": "x* is a fixed point of the Euler map for every m, so at lambda=0.15 the "
                                    "shells both rungs admit must agree (shells %s); the admission rule and "
                                    "the domain are not re-tested here" % both,
                            "independent_implementation": {
                                "impl": "closed form 1 - lam/(w*S) vs judged shell maximum, d >= 2",
                                "max_abs_diff": summary["claims"]["C1_domain_ceiling"]["rows"]["C7+"]["worst_gap"],
                                "agreement_tol": TOL,
                                "pass": summary["claims"]["C1_domain_ceiling"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"judged in domain {summary['claims']['C1_domain_ceiling']['total_judged']}",
                                     "blind plus judged %s" % summary["claims"]["C1_domain_ceiling"]["blind_plus_judged"],
                                     f"blind minus pooled {summary['claims']['C1_domain_ceiling']['blind_minus_pooled']}",
                                     "judged C4+ %s" % summary["claims"]["C1_domain_ceiling"]["rows"]["C4+"]["judged"],
                                     "out-of-domain d=1 readings reported, none judged"]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400]]
                                     + ([summary["diagnosis"][:400]] if summary.get("diagnosis") else [])
                                     + [" ".join(f"{k}={summary['states'][k]}" for k in
                                                 ("C1_domain_ceiling", "S1_zero", "S2_grid"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13d")
    ap.add_argument("--mode", default="full", choices=["full", "quick"])
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        j = {sd: [d for d, r in rs.items() if r["admitted"] and r["in_domain"]]
             for sd, rs in c["sides"].items()}
        d1s = {sd: rs.get("1", {}).get("peak_F") for sd, rs in c["sides"].items()}
        print(f"{cid} [{c['role']}]: predicted {c['predicted']:.12f} judged {j} "
              f"d1 {d1s} ({c['seconds']} s)")
    c1 = summary["claims"]["C1_domain_ceiling"]
    print(f"judged total {c1['total_judged']}, blind plus {c1['blind_plus_judged']}, "
          f"blind minus pooled {c1['blind_minus_pooled']}, nonvacuous {c1['nonvacuous']}")
    print(" ".join(f"{k} {summary['states'][k]}" for k in summary["states"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:360])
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
