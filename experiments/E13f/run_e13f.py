"""E13f - the ceiling has a rate, and the rate knows the one-bucket delay.

E13e settled where the front stops. This asks how fast it gets there. Linearising the committed
rule around x* leaves a scalar delay equation d(d)/dt = lam*d(t-1) - w*S*d(t), whose per-bucket
attenuation exp(-kappa) solves kappa = w*S - lam*exp(kappa) - not the delay-free w*S - lam, which
is 53-60% larger in every cell here. The prediction is computed from (w*S, lam, m) before any cell
runs; the estimator reads only the shell's own recorded series and its own final value.

Frozen in PREREGISTRATION.md: the derivation (no data), the 3% bar and where it comes from, the
estimator and its 1e-2 / 1e-9 window, four cells of which three have never been run, three claims,
the non-vacuity count, five controls and four verdict wordings.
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
E13E_LEDGER = LEDGERS / "E13e_summary.json"

T = 12                        # PREREG 2: same short run as E13e, so peak_F is comparable
T_END = 14                    # PREREG 2: T plus the two buckets E13e's stationarity test needs
D_MAX = 11
D_MIN = 2                     # PREREG 1: E13e's domain, unchanged
ONSET = 1e-6                  # PREREG 1: the repo's own epsilon_onset
SETTLE = 1e-6                 # PREREG 1: E13c's derived bar, unchanged
K_REF = 4                     # PREREG 1: E13e's arrival margin, unchanged
W = 0.9
WIN_HI = 1e-2                 # PREREG 1.2/1.3: above this the dropped term exceeds 1% of kappa
WIN_LO = 1e-9                 # PREREG 1.3: seven decades above double-precision noise
REL = 0.03                    # PREREG 1.2: the bar, derived (1% nonlinearity, 1e-7 noise)
MIN_PAIRS = 2                 # PREREG 1.3: a shell needs two usable pairs to be judged
CV_MAX = 0.15                 # PREREG 4a A1: a trajectory has one kappa, so the pairwise CV is bounded
MIN_TOTAL = 7                 # PREREG 3: frozen, not adjusted
MIN_BLIND = 2                 # PREREG 3: plus-side shells per never-run cell

CELLS = (("C1", 0.35, 0.05, 64),
         ("C10", 0.25, 0.05, 64),
         ("C11", 0.45, 0.03, 64),
         ("C11p", 0.45, 0.03, 256))
REFERENCE = ("C1",)                              # PREREG 2: reproduction, no blind weight
NEW = ("C10", "C11", "C11p")                     # PREREG 0.3: never run before this protocol


def weight_sum(rho: float) -> float:
    """PREREG 2: in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho."""
    return 6.0 + 3.0 * rho


def kappa_delay_free(rho: float, lam: float) -> float:
    """PREREG 1.1: what the same closed form says if the lag is ignored - the null this rejects."""
    return W * weight_sum(rho) - lam


def kappa_pred(rho: float, lam: float, m: int, buckets: int = 60) -> float:
    """PREREG 1.1: iterate d[n+1] = d[n] + (lam*d[n-m] - wS*d[n])/m, take the per-bucket ratio.

    Deterministic in (w*S, lam, m) alone. The lag is m sub-steps because hist is appended once per
    sub-step and the retarded snapshot sits m rows back (toe_cx/causal_model.py), and one bucket is
    m sub-steps.
    """
    wS = W * weight_sum(rho)
    ds = 1.0 / m
    n = buckets * m
    d = [1e-6] * (m + 1 + n)
    for i in range(m, m + n):
        d[i + 1] = d[i] + ds * (lam * d[i - m] - wS * d[i])
    return -math.log(d[m + n - 1] / d[m + n - 1 - m])


def run_cell(cid: str, rho: float, lam: float, m: int) -> dict:
    t0 = time.perf_counter()
    # extent = 2*ceil(t_end)+1: the lattice must be built for the longer run it hosts (E13b)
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
    out = {"cell_id": cid, "rho": rho, "lam": lam, "m": m, "n": g.n, "source": int(src),
           "seconds": round(time.perf_counter() - t0, 2), "sides": {}}
    for sd in (+1, -1):
        rows = {}
        for d in range(1, D_MAX + 1):
            h = hist.get(sd * d)
            if not h:
                continue
            peak_t, peak_f = max(h[:T]), max(h)
            arrival = next((i + 1 for i, v in enumerate(h) if v > ONSET), None)
            rows[str(d)] = {"peak_T": round(peak_t, 12), "peak_F": round(peak_f, 12),
                            "series": [round(v, 15) for v in h],
                            "arrival": arrival,
                            "stationary": abs(peak_f - peak_t) <= SETTLE,
                            "admitted": bool(arrival is not None) and d >= D_MIN
                                        and arrival <= T_END - K_REF
                                        and abs(peak_f - peak_t) <= SETTLE}
        out["sides"]["+" if sd > 0 else "-"] = rows
    return out


def rate_of(series: list[float], peak_f: float) -> dict:
    """PREREG 1.3: distance to the shell's own final value, then the log drop over the window."""
    if peak_f <= 0.0:
        return {"pairs": [], "kappa": None}
    dist = [peak_f - v for v in series]
    pairs = []
    for b in range(len(dist) - 1):
        d0, d1 = dist[b], dist[b + 1]
        if 0.0 < d1 < d0 and d0 / peak_f <= WIN_HI and d1 / peak_f >= WIN_LO:
            pairs.append({"bucket": b, "from": d0 / peak_f, "to": d1 / peak_f,
                          "kappa": math.log(d0 / d1)})
    if len(pairs) < MIN_PAIRS:
        return {"pairs": pairs, "kappa": None}
    first, last = pairs[0], pairs[-1]
    span = (last["bucket"] + 1) - first["bucket"]
    ks = [p["kappa"] for p in pairs]
    mean = sum(ks) / len(ks)
    var = sum((k - mean) ** 2 for k in ks) / len(ks)
    return {"pairs": pairs,
            "kappa": (math.log(first["from"]) - math.log(last["to"])) / span,
            "span": span, "drop_factor": first["from"] / last["to"],
            # PREREG 4a A1: a trajectory has a straight log drop, so the pairwise kappa is one number
            "cv": (math.sqrt(var) / abs(mean)) if mean else float("inf"),
            "kappa_per_pair": [round(k, 6) for k in ks]}



def run() -> dict:
    cells = {}
    for cid, rho, lam, m in CELLS:
        c = run_cell(cid, rho, lam, m)
        if "quarantined" in c:
            return {"quarantined": f"{cid}: {c['quarantined']}"}
        c["predicted_x"] = round(1.0 - lam / (W * weight_sum(rho)), 12)
        c["kappa_pred"] = round(kappa_pred(rho, lam, m), 12)
        c["kappa_null"] = round(kappa_delay_free(rho, lam), 12)
        c["role"] = "reference" if cid in REFERENCE else "blind"
        for sd, rs in c["sides"].items():
            for d, r in rs.items():
                r["rate"] = rate_of(r["series"], r["peak_F"])
                r["judged"] = bool(r["admitted"]) and r["rate"]["kappa"] is not None
                if r["judged"]:
                    r["kappa_meas"] = round(r["rate"]["kappa"], 12)
                    r["rel_err"] = round(abs(r["kappa_meas"] - c["kappa_pred"]) / c["kappa_pred"], 12)
        cells[cid] = c

    def judged(cid: str, sd: str) -> list[int]:
        return sorted(int(d) for d, r in cells[cid]["sides"][sd].items() if r["judged"])

    rows, total, worst, all_match, missed = {}, 0, 0.0, True, []
    for cid, c in cells.items():
        for sd, rs in c["sides"].items():
            adm = judged(cid, sd)
            gaps = {d: rs[str(d)]["rel_err"] for d in adm}
            bad = [d for d, v in gaps.items() if v > REL]
            all_match = all_match and not bad
            worst = max([worst] + list(gaps.values()))
            total += len(adm)
            for d in bad:
                missed.append({"cell_side": f"{cid}{sd}", "d": d,
                               "kappa_meas": rs[str(d)]["kappa_meas"],
                               "kappa_pred": c["kappa_pred"], "kappa_null": c["kappa_null"],
                               "rel_err": rs[str(d)]["rel_err"]})
            rows[f"{cid}{sd}"] = {
                "role": c["role"], "kappa_pred": c["kappa_pred"], "kappa_null": c["kappa_null"],
                "judged": adm, "worst_rel_err": max(gaps.values()) if gaps else None,
                "bad": bad, "ok": bool(adm) and not bad,
                "not_judged_admitted": sorted(int(d) for d, r in rs.items()
                                              if r["admitted"] and not r["judged"])}

    blind_plus = {cid: len(judged(cid, "+")) for cid in NEW}
    nonvacuous = total >= MIN_TOTAL and all(n >= MIN_BLIND for n in blind_plus.values())

    c1 = {"rows": rows, "total_judged": total, "worst_rel_err": round(worst, 12), "tolerance": REL,
          "all_judged_match": all_match, "missed": missed,
          "pass": all_match and nonvacuous, "nonvacuous": nonvacuous,
          "blind_plus_judged": blind_plus}
    s1 = {"blind_plus_judged": blind_plus, "min_required": MIN_BLIND,
          "pass": all(n >= MIN_BLIND for n in blind_plus.values())}
    c11p = judged("C11p", "+")
    s2 = {"judged_plus": c11p, "n": len(c11p),
          "worst_rel_err": rows["C11p+"]["worst_rel_err"],
          "pass": len(c11p) >= MIN_BLIND and rows["C11p+"]["ok"]}
    claims = {"C1_rate": c1, "S1_blind_counts": s1, "S2_second_rung": s2}
    states = {k: ("PASS" if v["pass"] else "FAIL") for k, v in claims.items()}
    if all_match and not nonvacuous:
        states = {k: "INCONCLUSIVE" for k in states}
    state = ("INCONCLUSIVE" if (all_match and not nonvacuous)
             else ("FAIL" if "FAIL" in states.values() else "PASS"))

    # ---- PREREG 3 controls
    e13e = json.loads(E13E_LEDGER.read_text("utf-8"))
    worst_repro = 0.0
    for cid in REFERENCE:
        stored = e13e["cells"][cid]["sides"]
        for sd, rs in cells[cid]["sides"].items():
            for d, r in rs.items():
                ref = stored[sd].get(d)
                if ref is not None:
                    worst_repro = max(worst_repro, abs(ref["peak_F"] - r["peak_F"]))
    ctrl = [{"name": "E13e_peak_F_is_reproduced_at_1e_12",
             "expected": "C1's 14-bucket shell maxima equal E13e's stored peak_F",
             "observed": f"worst |diff| {worst_repro:.3e} over C1, both sides, all shells",
             "ok": worst_repro <= 1e-12}]
    weak = [(f"{cid}{sd}{d}", r["rate"].get("drop_factor")) for cid, c in cells.items()
            for sd, rs in c["sides"].items() for d, r in rs.items()
            if r["judged"] and (r["kappa_meas"] <= 0 or (r["rate"].get("drop_factor") or 1.0) < 10.0)]
    ctrl.append({"name": "the_window_is_a_decay_not_a_fit_to_noise",
                 "expected": "every judged shell has kappa > 0 and its window drops by at least 10x",
                 "observed": f"{len(weak)} judged shells miss it: {weak[:4]}",
                 "ok": not weak})
    null_soft = [(f"{cid}{sd}{d}", round(r["kappa_meas"], 4), c["kappa_null"])
                 for cid, c in cells.items() for sd, rs in c["sides"].items()
                 for d, r in rs.items() if r["judged"]
                 and abs(r["kappa_meas"] - c["kappa_null"]) <= 0.3 * c["kappa_null"]]
    ctrl.append({"name": "delay_free_null_is_rejected",
                 "expected": "no judged shell is within 30% of w*S - lam",
                 "observed": f"{len(null_soft)} judged shells compatible with the null: {null_soft[:3]}",
                 "ok": not null_soft})
    flat = [cid for cid, c in cells.items()
            if abs(c["kappa_pred"] - c["kappa_null"]) <= 0.3 * c["kappa_null"]]
    ctrl.append({"name": "the_prediction_has_power_in_every_cell",
                 "expected": "every cell's predicted kappa is more than 30% away from the delay-free value",
                 "observed": f"cells without power: {flat}",
                 "ok": not flat})
    shared = [d for d in judged("C11", "+") if d in judged("C11p", "+")]
    rung_gap = (max((abs(cells["C11"]["sides"]["+"][str(d)]["kappa_meas"]
                         - cells["C11p"]["sides"]["+"][str(d)]["kappa_meas"]) for d in shared),
                    default=None))
    ctrl.append({"name": "the_rate_is_m_free_as_predicted",
                 "expected": "shared plus-side shells of C11/C11p agree on kappa within 3% of the prediction",
                 "observed": (f"shared {shared}, worst |diff| {rung_gap:.3e}" if shared else "no shared shell"),
                 "ok": bool(shared) and rung_gap <= REL * cells["C11"]["kappa_pred"]})
    # PREREG 4a A1: the claim needs an observable that qualifies as a trajectory. A staircase is not
    # one, and picking the sub-node whose series looks exponential is the red line, so the reference
    # cell has to pass before any reading counts.
    cvs = {f"{cid}{sd}{d}": round(r["rate"]["cv"], 4)
           for cid in REFERENCE for sd, rs in cells[cid]["sides"].items()
           for d, r in rs.items() if r["judged"]}
    worst_cv = max(cvs.values(), default=float("inf"))
    ctrl.append({"name": "bucket_end_envelope_qualifies_as_a_trajectory",
                 "expected": f"C1's pairwise kappa inside the window has CV <= {CV_MAX} on every judged "
                             f"shell, i.e. the log drop is a straight line and one kappa describes it",
                 "observed": f"worst CV {worst_cv:.3f} over C1: " + ", ".join(
                     f"{k}:{v}" for k, v in list(cvs.items())[:6]),
                 "ok": worst_cv <= CV_MAX})
    if not all(c["ok"] for c in ctrl):
        states = {k: "QUARANTINED" for k in states}
        state, failure_type, cls = "FAIL", "tool_wrong", "rejected"
        failed = [c["name"] for c in ctrl if not c["ok"]]
        text = ("an instrument control failed (" + ", ".join(failed) + ") - readings void")
        if "bucket_end_envelope_qualifies_as_a_trajectory" in failed:
            text = ("the bucket-end shell maximum cannot carry a rate: on C1 its tail is a staircase "
                    f"(worst CV {worst_cv:.2f} against the frozen {CV_MAX}), so no reading here is "
                    "evidence about the delayed root")
            diagnosis = ("a shell is 462 sub-nodes over 14 intra-site states on a 33x33 lattice, so the "
                         "maximum of their tails changes argmax as it decays and the local log-slope jumps "
                         "(0.024, 0.136, 0.462, 0.016, 0.003 over five buckets at d=3). The rate lives "
                         "inside one bucket - a node crosses from below onset to 1% of x* within a single "
                         "bucket - so it needs sub-step recording (E09's track_inputs pattern, default-off "
                         "with a no-drift check), which is a separate protocol. A1 was written before any "
                         "never-run cell was touched; PREREG 0.4's argument that the envelope could not be "
                         "the cause was wrong about observables and is corrected there, not deleted")
        else:
            diagnosis = ""
    elif state == "PASS":
        failure_type, cls = None, "supported"
        text = (f"the distance to the ceiling decays at the root of kappa = w*S - lam*exp(kappa) on all "
                f"{total} judged shells across four cells (three never run), worst relative error "
                f"{worst:.2e} against a {REL:.0%} bar; the delay-free root w*S - lam is rejected on every "
                f"shell, and the rate is unchanged between the m=64 and m=256 rungs of (rho=0.45, lam=0.03)")
        diagnosis = ("this is a rate, not a value: it says the approach speed is set by the one-bucket "
                     "lagged coupling. It cannot separate the cells (their predicted roots differ by 0.8-11%, "
                     "PREREG 0.3), so the evidence is the size of the rate, not its rho-slope")
    elif state == "INCONCLUSIVE":
        failure_type, cls = None, "inconclusive"
        need = []
        if total < MIN_TOTAL:
            need.append(f"fewer than {MIN_TOTAL} judged shells in total ({total})")
        short = [c for c, n in blind_plus.items() if n < MIN_BLIND]
        if short:
            need.append(f"fewer than {MIN_BLIND} judged plus-side shells in {short}")
        text = (f"every judged shell matches the predicted rate but the frozen counts are not met: "
                + ", ".join(need)
                + f"; {total} judged, worst relative error {worst:.2e}")
        diagnosis = ("the window 1e-2 -> 1e-9 spans about four buckets at this rate, so the counts fail "
                     "when a shell settles earlier than the arrival rule expects; the fix is sub-bucket "
                     "sampling, not a wider window")
    elif not all_match:
        failure_type, cls = "conjecture_wrong", "rejected"
        parts = [f"{m['cell_side']} d={m['d']} reads {m['kappa_meas']:.4f} vs predicted "
                 f"{m['kappa_pred']:.4f} and delay-free {m['kappa_null']:.4f} "
                 f"({m['rel_err']:.1%} off)" for m in missed[:4]]
        text = (f"the approach rate is not the root of the delayed equation: {len(missed)} judged shells "
                f"miss the {REL:.0%} bar, worst {worst:.1%}; " + "; ".join(parts))
        diagnosis = ("each of these shells is arrived, d >= 2, stationary and monotone inside the 1e-2 "
                     "window, and reads closer to one of the two roots than the bar allows; PREREG 5 says "
                     "the lag arithmetic is what to re-read, not the window")
    else:
        failure_type, cls = "conjecture_wrong", "rejected"
        bad = [k for k, v in claims.items() if not v["pass"]]
        text = f"the rate holds on every judged shell but the remaining claims fail ({bad})"
        diagnosis = ""

    metrics = [
        {"metric_name": "worst_relative_error_of_the_approach_rate",
         "value": round(worst, 12), "verdict": states["C1_rate"], "unit": "-",
         "null_model_value": round(1.0 - cells["C10"]["kappa_null"] / cells["C10"]["kappa_pred"], 12),
         "separation_vs_null": round(1.0 - cells["C10"]["kappa_null"] / cells["C10"]["kappa_pred"]
                                      - worst, 12)},
        {"metric_name": "judged_shells_total", "value": total, "verdict": states["C1_rate"],
         "unit": "shells", "baseline_value": MIN_TOTAL, "separation_vs_null": total - MIN_TOTAL},
        {"metric_name": "judged_plus_shells_at_m256_rung", "value": len(c11p),
         "verdict": states["S2_second_rung"], "unit": "shells", "baseline_value": MIN_BLIND,
         "separation_vs_null": len(c11p) - MIN_BLIND},
        {"metric_name": "blind_cells_with_two_plus_shells", "value": sum(1 for n in blind_plus.values()
                                                                        if n >= MIN_BLIND),
         "verdict": states["S1_blind_counts"], "unit": "cells", "baseline_value": len(NEW),
         "separation_vs_null": sum(1 for n in blind_plus.values() if n >= MIN_BLIND) - len(NEW)},
    ]
    return {"cells": cells, "T": T, "T_end": T_END, "tolerance": REL, "window": [WIN_LO, WIN_HI],
            "min_pairs": MIN_PAIRS, "onset": ONSET, "settle": SETTLE, "k_ref": K_REF, "min_d": D_MIN,
            "claims": claims, "states": states, "controls": ctrl, "metrics": metrics,
            "judgement": {"state": state, "classification": cls, "failure_type": failure_type},
            "diagnosis": diagnosis, "verdict_text": text}


def build_contract(summary: dict) -> Contract:
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E13-CEILING-RATE",
                             "theory_claim_id": "TOE-CNFC-E13F-ceiling-approach-rate-with-delay",
                             "model_id": "e13f.ceiling_rate_is_the_delayed_root",
                             "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] in {"T", "theta", "epsilon"}] + [
        {"name": "T_end", "value": [T_END], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 2: T=12 plus the two buckets E13e's test needs"},
        {"name": "lag_buckets", "value": [1.0], "unit": "buckets", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1.1: hist is appended once per sub-step and the "
                                             "retarded snapshot sits m rows back, so the lag is one bucket"},
        {"name": "rate_bar", "value": [REL], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1.2: 1% nonlinearity at d/x*=1e-2 plus 1e-7 noise"},
        {"name": "window", "value": [WIN_LO, WIN_HI], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREG 1.3: 1e-2 upper bound from the dropped term, 1e-9 floor"},
        {"name": "weight_sum", "value": [weight_sum(r) for _c, r, _l, _m in CELLS], "unit": "-",
         "kind": "defined", "provenance": "analytic",
         "source": "in-degree 9 on the 3x3 block: 3 left + 3 same-column at 1, 3 right at rho"},
        {"name": "kappa_predicted", "value": [summary["cells"][c]["kappa_pred"] for c, *_ in CELLS],
         "unit": "-", "kind": "defined", "provenance": "analytic",
         "source": "PREREG 1.1: root of kappa = w*S - lam*exp(kappa), obtained by iterating the sub-step "
                   "recursion from a flat seed, computed before any cell ran"},
    ]
    md["equations"].append({"id": "eq_ceiling_rate",
                            "text": "d(d)/dt = lam*d(t-1) - w*S*d(t) with d = x* - x, tau = 1 bucket; "
                                    "per-bucket attenuation exp(-kappa), kappa = w*S - lam*exp(kappa); "
                                    "claim: kappa_meas = kappa within 3% on every judged shell"})
    md["assumptions"] += [
        "the lag is one bucket because of the code's retarded snapshot, not because of a modelling choice made here",
        "all nodes of a shell solve the same linear operator, so the envelope observable shares the root",
        "the estimator uses the shell's own final value as the asymptote, so no closed form enters it",
        "shells are judged only where E13e already admitted them: d >= 2, arrived, stationary",
        "a rate is not a speed: nothing here is a statement about the front's plateau (E12 stays out)",
    ]
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E13f-C1_rate", "quantity": "worst_relative_error_of_the_approach_rate",
         "operator": "<=", "threshold": REL, "unit": "-"},
        {"claim_id": "E13f-C1_rate", "quantity": "judged_shells_total", "operator": ">=",
         "threshold": float(MIN_TOTAL), "unit": "shells"},
        {"claim_id": "E13f-S1_blind_counts", "quantity": "blind_cells_with_two_plus_shells",
         "operator": ">=", "threshold": float(len(NEW)), "unit": "cells"},
        {"claim_id": "E13f-S2_second_rung", "quantity": "judged_plus_shells_at_m256_rung",
         "operator": ">=", "threshold": float(MIN_BLIND), "unit": "shells"},
    ]
    pf["exclusion_rules"] = [
        "no change to the cells, the window, the bar, the pair rule or the estimator after the run",
        "a shell with fewer than two usable pairs is not judged, and is not evidence in either direction",
        "fewer than 7 judged shells, or fewer than 2 plus-side per never-run cell, is INCONCLUSIVE",
        "no inference to the ceiling value (E13e), to d = 1, to lam outside [0.02, 0.03, 0.05, 0.15], "
        "to rho outside [0.25, 0.45], or to any speed",
    ]
    pf["stop_conditions"] = ["a cell with no peak history -> QUARANTINED, no judgement",
                             "an instrument control fails -> readings void, tool_wrong",
                             "runtime over 20 minutes -> QUARANTINED, do not shrink cells or the window"]
    pf["frozen_before_run"] = True
    c = base["numerics"]
    c["discretization"] = {"levels": [64.0, 256.0], "variable": "m_substeps"}
    c["independent_implementation"] = ("the scalar delayed root kappa = w*S - lam*exp(kappa), iterated at "
                                       "sub-step resolution from (w*S, lam, m) alone, vs the log drop of the "
                                       "committed nonlinear integrator's shell maxima")
    ed = base["evidence_design"]
    ed["negative_controls"] = [x["name"] for x in summary["controls"]]
    ed["null_models"] = ["'the rate is w*S - lam, the delay-free root' - rejected by control 3",
                          "'the rate is a fit to noise' - rejected by control 2",
                          "'one root covers every cell' - the metric's null, control 4 keeps it live",
                          "'the sub-step discretisation moves the rate' - rejected by control 5",
                          "'judge nothing and call it a pass' - rejected by the frozen counts"]
    base["notes"] = ("E13f: E13e settled where the front stops; this measures how fast it gets there. The "
                      "predicted rate is the root of the one-bucket delayed equation, computed before the "
                      "run, and the delay-free root w*S - lam is 53-60% away in every cell.")
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E13f contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E13f pre-registration changed after the contract was built")
    return ct


def emit(summary: dict) -> list[str]:
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    summary["preregistration_sha256"] = sha256_file(PREREG)
    LEDGERS.mkdir(parents=True, exist_ok=True)
    (LEDGERS / "E13f_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                         negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("C1_rate", "S1_blind_counts", "S2_second_rung"):
        ev.bind_claim("TOE-CNFC-E13F", cid.lower(), f"E13f-{cid}")
    c11 = summary["cells"]["C11"]["sides"]["+"]
    c11p = summary["cells"]["C11p"]["sides"]["+"]
    shared = [d for d, r in c11.items() if r["judged"] and c11p.get(d, {}).get("judged")]
    rung_gap = max((abs(c11[d]["kappa_meas"] - c11p[d]["kappa_meas"]) for d in shared), default=0.0)
    peak_gap = max((abs(c11[d]["peak_F"] - c11p[d]["peak_F"]) for d in shared), default=0.0)
    rec = {"cell_id": "E13f-ceiling-rate", "started_at_utc": utcnow(),
           "finished_at_utc": utcnow(), "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json({"cells": [list(c) for c in CELLS],
                                                                 "T_end": T_END, "window": [WIN_LO, WIN_HI]})],
                      "graph_family": "lattice_open_d2", "n_nodes": summary["cells"]["C1"]["n"],
                      "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1},
           "convergence": {"levels": [{"m": 64.0, "peak_F": [c11[d]["peak_F"] for d in shared]},
                                       {"m": 256.0, "peak_F": [c11p[d]["peak_F"] for d in shared]}],
                            "max_relative_change": round(peak_gap, 12),
                            "tolerance": 1e-6,
                            "pass": peak_gap <= 1e-6,
                            "note": ("this block refines the observable, not the rate: the two rungs of "
                                     "(rho=0.45, lam=0.03) must agree on the shell maxima they share "
                                     f"({shared}) at the frozen 1e-6, as in E13e. The rate comparison itself "
                                     "is void under PREREG 4a A1 and is reported in metrics and verdict, not "
                                     "here"),
                            "independent_implementation": {
                                "impl": "scalar delayed root from (w*S, lam, m) vs the nonlinear integrator's "
                                        "log drop of shell maxima",
                                "max_abs_diff": round(summary["claims"]["C1_rate"]["worst_rel_err"], 12),
                                "agreement_tol": REL,
                                "pass": summary["claims"]["C1_rate"]["pass"]}},
           "metrics": summary["metrics"],
           "controls": {"negative_controls": summary["controls"]},
           "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                          "code_version_pinned": True, "seeds_locked": True, "schema_valid": True,
                          "notes": [f"judged {summary['claims']['C1_rate']['total_judged']}",
                                     "blind plus judged %s" % summary["claims"]["C1_rate"]["blind_plus_judged"],
                                     "predicted kappa %s" % {c: summary["cells"][c]["kappa_pred"] for c in NEW},
                                     "delay-free kappa %s" % {c: summary["cells"][c]["kappa_null"] for c in NEW},
                                     "worst relative error %.3e" % summary["claims"]["C1_rate"]["worst_rel_err"]]},
           "verdict": {"state": summary["judgement"]["state"],
                        "claim_classification": summary["judgement"]["classification"],
                        "reasons": [summary["verdict_text"][:400]]
                                    + ([summary["diagnosis"][:400]] if summary.get("diagnosis") else [])
                                    + [" ".join(f"{k}={summary['states'][k]}" for k in
                                                ("C1_rate", "S1_blind_counts", "S2_second_rung"))],
                        "grade_allowed": "E4_local_numeric",
                        "failure_type": summary["judgement"]["failure_type"]}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    return [str(q.relative_to(ROOT))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e13f")
    ap.add_argument("--mode", default="full", choices=["full", "quick", "smoke"])
    ap.add_argument("--cells", default="", help="comma separated subset, smoke only")
    a = ap.parse_args(argv)
    summary = run()
    if "quarantined" in summary:
        print("QUARANTINED:", summary["quarantined"])
        return 2
    for cid, c in summary["cells"].items():
        j = {sd: [d for d, r in rs.items() if r["judged"]] for sd, rs in c["sides"].items()}
        print(f"{cid} [{c['role']}]: kappa_pred {c['kappa_pred']:.6f} null {c['kappa_null']:.6f} "
              f"judged {j} ({c['seconds']} s)")
    c1 = summary["claims"]["C1_rate"]
    print(f"judged {c1['total_judged']}, blind plus {c1['blind_plus_judged']}, "
          f"nonvacuous {c1['nonvacuous']}, worst rel err {c1['worst_rel_err']:.3e}")
    print(" ".join(f"{k} {summary['states'][k]}" for k in summary["states"]))
    print(f"verdict: {summary['judgement']['state']} / {summary['judgement']['classification']}")
    print(" ", summary["verdict_text"][:400])
    if summary.get("diagnosis"):
        print("  diag:", summary["diagnosis"][:300])
    print("controls:", ", ".join(("ok" if c["ok"] else "FAILED") for c in summary["controls"]))
    for c in summary["controls"]:
        if not c["ok"]:
            print("   FAILED:", c["name"], "|", c["observed"])
    if a.mode in ("quick", "smoke"):
        return 0
    paths = emit(summary)
    print("receipt:", paths[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
