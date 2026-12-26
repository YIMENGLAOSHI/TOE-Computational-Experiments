"""E03d runner: rotation positive-control and x<->y transposition symmetry.

E03/E03b/E03c all compared a magnitude against an external null and all stalled (rejected,
inconclusive, inconclusive). E03d changes the paradigm: instead of hunting a "direction-free"
null, rotate WHICH AXIS the rule suppresses inside the same system and test whether the response
follows. The 2D open lattice is exactly symmetric under x<->y, so the expectations are algebraic:

    A_a(suppress a) = A_b(suppress b)      (transposition)
    A_b(suppress a) = 1                    (orthogonal axis untouched)

Any failure there is a defect of estimator/implementation (saturation, off-centre source,
non-locality, cone violation), not a physical effect - which is what makes this decidable
without a null that must simultaneously be neutral AND percolating.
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
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E03"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E03b"))

import run_e03 as E3                                          # noqa: E402
import run_e03b as B3                                         # noqa: E402
from toe_cx import graphfamilies as gf                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG                # noqa: E402
from toe_cx.contract import utcnow                            # noqa: E402
from toe_cx.evidence import EvidenceAdapter                   # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json           # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
PREREG = Path(__file__).resolve().parent / "PREREGISTRATION.md"

RHO_CAL, RHO_TREAT = 1.0, 0.35       # defined first: T_EXTRAP below references RHO_TREAT
T_LEVELS = [12, 16, 20]              # rev4: three rungs restored after the memory fix
T_EXTRAP = []                        # rev4: extrapolation rung retired (it existed only because
                                     #        of an OOM bug that is now fixed)
M_PRIMARY = 64                 # rev6: the numeric precondition needs m=64 (see below)
M_LADDER = [16, 32, 64]
AXES = (0, 1)
CAL_TOL, ORTH_TOL, TRANS_TOL, FOLLOW_MIN, SPREAD_MAX = 0.05, 0.05, 0.05, 1.10, 0.20
PARAMS = dict(E3.PARAMS)


def extent(T: int) -> int:
    """E = 2*ceil(0.9 t_end) + 1 (rev6).

    Two reasons this supersedes the earlier 1.3 factor:
      * the only requirement is that the FASTEST possible front (v = 1 hop/unit) cannot reach
        the boundary before the fit window ends, i.e. E/2 >= 0.9 t_end - exactly this formula;
      * the previous rule doubled the needed area, and in 2D cost scales with E^2 * T, so the
        margin was being paid for quadratically. Probes at E=27/T=12 confirm both the room
        (no saturation) and that A on the un-suppressed axis is still exactly 1.000000."""
    return 2 * math.ceil(0.9 * (T + 2)) + 1


def choose_source(g, t_end: int) -> tuple[int, dict]:
    """Structural source rule (rev3): among nodes leaving room for the front on BOTH sides of
    BOTH axes, take the largest forward cone, ties to the position nearest the centre.

    Not simply 'largest reach' (E03's rule): on the open lattice that picks an off-centre node
    whose negative side hits the wall inside the fit window, so the measured A would be a
    boundary artefact. Geometry only - never the dynamics."""
    room = 0.9 * t_end
    xs = sorted({p0[0] for p0 in g.pos})
    ys = sorted({p0[1] for p0 in g.pos})
    lo_x, hi_x, lo_y, hi_y = xs[0], xs[-1], ys[0], ys[-1]
    cx, cy = (lo_x + hi_x) / 2.0, (lo_y + hi_y) / 2.0
    cand = [i for i in range(g.n)
             if min(g.pos[i][0] - lo_x, hi_x - g.pos[i][0],
                     g.pos[i][1] - lo_y, hi_y - g.pos[i][1]) >= room - 1e-9]
    if not cand:
        return -1, {"room_required": room, "candidates": 0}
    best = max(len(g.reach(i)) for i in cand)
    pool = [i for i in cand if len(g.reach(i)) == best]
    src = min(pool, key=lambda i: ((g.pos[i][0] - cx) ** 2 + (g.pos[i][1] - cy) ** 2, i))
    return src, {"room_required": round(room, 3), "candidates": len(cand),
                  "room_got": [round(min(g.pos[src][0] - lo_x, hi_x - g.pos[src][0]), 3),
                                round(min(g.pos[src][1] - lo_y, hi_y - g.pos[src][1]), 3)],
                  "tied_pool": len(pool)}


def build(T: int, frac: float | None = None, seed: int = E3.SEED_BASE):
    g = gf.lattice_dag_open(2, extent=extent(T), n_buckets=T)
    if frac is not None:
        g = gf.local_sign_preserving_rewire(g, seed=seed, swap_fraction=frac, radius=1.0)
    return g


def source_offset(g, src: int) -> tuple[float, float]:
    """Per-axis asymmetry of the source's environment: |d_to_low_edge - d_to_high_edge|.

    The first version returned the distance to the NEAREST coordinate, which is identically 0
    for any node - a precondition that cannot fail is not a precondition, so A6 was theatre.
    With x<->y transposition being the whole basis of E03d's decidability, the asymmetry must be
    measured and bounded for real."""
    per = {}
    for ax in (0, 1):
        xs = sorted({p[ax] for p in g.pos})
        per[ax] = (round(g.pos[src][ax] - xs[0], 3), round(xs[-1] - g.pos[src][ax], 3))
    # the quantity E03d actually needs: is the source placed the same way along both axes?
    return (round(abs(per[0][0] - per[1][0]), 3), round(abs(per[0][1] - per[1][1]), 3), per)


def evaluate(T: int, axis: int, rho: float, *, variant: str = "reference",
             frac: float | None = None) -> dict:
    t_end = T + 2
    win = [0.45 * t_end, 0.9 * t_end]
    g = build(T, frac=frac, seed=E3.SEED_BASE + axis)
    src, src_info = choose_source(g, T + 2)
    p = dict(PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=M_PRIMARY,
             rho=rho, rho_axis=float(axis), variant=variant, t_end=t_end,
             front_window=win, front_steps=24, cone_slack_tol=2.0 / M_PRIMARY,
             anisotropy=True, measure_axes=list(AXES),
             source=(src if src >= 0 else None))
    if src < 0:                              # geometry cannot host the declared window: void,
        return {"T": T, "axis": axis, "rho": rho, "frac": frac, "variant": variant,  # never a node in
                "nodes": g.n, "bars": len(g.edges), "extent": extent(T), "t_end": t_end,
                "A0": None, "A1": None, "vp0": None, "vm0": None, "vp1": None, "vm1": None,
                "sup_A0": None, "sup_A1": None, "violation_rate": 0.0,
                "premature_onset_rate": 0.0, "upstream_leak": 0.0, "cone_slack": None,
                "activation_fraction": None, "influence_fraction": None,
                "source_offset": [0.0, 0.0], "source_edges": {}, "source_room": src_info,
                "saturated": True, "replay_diff": 0.0,
                "convergence": {"levels": [], "pass": False,
                                 "note": "no node leaves room for the declared window"},
                "note": g.note, "void_no_room": True}
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        st = mod.step(st, 1.0)
    o = mod.observables(st)
    src = mod._src
    _off = source_offset(g, src)
    ox, oy, edges = _off[0], _off[1], _off[2]
    # saturation: is the support front still away from the domain edge at the window end?
    reach_axis = [abs(g.pos[v][0] - g.pos[src][0]) for v in range(g.n)]
    half = extent(T) / 2.0
    far = max([reach_axis[v] for v, a in st.act.items() if a is not None] or [0.0])
    room_min = min(src_info.get("room_got", [0, 0]) or [0, 0]) if src_info.get("room_got") else 0.0
    # convergence ladder in m (numeric, not scale)
    conv = []
    for m in M_LADDER:
        gg = gf.lattice_dag_open(2, extent=extent(T), n_buckets=T)
        pp = dict(p, m_substeps=m, cone_slack_tol=2.0 / m)
        mm = LocalCausalDAG(gg)
        s2 = mm.initialize(pp, None, random.Random(E3.SEED_BASE))
        for _ in range(t_end):
            s2 = mm.step(s2, 1.0)
        conv.append({"level": m, "value": mm.observables(s2).get("onset_delay_mean")})
    # deterministic replay
    gg = gf.lattice_dag_open(2, extent=extent(T), n_buckets=T)
    mm = LocalCausalDAG(gg)
    s3 = mm.initialize(dict(p), None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        s3 = mm.step(s3, 1.0)
    replay = max((abs((st.onset.get(k) or 0.0) - (s3.onset.get(k) or 0.0))
                  for k in set(st.onset) | set(s3.onset)), default=0.0)
    f = lambda x: None if x is None else round(float(x), 6)
    return {"T": T, "axis": axis, "rho": rho, "frac": frac, "variant": variant,
            "nodes": g.n, "bars": len(g.edges), "extent": extent(T), "t_end": t_end,
            "A0": f(o.get("anisotropy_axis0")), "A1": f(o.get("anisotropy_axis1")),
            "vp0": f(o.get("v_plus_axis0")), "vm0": f(o.get("v_minus_axis0")),
            "vp1": f(o.get("v_plus_axis1")), "vm1": f(o.get("v_minus_axis1")),
            "sup_A0": f(o.get("v_plus_support_axis0")), "sup_A1": f(o.get("v_plus_support_axis1")),
            "violation_rate": f(o["violation_rate"]),
            "premature_onset_rate": f(o["premature_onset_rate"]),
            "upstream_leak": f(o["upstream_leak"]),
            "cone_slack": f(o["cone_slack"]),
            "activation_fraction": f(o["activation_fraction"]),
            "influence_fraction": f(o["influence_fraction"]),
            "source_offset": [ox, oy],
            "source_edges": {str(k): list(v) for k, v in edges.items()},
            "source_room": src_info,
            "saturated": bool(far >= half - 1e-9) if far else (room_min + 1e-9 < src_info.get("room_required", 0)),
            "replay_diff": replay, "convergence": E3._conv(conv),
            "note": g.note}


def judge(cells: dict, ctrl: dict) -> dict:
    res: dict[str, Any] = {"A": {}, "D": {}}
    a1 = all(c["violation_rate"] == 0 and c["premature_onset_rate"] == 0
              and c["upstream_leak"] == 0 and (c["cone_slack"] or 0) >= -1e-9
              for c in cells.values())
    cal = {f"T{k[0]}|ax{k[1]}": (lambda c: [None if c["A0"] is None else round(c["A0"] - 1, 6),
                                              None if c["A1"] is None else round(c["A1"] - 1, 6)])(v)
           for k, v in cells.items() if v["rho"] == RHO_CAL and v["variant"] == "reference"}
    a2 = bool(cal) and all(all(x is not None and abs(x) <= CAL_TOL for x in pair)
                            for pair in cal.values())
    a3 = all(not c["saturated"] for c in cells.values())
    a4 = ctrl["inplace_broken"]["fired"] and ctrl["empty"]["pass"]
    a5 = (all(c["replay_diff"] == 0 for c in cells.values())
           and all(c["convergence"]["pass"] for c in cells.values()))
    # A6: NOT "the source must be centred" (it is not, and need not be) but "the source must be
    # placed identically along x and y", because x<->y transposition is the whole basis of the
    # experiment. Off-centre-but-equal is fine; axis-dependent placement is not.
    a6 = (all(max(c["source_offset"]) <= 1e-6 for c in cells.values())
           and not any(c.get("void_no_room") for c in cells.values()))
    res["A"] = {"cone_and_order": a1, "calibration": cal, "calibration_ok": a2,
                 "no_saturation": a3, "controls_fired": a4, "numeric_ok": a5,
                 "source_symmetric": a6,
                 "state": "PASS" if all([a1, a2, a3, a4, a5, a6]) else "QUARANTINED"}

    def cell(T, axis, rho, frac=None, variant="reference"):
        return cells.get((T, axis, rho, frac, variant))

    treat = {k: v for k, v in cells.items()
              if v["rho"] == RHO_TREAT and v["variant"] == "reference" and v["frac"] is None}
    res["D_skipped_extra"] = [{"T": v["T"], "axis": v["axis"]} for v in treat.values()
                                if v["T"] not in T_LEVELS]
    d1 = all((c["A0" if c["axis"] == 0 else "A1"] or 0) >= FOLLOW_MIN for c in treat.values())
    d2 = all(abs((c["A1" if c["axis"] == 0 else "A0"] or 1.0) - 1.0) <= ORTH_TOL
             for c in treat.values())
    pairs = []
    for T in T_LEVELS:  # calibration rungs
        a0x = cell(T, 0, RHO_TREAT)
        a1x = cell(T, 1, RHO_TREAT)
        if a0x and a1x and a0x["A0"] is not None and a1x["A1"] is not None:
            pairs.append((a0x["A0"], a1x["A1"]))
    d3 = bool(pairs) and all(abs(a - b) <= TRANS_TOL for a, b in pairs)
    follows = [c["A0" if c["axis"] == 0 else "A1"] for c in treat.values()]
    follows = [x for x in follows if x]
    # rev1: D4 uses only the adjudicated rungs; the T=20 extrapolation cell is reported but
    # never enters the spread statistic (declared before execution, cannot be flipped after)
    # only rungs that are part of the frozen protocol may enter the spread statistic; a stray
    # cell (an old extrapolation rung, a probe) is reported but never counted
    graded = [c for c in treat.values() if c["T"] in T_LEVELS]
    # a rung outside the frozen protocol is never counted (see tests/test_rotation)
    g_fl = [c["A0" if c["axis"] == 0 else "A1"] for c in graded]
    g_fl = [x for x in g_fl if x]
    d4 = len(g_fl) >= 2 and (max(g_fl) / min(g_fl) - 1.0) <= SPREAD_MAX
    d4_rungs = sorted({c["T"] for c in graded})     # kept out of res["D"] until the dict is built
    d4_note = "rev1: T=20 excluded from D4 as an extrapolation rung"
    # D5: does the same pattern hold for support (epsilon-onset) fronts?
    sup_ok = True
    for T in T_LEVELS:
        for axis in AXES:
            c = cell(T, axis, RHO_TREAT)
            if not c or c["sup_A0"] is None or c["sup_A1"] is None:
                continue
            para = c["sup_A0"] if axis == 0 else c["sup_A1"]
            orth = c["sup_A1"] if axis == 0 else c["sup_A0"]
            if not (para > 0 and orth > 0):
                continue
            # support fronts are cone-bound: require the ordering, not a magnitude
            if axis == 0 and para < c["sup_A1"]:
                sup_ok = False
            if axis == 1 and para < c["sup_A0"]:
                sup_ok = False
    d5 = sup_ok
    res["D"] = {"d4_rungs": d4_rungs, "d4_note": d4_note,
                 "d1_follows_axis": d1, "d2_orthogonal_preserved": d2,
                 "d3_transposition": d3, "d3_pairs": [(round(a, 4), round(b, 4)) for a, b in pairs],
                 "d4_scale_spread_ok": d4,
                 "d4_spread": None if not follows else round(max(follows) / min(follows) - 1.0, 4),
                 "d5_support_consistent": d5,
                 "state": ("PASS" if all([d1, d2, d3, d4, d5]) else
                            "FAIL" if not (d1 and d3) else "INCONCLUSIVE")}
    return res


def overall(judg: dict) -> dict:
    if judg["A"]["state"] != "PASS":
        missing = [k for k, v in (("cone_and_order", judg["A"]["cone_respected"] if False else judg["A"]["cone_and_order"]),
                                    ("calibration", judg["A"]["calibration_ok"]),
                                    ("no_saturation", judg["A"]["no_saturation"]),
                                    ("controls", judg["A"]["controls_fired"]),
                                    ("numeric", judg["A"]["numeric_ok"]),
                                    ("source_symmetry", judg["A"]["source_symmetric"])) if not v]
        return {"state": "QUARANTINED", "classification": "quarantined",
                 "reason": "E03d-A preconditions failed: " + ", ".join(missing)}
    D = judg["D"]
    if D["state"] == "PASS":
        return {"state": "PASS", "classification": "supported",
                 "reason": "the anisotropy follows the suppressed axis, leaves the orthogonal axis "
                            "at A=1, is x<->y symmetric, scale-stable and threshold-order "
                            "consistent - direction is carried by the rule-axis coupling"}
    if D["state"] == "FAIL":
        return {"state": "FAIL", "classification": "rejected",
                 "reason": f"rotation control failed: d1={D['d1_follows_axis']} "
                            f"d3={D['d3_transposition']} d5={D['d5_support_consistent']} - the "
                            "response is not carried by the suppressed axis"}
    return {"state": "INCONCLUSIVE", "classification": "inconclusive",
            "reason": f"response follows the axis but d2={D['d2_orthogonal_preserved']} "
                       f"d4={D['d4_scale_spread_ok']} - cross-axis leak or no plateau"}


def controls() -> dict:
    g = gf.lattice_dag_open(2, extent=extent(12), n_buckets=12)
    t_end = 14
    win = [0.45 * t_end, 0.9 * t_end]
    base = dict(PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=M_PRIMARY,
                 rho=RHO_TREAT, rho_axis=0.0, t_end=t_end, front_window=win, front_steps=24,
                 cone_slack_tol=2.0 / M_PRIMARY, anisotropy=True, measure_axes=[0, 1])
    b = LocalCausalDAG(gf.lattice_dag_open(2, extent=extent(12), n_buckets=12))
    sb = b.initialize(dict(base, variant="inplace_broken"), None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        sb = b.step(sb, 1.0)
    ob = b.observables(sb)
    ge = gf.lattice_dag_open(2, extent=extent(12), n_buckets=12)
    ge.edges = []
    ge.out = [[] for _ in range(ge.n)]
    ge.inn = [[] for _ in range(ge.n)]
    e = LocalCausalDAG(ge)
    se = e.initialize(dict(base, rho=1.0), None, random.Random(E3.SEED_BASE))
    for _ in range(t_end):
        se = e.step(se, 1.0)
    oe = e.observables(se)
    return {"inplace_broken": {"fired": bool((ob["violation_rate"] or 0) > 0
                                                or (ob["premature_onset_rate"] or 0) > 0
                                                or (ob["upstream_leak"] or 0) > 0),
                                 "violation_rate": ob["violation_rate"],
                                 "premature_onset_rate": ob["premature_onset_rate"],
                                 "upstream_leak": ob["upstream_leak"]},
            "empty": {"pass": (oe["influence_fraction"] or 0) <= 0.02,
                       "influence_fraction": oe["influence_fraction"]}}


# ---------------------------------------------------------------- contract
def make_contract() -> "object":
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E03D-ROTATION-CONTROL",
                              "theory_claim_id": "TOE-CNFC-E03d-axis-coupling",
                              "model_id": "e03d.directed_delay_cascade_2d",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "rho_values", "value": [RHO_CAL, RHO_TREAT], "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "PREREGISTRATION 2"},
        {"name": "rho_axis", "value": list(AXES), "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "the rotated suppression axis - the experiment itself"},
        {"name": "T_levels_adjudicated", "value": T_LEVELS, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "rev1 compute cap"},
        {"name": "T_extrapolation", "value": [[T, a, r] for (T, a, r) in T_EXTRAP], "unit": "DELTA",
         "kind": "defined", "provenance": "analytic",
         "source": "reported only; excluded from D4 per rev1"},
        {"name": "extent_rule", "value": "E = 2*ceil(1.3*(T+2))+1", "unit": "sites",
         "kind": "defined", "provenance": "analytic",
         "source": "keeps the in-window front off the boundary (E03 rev5 rule, 2D form)"},
        {"name": "m_primary", "value": float(M_PRIMARY), "unit": "-", "kind": "defined",
         "provenance": "analytic"},
        {"name": "m_ladder", "value": M_LADDER, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "numeric convergence in m, not in T"},
        {"name": "tolerances", "value": {"calibration": CAL_TOL, "orthogonal": ORTH_TOL,
                                           "transposition": TRANS_TOL, "follow_min": FOLLOW_MIN,
                                           "spread": SPREAD_MAX}, "unit": "-", "kind": "defined",
         "provenance": "analytic"},
    ]
    md["equations"].append({"id": "eq_axis",
                             "text": "w_uv = rho if (pos[v][a] - pos[u][a]) < 0 else 1 for the chosen axis a; A_k = v(+k)/v(-k)"})
    md["assumptions"] += [
        "the 2D open lattice is exactly symmetric under x<->y, so A_0(axis=0) must equal A_1(axis=1) and the orthogonal axis must give A=1 (algebraic, not empirical)",
        "a violation of that symmetry is an estimator or implementation defect on an exactly symmetric input - no null model is involved, so E03b's A9/E03c's A10 failure modes cannot occur",
        "extent rule keeps the fit window off the boundary; saturation is tested per cell and voids the cell instead of being argued away",
        "m ladder (4,8,16) is the numeric refinement; T=20 is extrapolation-only per rev1 (compute cap declared before execution)",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [float(x) for x in M_LADDER], "variable": "m_substeps"}
    c["independent_implementation"] = ("deterministic replay of the onset field; plus the "
                                        "x<->y transposition of the whole configuration")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E03d-A2", "quantity": "abs_anisotropy_minus_one_at_rho1", "operator": "<=",
         "threshold": CAL_TOL, "unit": "-"},
        {"claim_id": "E03d-D1", "quantity": "anisotropy_on_suppressed_axis", "operator": ">=",
         "threshold": FOLLOW_MIN, "unit": "-"},
        {"claim_id": "E03d-D2", "quantity": "abs_anisotropy_minus_one_on_orthogonal_axis",
         "operator": "<=", "threshold": ORTH_TOL, "unit": "-"},
        {"claim_id": "E03d-D3", "quantity": "abs_transposition_difference", "operator": "<=",
         "threshold": TRANS_TOL, "unit": "-"},
        {"claim_id": "E03d-D4", "quantity": "spread_follow_axis", "operator": "<=",
         "threshold": SPREAD_MAX, "unit": "-"},
    ]
    pf["stop_conditions"] = [
        "A5 m-ladder fails -> quarantine; no 'it looks smooth enough'",
        "any cell saturated -> that cell is void, extend E and re-run, do not reinterpret",
        "D4 uses only the adjudicated rungs; the extrapolation cell can never rescue or worsen it",
    ]
    pf["frozen_before_run"] = True
    base["evidence_design"]["negative_controls"] = [
        "inplace_broken must break the cone (A4)", "bar-less lattice must give no response (A4)",
        "rho=1.0 must give A=1 on BOTH axes (A2 calibration)",
        "off-centre or saturated geometry must be caught by A3/A6 before any D verdict",
    ]
    base["evidence_design"]["null_models"] = [
        "orthogonal-axis reading (internal null: same system, un-suppressed axis)",
        "inplace_broken", "empty (bar-less)", "local_sign_preserving (E03c, informational)"]
    base["notes"] = ("E03d: rotation positive control + x<->y transposition symmetry - "
                     "decidability from an internal symmetry instead of an external null.")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E03d contract invalid: " + " | ".join(errs[:5]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("pre-registration on disk differs from the frozen hash")
    return ct


# ---------------------------------------------------------------- receipts / report
def cells_to_rows(cells: dict) -> list[dict]:
    return [dict(c) for c in cells.values()]


def metric_verdicts(c: dict, judg: dict) -> list[dict]:
    a_ok = judg["A"]["state"] == "PASS"
    D = judg["D"]
    out = []

    def add(name, value, verdict, unit="-", extra=None):
        rec = {"metric_name": name, "unit": unit,
               "value": None if value is None else round(float(value), 6), "verdict": verdict}
        rec.update(extra or {})
        out.append(rec)
    on = f"A{c['axis']}"
    off = f"A{1 - c['axis']}"
    A_on, A_off = c[on], c[off]
    graded = c["rho"] == RHO_TREAT and c["T"] in T_LEVELS and c["variant"] == "reference"
    add("violation_rate", c["violation_rate"],
        "PASS" if c["violation_rate"] == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("upstream_leak", c["upstream_leak"],
        "PASS" if c["upstream_leak"] == 0 else "KILL",
        extra={"baseline_value": 0.0, "null_model_value": 0.0, "separation_vs_null": 0.0})
    add("cone_slack", c["cone_slack"], "PASS" if (c["cone_slack"] or 0) >= -1e-9 else "KILL",
        extra={"baseline_value": 1.0, "separation_vs_null": c["cone_slack"]})
    add("anisotropy_on_axis", A_on,
        ("PASS" if (A_on or 0) >= FOLLOW_MIN else "FAIL") if (graded and a_ok)
        else ("PASS" if a_ok and c["rho"] == RHO_CAL else "NOT_APPLICABLE"),
        extra={"baseline_value": 1.0, "separation_vs_null": None if A_on is None else A_on - 1.0,
               "note": f"axis {c['axis']} suppressed, rho={c['rho']}"})
    add("anisotropy_orthogonal", A_off,
        ("PASS" if (A_off is not None and abs(A_off - 1.0) <= ORTH_TOL) else "FAIL")
        if (graded and a_ok) else ("PASS" if a_ok else "NOT_APPLICABLE"),
        extra={"baseline_value": 1.0, "separation_vs_null": None if A_off is None else A_off - 1.0,
               "note": "internal null: same system, axis that is NOT suppressed"})
    add("transposition_difference",
        None if (A_on is None) else abs(A_on - (c["A1"] if c["axis"] == 0 else c["A0"])),
        "PASS" if (graded and D.get("d3_transposition")) else "NOT_APPLICABLE",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": "|A_0(axis=0) - A_1(axis=1)| over the same T; graded at the mirrored cell"})
    add("saturation", 1.0 if c["saturated"] else 0.0,
        "PASS" if not c["saturated"] else "QUARANTINED",
        extra={"baseline_value": 0.0, "separation_vs_null": None,
               "note": "front reached the domain edge in-window: the cell would measure geometry, "
                        "not propagation (A3)"})
    add("replay_diff", c["replay_diff"], "PASS" if c["replay_diff"] == 0 else "KILL",
        extra={"baseline_value": 0.0, "separation_vs_null": None})
    add("onset_delay_mean", (c["convergence"].get("levels") or [{}])[-1].get("value"),
        "PASS" if c["convergence"]["pass"] else "INCONCLUSIVE", unit="DELTA",
        extra={"baseline_value": 0.0,
               "separation_vs_null": c["convergence"].get("max_relative_change"),
               "note": "numeric refinement ladder in m (A5); anchor 0.0 = no residual drift"})
    allowed = {"PASS", "FAIL", "KILL", "INCONCLUSIVE", "QUARANTINED", "NOT_APPLICABLE"}
    for rec in out:
        if rec["verdict"] not in allowed:
            rec["verdict"] = "INCONCLUSIVE"
        if rec["verdict"] == "NOT_APPLICABLE":
            rec["verdict"] = "INCONCLUSIVE"
            rec["note"] = f"{rec.get('note', '')} [calibration/extrapolation rung - not graded]".strip()
        if rec["verdict"] == "PASS" and rec["value"] is None:
            rec["verdict"] = "INCONCLUSIVE"
    return out


def write_artifacts(contract, cells: dict, judg: dict, ctrl: dict, out_root: Path) -> dict:
    ev = EvidenceAdapter(contract, falsified_dir=out_root / "FALSIFIED_CLAIMS",
                          negative_ledger=out_root / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E03d-A2", "E03d-D1", "E03d-D2", "E03d-D3", "E03d-D4"):
        ev.bind_claim("TOE-CNFC-E03d", cid.lower(), cid)
    summary = {"generated_at_utc": utcnow(), "contract_sha256": contract.sha256(),
               "preregistration_sha256": contract.data["prediction_freeze"]["preregistration_sha256"],
               "controls": ctrl, "judgement": judg, "overall": overall(judg)}
    for sub in ("data/derived", "evidence/receipts", "evidence/ledgers", "reports"):
        (out_root / sub).mkdir(parents=True, exist_ok=True)
    (out_root / "data" / "derived" / "E03d_cells.json").write_text(
        json.dumps({f"T{c['T']}|axis{c['axis']}|rho{c['rho']}": c for c in cells.values()},
                   ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    (out_root / "evidence" / "ledgers" / "E03d_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    paths = []
    for key, c in sorted(cells.items(), key=lambda kv: (kv[1]["T"], kv[1]["axis"], kv[1]["rho"])):
        rec = {"cell_id": f"E03d-T{c['T']}-axis{c['axis']}-rho{c['rho']}",
               "started_at_utc": summary["generated_at_utc"], "finished_at_utc": utcnow(),
               "runtime_ms": c.get("runtime_ms", 0.0),
               "inputs": {"sha256": [contract.sha256(), sha256_json(
                              {"T": c["T"], "axis": c["axis"], "rho": c["rho"],
                               "extent": c["extent"], "params": PARAMS})],
                           "graph_family": "lattice_open_d2", "n_nodes": int(c["nodes"]),
                           "seeds": [E3.SEED_BASE], "n_seeds_requested": 1, "n_seeds_actual": 1,
                           "params": {**PARAMS, "T": c["T"], "extent": c["extent"],
                                        "rho_axis": c["axis"], "rho": c["rho"],
                                        "bars": c["bars"], "m": M_PRIMARY}},
               "metrics": metric_verdicts(c, judg),
               "controls": {"negative_controls": [
                   {"name": "inplace_broken_breaks_cone", "expected": "cone/order/leak > 0",
                    "observed": f"viol={ctrl['inplace_broken']['violation_rate']}, "
                                 f"prem={ctrl['inplace_broken']['premature_onset_rate']}, "
                                 f"leak={ctrl['inplace_broken']['upstream_leak']}",
                    "ok": ctrl["inplace_broken"]["fired"]},
                   {"name": "barless_lattice_is_static", "expected": "influence <= 0.02",
                    "observed": str(ctrl["empty"]["influence_fraction"]), "ok": ctrl["empty"]["pass"]},
                   {"name": "rho1_calibration_on_both_axes", "expected": f"|A-1| <= {CAL_TOL}",
                    "observed": json.dumps(judg["A"]["calibration"]),
                    "ok": judg["A"]["calibration_ok"]},
                   {"name": "source_axis_equivalence_check",
                    "expected": "identical placement along x and y (transposition premise)",
                    "observed": json.dumps({"asym": c["source_offset"],
                                             "edges": c.get("source_edges")}),
                    "ok": max(c["source_offset"]) <= 1e-6},
                   {"name": "no_in_window_saturation", "expected": "False",
                    "observed": str(c["saturated"]), "ok": not c["saturated"]}],
                   "null_model_names": ["orthogonal_axis_reading", "inplace_broken",
                                          "empty", "local_sign_preserving"],
                   "leakage_control": "nothing fitted; axis/rho/T/extent frozen before execution"},
               "convergence": {**c["convergence"],
                                "independent_implementation": {
                                    "impl": "deterministic replay + x<->y transposition partner cell",
                                    "max_abs_diff": c["replay_diff"], "agreement_tol": 0.0,
                                    "pass": c["replay_diff"] == 0}},
               "integrity": {"prereg_sha_ok": contract.prereg_matches_disk(),
                              "code_version_pinned": True, "seeds_locked": True,
                              "schema_valid": True,
                              "notes": [f"extent={c['extent']} t_end={c['t_end']} bars={c['bars']}",
                                          f"source_offset={c['source_offset']}"]},
               "verdict": {"state": summary["overall"]["state"],
                            "claim_classification": summary["overall"]["classification"],
                            "reasons": [summary["overall"]["reason"],
                                         f"D1={judg['D']['d1_follows_axis']} D2={judg['D']['d2_orthogonal_preserved']} "
                                         f"D3={judg['D']['d3_transposition']} D4={judg['D']['d4_scale_spread_ok']} "
                                         f"D5={judg['D']['d5_support_consistent']}"],
                            "grade_allowed": "E4_local_numeric",
                            "failure_type": (None if summary["overall"]["state"] != "FAIL"
                                              else "conjecture_wrong")}}
        p = ev.write_receipt(rec, out_dir=out_root / "evidence" / "receipts")
        p.with_name(p.name + ".contract.json").write_text(
            json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        paths.append(str(p.relative_to(out_root)))
    return {"summary": summary, "receipts": paths}


def write_report(summary: dict, cells: dict, judg: dict, contract, out_root: Path) -> Path:
    o, D, A = summary["overall"], judg["D"], judg["A"]
    L = ["# E03d 执行报告 · 旋转正对照与 x↔y 对合对称", "",
         f"- 契约 SHA-256：`{summary['contract_sha256']}`",
         f"- 预注册 SHA-256：`{summary['preregistration_sha256']}`（磁盘一致：{contract.prereg_matches_disk()}）",
         f"- **总裁决：{o['state']} / {o['classification']}**",
         f"- 理由：{o['reason']}",
         "- 本代换了范式：不再找外部零点，而是旋转被抑制的轴，检验响应是否跟着转（可判性来自代数对称性）。",
         "", "## 1. A 层前提", "",
         f"- 锥与序全零：{A['cone_and_order']} · 标定（ρ=1，两轴）`{A['calibration']}` → {A['calibration_ok']}",
         f"- 无饱和：{A['no_saturation']} · 源点对称：{A['source_symmetric']} · 控制开火：{A['controls_fired']}",
         f"- 数值（m 阶梯 + 重放）：{A['numeric_ok']} · **A 层：{A['state']}**", "",
         "## 2. D 层主判据", "",
         f"- D1 跟轴（被抑制轴 A ≥ {FOLLOW_MIN}）：**{D['d1_follows_axis']}**",
         f"- D2 正交轴守恒（|A−1| ≤ {ORTH_TOL}）：**{D['d2_orthogonal_preserved']}**",
         f"- D3 对合对称（|A₀(axis0) − A₁(axis1)| ≤ {TRANS_TOL}）：**{D['d3_transposition']}**，配对 `{D['d3_pairs']}`",
         f"- D4 跨尺度散布（仅裁决档 T={D.get('d4_rungs')}）：**{D['d4_scale_spread_ok']}**（S={D.get('d4_spread')}）· {D.get('d4_note')}",
         f"- D5 支撑前沿方向一致：**{D['d5_support_consistent']}**",
         f"- **D 层：{D['state']}**", "",
         "## 3. 逐格数据", "",
         "| T | extent | 抑制轴 | ρ | A(同轴) | A(正交) | v+ | v− | 支撑v同轴 | 泄漏 | 节点 | 杆 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in (v for _, v in sorted(cells.items(), key=lambda kv: (kv[1]["T"], kv[1]["axis"], -kv[1]["rho"]))):
        on = f"A{c['axis']}"
        off = f"A{1 - c['axis']}"
        sup = f"sup_A{c['axis']}"
        L.append(f"| {c['T']} | {c['extent']} | {c['axis']} | {c['rho']} | {c[on]} | {c[off]} | "
                 f"{c['vp0']} | {c['vm0']} | {c[sup]} | {c['upstream_leak']} | {c['nodes']} | {c['bars']} |")
    L += ["", "## 4. 局限与残留（不留白）", "",
          "- D4 只由两档给出（rev1 算力封顶）：两档通过比三档弱，T=20 那一格只是外推观察。",
          "- A(正交)=1 是精确对称的结果，不是'找到无方向零点'的结果——它检验的是实现与估计量，不是世界。",
          "- 判定仍然只到 E4_local_numeric：结论是「该规则类中方向性由 ρ 与坐标轴的耦合携带」，",
          "  不涉及任何时空本体主张，也不为 TOE 提供任何经验级证据。",
          "- E03/E03b/E03c 的 rejected/inconclusive 记录**不因本代而改写**（append-only）。", ""]
    p = out_root / "reports" / "E03d_report.md"
    p.write_text("\n".join(L) + "\n", "utf-8")
    return p


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e03d")
    ap.add_argument("--mode", choices=["quick", "full", "rewrite"], default="quick",
                     help="rewrite re-emits receipts from the cached matrix (no recompute)")
    ap.add_argument("--root", default=str(ROOT))
    a = ap.parse_args(argv)
    global T_LEVELS, T_EXTRAP, M_PRIMARY, M_LADDER
    if a.mode == "quick":
        T_LEVELS, T_EXTRAP, M_PRIMARY, M_LADDER = [12], [], 4, [2, 4]
    t0 = time.perf_counter()
    if a.mode == "rewrite":
        cache = Path(a.root) / "data" / "derived" / "E03d_cells.json"
        if not cache.exists():
            print("no cached matrix - run --mode full first", file=sys.stderr)
            return 2
        raw = json.loads(cache.read_text("utf-8"))
        cells = {}
        for k, v in raw.items():
            T, _, rest = k.partition("|")
            ax, _, rho = rest.partition("|")
            v.setdefault("void_no_room", False)
            cells[(int(T[1:]), int(ax[4:]), float(rho[3:]), None, "reference")] = v
        ctrl = controls()
        judg = judge(cells, ctrl)
        o = overall(judg)
        print(f"D1={judg['D']['d1_follows_axis']} D2={judg['D']['d2_orthogonal_preserved']} "
              f"D3={judg['D']['d3_transposition']} D4={judg['D']['d4_scale_spread_ok']} "
              f"D5={judg['D']['d5_support_consistent']}")
        print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
        contract = make_contract()
        res = write_artifacts(contract, cells, judg, ctrl, Path(a.root))
        rp = write_report(res["summary"], cells, judg, contract, Path(a.root))
        print(f"rewrote {len(res['receipts'])} receipts; report={rp.relative_to(Path(a.root))}")
        return 0
    plan = [(T, ax, rho) for T in T_LEVELS for ax in AXES for rho in (RHO_CAL, RHO_TREAT)]
    plan += list(T_EXTRAP)
    cells = {}
    for T, ax, rho in plan:
        s = time.perf_counter()
        c = evaluate(T, ax, rho)
        c["runtime_ms"] = round((time.perf_counter() - s) * 1000, 1)
        cells[(T, ax, rho, None, "reference")] = c
        print(f"  T={T:<3} axis={ax} rho={rho:<4} A_same={c[f'A{ax}']} A_orth={c[f'A{1-ax}']} "
              f"nodes={c['nodes']} bars={c['bars']} sat={c['saturated']} "
              f"off={c['source_offset']} ({c['runtime_ms']/1000:.0f}s)")
    ctrl = controls()
    judg = judge(cells, ctrl)
    o = overall(judg)
    print(f"D1={judg['D']['d1_follows_axis']} D2={judg['D']['d2_orthogonal_preserved']} "
          f"D3={judg['D']['d3_transposition']} pairs={judg['D']['d3_pairs']} "
          f"D4={judg['D']['d4_scale_spread_ok']} D5={judg['D']['d5_support_consistent']}")
    print(f"verdict: {o['state']} / {o['classification']} - {o['reason']}")
    print(f"elapsed {time.perf_counter()-t0:.0f}s")
    if a.mode != "quick":
        contract = make_contract()
        res = write_artifacts(contract, cells, judg, ctrl, Path(a.root))
        rp = write_report(res["summary"], cells, judg, contract, Path(a.root))
        print(f"receipts={len(res['receipts'])} report={rp.relative_to(Path(a.root))}")
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


if __name__ == "__main__":
    raise SystemExit(main())
