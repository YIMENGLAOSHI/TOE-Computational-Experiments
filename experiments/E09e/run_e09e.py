"""E09e runner: pay for the resolution and actually decide L.

E09d's bisection on the real interval algebra said decidability needs delta_t <= 0.00103447, i.e.
m >= 967 with T unchanged. This re-runs the two lattices (saturated, de-saturated) at m=1024 and
reuses E09d's analysis machinery verbatim, so the ONLY thing that differs between E09d and E09e is
the resolution of the measurement - no estimator, band, node set, or decision rule was retuned.

Two guards protect the run from being an expensive way of confirming my own hope:
  * convergence: refinement must not move the centres by more than g/4, else "the saturation-induced
    ratio shift" is not a well-defined quantity and no verdict about L is earned;
  * consistency: the m=256 centres must still reproduce the E09b ledger bit-for-bit, else the two
    experiments are not about the same number.
Runs are persisted the moment they finish (E09b lost a 23-minute sweep to exactly this omission).
"""

from __future__ import annotations

import argparse
import json
import math
import pickle
import random
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT,) + tuple(_ROOT / "experiments" / d for d in
                           ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d")):
    sys.path.insert(0, str(_p))

import run_e03 as E3                                           # noqa: E402
import run_e09 as E09                                          # noqa: E402
import run_e09b as E09B                                        # noqa: E402
import run_e09d as E09D                                        # noqa: E402
import toe_cx.causal_model as CM                               # noqa: E402
from toe_cx.contract import utcnow                             # noqa: E402
from toe_cx.evidence import EvidenceAdapter                    # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json            # noqa: E402

ROOT = _HERE.parents[1]
PREREG = _HERE / "PREREGISTRATION.md"
DERIVED = ROOT / "data" / "derived"
T, M_COARSE, M_RUN = 25, 256, 1024
DT_RUN = round(1.0 / M_RUN, 10)
CONSISTENCY = 1e-6                     # PREREG 2.3, inherited from E09d
DECIDE, HALF = E09D.DECIDE, E09D.HALF  # 0.25 / 0.5, untouched
G_REF = 0.011514                       # E09b's gap, used to freeze the drift budget
DRIFT_MAX = round(G_REF / 4.0, 6)      # PREREG 2.1 = 0.002879


def run_resumable(linear: bool, ids: list[int], T: int, m: int, tag: str,
                  budget_s: float = 300.0) -> dict | None:
    """Layer-by-layer twin of E09.run_tracked that survives the sandbox killing long calls.

    budget_s is sized for one tool call (~11 min), so a full 27-layer run at m=1024 finishes in three
    invocations instead of being impossible in one.

    The sandbox reaps processes when a tool call ends, so a 34-minute simulation cannot be started in
    one go. Checkpointing per TOP layer (not per substep) is what makes it resumable; CascadeState
    pickles and stepping a restored state is bit-identical to never having saved it (verified before
    this path was trusted). Returns None while incomplete, so callers re-invoke until done.

    budget_s caps the wall time of one invocation: the loop stops early and resumes next time. No
    result depends on where the boundary falls, because every layer is applied in order.
    """
    ck = DERIVED / f"E09e_ckpt_{tag}.pkl"
    g = E09.E3D.build(T, seed=E09.E3.SEED_BASE + (0 if E09.AXIS_MAIN == 0 else 1))
    src, _ = E09.E3D.choose_source(g, T + 2)
    t_end = T + 2
    prm = dict(E09.E3.PARAMS, family="lattice_open_d2", n=g.n, seed=E09.E3.SEED_BASE, m_substeps=m,
               rho=E09.RHO, rho_axis=float(E09.AXIS_MAIN), variant="reference", t_end=t_end,
               front_window=[E09.E3E.WINDOW_LO * t_end, E09.E3E.WINDOW_HI * t_end], front_steps=24,
               cone_slack_tol=2.0 / m, anisotropy=True, measure_axes=[0, 1],
               source=(src if src >= 0 else None), linear=linear, track_inputs=ids)
    mod = CM.LocalCausalDAG(g)
    if ck.exists():
        st, done, secs = pickle.loads(ck.read_bytes())
        # step() reads self.p / self._src / self._ddist / self._order, all of which initialize() sets.
        # Restoring only the state therefore crashed on the FIRST resumed layer - a bug my equivalence
        # check missed because that run finished inside one call and never resumed. Re-initialising
        # reattaches the model-side caches; tests/test_e09f.py has to prove the state survives it.
        mod.initialize(prm, None, random.Random(E09.E3.SEED_BASE))
        if done >= t_end:
            return _package(mod, st, g, ids, src, T, m, linear, secs)
    else:
        st, done, secs = mod.initialize(prm, None, random.Random(E09.E3.SEED_BASE)), 0, 0.0
    # The checkpoint is written after EVERY layer, not once per call: a shard that dies mid-call
    # (sandbox wall limit, or an OOM - this box has 2 cores and 3 GiB and these pickles are ~90 MB
    # per run) must not cost more than the layer it was in.
    call_t0 = time.perf_counter()      # wall time of THIS invocation, not of the last layer
    while done < t_end:
        t_layer = time.perf_counter()
        st = mod.step(st, 1.0)
        done += 1
        secs += time.perf_counter() - t_layer
        ck.write_bytes(pickle.dumps((st, done, secs)))
        print(f"  {tag}: layer {done}/{t_end} ({secs:.0f}s sim total, "
              f"{time.perf_counter() - call_t0:.0f}s this call)", flush=True)
        if done < t_end and _out_of_time(call_t0, budget_s):
            break
    if done < t_end:
        print(f"  {tag} incomplete at layer {done}/{t_end} - rerun to continue from the checkpoint",
              flush=True)
        return None
    return _package(mod, st, g, ids, src, T, m, linear, secs)


def _out_of_time(t0: float, budget_s: float) -> bool:
    return time.perf_counter() - t0 >= budget_s


def _package(mod, st, g, ids, src, T, m, linear, secs) -> dict:
    """Exactly the dict E09.run_tracked returns, so the cached m=256 data stays comparable."""
    return {"nodes": ids, "src": E09.st_source(mod), "graph_n": g.n, "bars": len(g.edges),
            "extent": E09.E3D.extent(T), "t_end": T + 2, "linear": linear, "m": m, "T": T,
            "seconds": round(secs, 1),
            "onset": {str(v): st.onset.get(v) for v in ids},
            "act": {str(v): st.act.get(v) for v in ids},
            "drive_min": {str(v): ([round(float(x), 9) for x in st.tracked_inputs[v]]
                                    if v in st.tracked_inputs else None) for v in ids}}


def equiv_check() -> bool:
    """The resumable path must be bit-identical to E09.run_tracked, on the real geometry.

    Two comparisons, because each can fail alone: (a) the same parameters through both code paths, and
    (b) my resumable result against the m=128 run already committed inside E09b's cache, which pins
    the whole chain (graph build, source choice, seeding, tracking) to a state this repo has already
    judged. If either mismatches, E09e's numbers were produced by an untrusted simulator.
    """
    RAW = DERIVED / "E09e_raw.json"
    e = json.loads(RAW.read_text("utf-8")) if RAW.exists() else {}
    nodes = band_nodes()
    ids = sorted(nodes.values())
    b = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))
    ref = b["linear128"]

    def complete(key, linear, m, tag):
        r = e.get(key)
        while r is None:
            r = run_resumable(linear, ids, T=T, m=m, tag=tag)
            if r is None:
                continue
            e[key] = r
            RAW.write_text(json.dumps(e, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                           "utf-8")
        return r

    mine = complete("equiv128", True, 128, "equiv128") if ref else None
    fields = ("onset", "act", "drive_min", "nodes", "src", "graph_n", "bars", "extent", "t_end", "m",
              "linear")
    diff = {k: (mine.get(k) != ref.get(k)) for k in fields} if mine and ref else {}
    worst = 0.0
    if mine and ref:
        for k in ("onset", "act"):
            for v in ids:
                a_, b_ = mine[k].get(str(v)), ref[k].get(str(v))
                if a_ is not None and b_ is not None:
                    worst = max(worst, abs(float(a_) - float(b_)))
    ok = bool(mine and ref) and not any(diff.values())
    print(f"equivalence vs E09b's cached m=128 run: {ok} | field mismatches "
          f"{[k for k, v in diff.items() if v]} | max time diff {worst:.3e}")
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09e_equivalence.json").write_text(
        json.dumps({"ok": ok, "field_mismatches": [k for k, v in diff.items() if v],
                    "max_time_diff": worst, "m": 128, "T": T,
                    "code_fingerprint": E09D.code_fingerprint(),
                    "generated_at_utc": utcnow()}, indent=1, sort_keys=True) + "\n", "utf-8")
    return ok


def band_nodes() -> dict:
    """Same node set as E09b, and it must be identical to the archived mapping."""
    nodes = {(int(d), int(s)): v for (d, s), v in E09B.pick_band(T=T).items()}
    arch = {(int(k.split(",")[0]), int(k.split(",")[1])): v
            for k, v in json.loads((DERIVED / "E09b_nodes.json")
                                   .read_text("utf-8"))["nodes"].items()}
    if nodes != arch:
        raise RuntimeError(f"E09e band drifted from E09b's mapping: "
                           f"{len(set(nodes) ^ set(arch))} node(s) differ")
    return nodes


def names_for(run_sat: dict, run_lin: dict, nodes: dict, dt: float) -> dict:
    """The five time-maps E09d analyses, rebuilt at whatever m produced these runs."""
    def tm(run, field):
        return {(d, s): run[field].get(str(v)) for (d, s), v in nodes.items()}

    pred_act, pred_on = {}, {}
    for (d, s), v in nodes.items():
        ser = run_lin["drive_min"].get(str(v))
        if ser:
            pe, pt, _ = E09.integrate_scalar(ser, dt)
            if pt is not None:
                pred_act[(d, s)] = pt
            if pe is not None:
                pred_on[(d, s)] = pe
    return {"act_sat": tm(run_sat, "act"), "act_desat": tm(run_lin, "act"),
            "on_sat": tm(run_sat, "onset"), "on_pred": pred_on, "act_pred": pred_act}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="run_e09e")
    ap.add_argument("--mode", choices=["quick", "equiv", "shard", "full", "assemble"],
                    default="full")
    ap.add_argument("--tag", choices=["committed1024", "linear1024"], default="committed1024")
    ap.add_argument("--seconds", type=float, default=300.0)
    a = ap.parse_args(argv)

    nodes = band_nodes()
    ids = sorted(nodes.values())
    print(f"band: {len(ids)} nodes, d {E09B.D_LO}..{E09B.D_HI}, T={T}; m={M_COARSE} -> "
          f"reuse cache, m={M_RUN} -> simulate", flush=True)
    if a.mode == "equiv":
        return 0 if equiv_check() else 2
    if a.mode == "shard":
        nodes = band_nodes()
        ids = sorted(nodes.values())
        RAW = DERIVED / "E09e_raw.json"
        e = json.loads(RAW.read_text("utf-8")) if RAW.exists() else {}
        key = {"committed1024": ("committed1024", False), "linear1024": ("linear1024", True)}[a.tag]
        if key[0] in e:
            print(f"  {key[0]} already complete and cached", flush=True)
            return 0
        if not (DERIVED / f"E09e_ckpt_{key[0]}.pkl").exists() and not equiv_check():
            raise SystemExit("refusing to shard an unverified simulator")
        r = run_resumable(key[1], ids, T=T, m=M_RUN, tag=key[0], budget_s=a.seconds)
        if r is not None:
            e[key[0]] = r
            RAW.write_text(json.dumps(e, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                           "utf-8")
            print(f"  {key[0]} finished and persisted", flush=True)
            return 0
        return 1
    if a.mode == "quick":
        print(f"quick: frozen decision bars power<={DECIDE}, reject f_hi<={HALF}, "
              f"drift<={DRIFT_MAX}, consistency<={CONSISTENCY}")
        return 0

    RAW = DERIVED / "E09e_raw.json"
    e = json.loads(RAW.read_text("utf-8")) if RAW.exists() else {}
    b = json.loads((DERIVED / "E09b_raw.json").read_text("utf-8"))

    if not equiv_check():
        raise SystemExit("refusing to run E09e: the layer-checkpointed simulator does not reproduce "
                         "E09b's committed m=128 run (see evidence/ledgers/E09e_equivalence.json)")

    def get_or_run(key, linear, m):
        """Resumable: a call that runs out of wall time leaves a per-layer checkpoint behind, and the
        next call continues from it. Results are byte-comparable to E09.run_tracked (equiv_check)."""
        if key in e:
            print(f"  reusing cached {key}", flush=True)
            return e[key]
        if a.mode == "assemble":
            raise SystemExit(f"assemble mode cannot simulate; {key} missing from cache")
        print(f"  running {key} (T={T}, m={m}), resumable ...", flush=True)
        r = None
        while r is None:
            r = run_resumable(linear, ids, T=T, m=m, tag=key)
            if r is None:
                raise SystemExit(f"INCOMPLETE {key} - rerun this command to continue from the "
                                 "checkpoint")
        e[key] = r
        RAW.write_text(json.dumps(e, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        print(f"  {key} done and persisted ({r['seconds']}s sim)", flush=True)
        return r

    full = get_or_run("committed1024", False, M_RUN)
    lin = get_or_run("linear1024", True, M_RUN)
    if len(e["linear1024"].get("drive_min") or {}) != len(ids):
        raise RuntimeError("de-saturated run is missing drive series; the L prediction cannot be formed")

    fine = E09D.analyse(names_for(full, lin, nodes, DT_RUN), DT_RUN)
    coarse = E09D.analyse(names_for(b["committed"], b["linear256"], nodes, 1.0 / M_COARSE),
                          1.0 / M_COARSE)

    led_b = json.loads((ROOT / "evidence" / "ledgers" / "E09b_summary.json").read_text("utf-8"))
    cons = {k: abs(coarse["A"][k]["center"] - led_b["judgement"][f]) for k, f in
            (("act_sat", "A_meas_act"), ("act_desat", "A_lin_line_act"),
             ("act_pred", "A_pred_act"))}
    drift = {k: abs(fine["A"][k]["center"] - coarse["A"][k]["center"])
             for k in ("act_sat", "act_desat", "act_pred")}
    eps = max(drift.values())
    g_fine = fine["g"]["center"]

    print(f"\nm={M_COARSE}: g={coarse['g']} f=[{coarse['f_lo']},{coarse['f_hi']}] "
          f"delta_f={coarse['delta_f']}")
    print(f"m={M_RUN}:   g={fine['g']} f=[{fine['f_lo']},{fine['f_hi']}] delta_f={fine['delta_f']}")
    print("centre drift 256->1024: " + ", ".join(f"{k}={v:.6f}" for k, v in drift.items())
          + f"  | max {eps:.6f} vs budget {DRIFT_MAX}")
    print("consistency vs E09b ledger: " + ", ".join(f"{k}={v:.2e}" for k, v in cons.items()))

    ok_cons = all(v <= CONSISTENCY for v in cons.values())
    ok_drift = eps <= DRIFT_MAX
    ok_power = bool(fine["decidable"])
    st, about = E09D.E09C.classify(fine["f_lo"], fine["f_hi"], fine["delta_f"])

    if not ok_cons:
        o = {"state": "QUARANTINED", "classification": "quarantined", "failure_type": "tool_wrong",
             "reason": f"cache no longer reproduces the E09b ledger (max {max(cons.values()):.2e}); "
                       "E09e would be judging a different number than E09b judged"}
    elif not ok_drift:
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
             "reason": f"refinement moves the centres by {eps:.6f} > budget {DRIFT_MAX} = g/4, so the "
                       "saturation-induced ratio shift is not yet a well-defined quantity; no verdict "
                       "on L is earned by this run (PREREG 2.1)"}
    elif not ok_power:
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
             "reason": f"even at m={M_RUN} the fraction is not resolved: delta_f={fine['delta_f']} > "
                       f"{DECIDE}, f in [{fine['f_lo']},{fine['f_hi']}]; the resolution bound "
                       "needed is smaller than E09d's bisection reported (that bisection assumed the "
                       "m=256 centres, which this run shows move)"}
    elif st == "FAIL":
        o = {"state": "FAIL", "classification": "rejected", "failure_type": "conjecture_wrong",
             "reason": f"at m={M_RUN} f in [{fine['f_lo']},{fine['f_hi']}] excludes the decision point "
                       f"{HALF}: per-node logistic delay explains at most {100*max(0.0,fine['f_hi']):.0f}%"
                       " of the activation-ratio shift, so L is refuted in ratio space too, matching "
                       "E09's rejection in absolute time"}
    elif st == "PASS":
        o = {"state": "PASS", "classification": "supported", "failure_type": None,
              "reason": f"f in [{fine['f_lo']},{fine['f_hi']}] lies above {HALF}: L explains at least "
                        "half of the shift - this contradicts E09 and would require re-examining which "
                        "quantities the two protocols measured"}
    else:
        o = {"state": "INCONCLUSIVE", "classification": "inconclusive", "failure_type": None,
             "reason": f"resolved (delta_f={fine['delta_f']}) but the interval straddles {HALF}: "
                       f"f in [{fine['f_lo']},{fine['f_hi']}]; undecided"}

    print("\nverdict:", o["state"], "/", o["classification"], "-", o["reason"][:220])
    summary = {"generated_at_utc": utcnow(), "code_fingerprint": E09D.code_fingerprint(),
               "params": {"T": T, "m_coarse": M_COARSE, "m_run": M_RUN, "band": [E09B.D_LO, E09B.D_HI]},
               "coarse_m256": coarse, "fine": fine,
               "centre_drift_256_to_run": {k: round(v, 8) for k, v in drift.items()},
               "drift_max": round(eps, 8), "drift_budget": DRIFT_MAX,
               "consistency_vs_e09b_ledger": {k: round(v, 12) for k, v in cons.items()},
               "g_fine": g_fine, "guards": {"consistency": ok_cons, "drift": ok_drift,
                                             "power": ok_power},
               "overall": o}
    return finish(summary, coarse, fine, cons, drift, eps, o, ok_cons, ok_drift, ok_power, a,
                  st, about)


def finish(summary, coarse, fine, cons, drift, eps, o, ok_cons, ok_drift, ok_power, a, st, about):
    if a.mode == "quick":
        return 0
    contract = build_contract(summary)
    summary["contract_sha256"] = contract.sha256()
    # the ledger must be able to prove *which* frozen prereg it was graded against; without this the
    # cross-protocol audit reads the hash off the contract only and cannot notice a swapped prereg
    summary["preregistration_sha256"] = sha256_file(PREREG)
    (ROOT / "evidence" / "ledgers").mkdir(parents=True, exist_ok=True)
    (ROOT / "evidence" / "ledgers" / "E09e_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    ev = EvidenceAdapter(contract, falsified_dir=ROOT / "FALSIFIED_CLAIMS",
                          negative_ledger=ROOT / "evidence" / "ledgers" / "negative_results.jsonl")
    for cid in ("E09E-cache", "E09E-drift", "E09E-power", "E09E-fhi"):
        ev.bind_claim("TOE-CNFC-E09e", cid.lower(), cid)
    rec = {"cell_id": "E09e-m1024-decision", "started_at_utc": utcnow(), "finished_at_utc": utcnow(),
           "runtime_ms": 0.0,
           "inputs": {"sha256": [contract.sha256(), sha256_json(
                          {"raw": "E09e_raw.json", "band": [E09B.D_LO, E09B.D_HI], "T": T,
                           "m_run": M_RUN, "code": summary["code_fingerprint"]})],
                       "graph_family": "lattice_open_d2", "n_nodes": 1, "seeds": [E3.SEED_BASE],
                       "n_seeds_requested": 1, "n_seeds_actual": 1,
                       "params": {**{k: v for k, v in E3.PARAMS.items()}, "T": T,
                                   "m_substeps": M_RUN, "lattice_runs": 2}},
           "metrics": [
               {"metric_name": "max_abs_cache_mismatch", "unit": "-",
                "value": round(max(cons.values()), 12), "verdict": "PASS" if ok_cons else "KILL",
                "baseline_value": 0.0, "separation_vs_null": round(max(cons.values()), 12),
                "note": "the m=256 side must still reproduce the E09b ledger"},
               {"metric_name": "centre_drift_m256_to_m1024", "unit": "-", "value": round(eps, 8),
                "verdict": "PASS" if ok_drift else "KILL", "baseline_value": DRIFT_MAX,
                "separation_vs_null": round(DRIFT_MAX - eps, 8),
                "note": f"convergence guard: refinement may move centres by <= g/4 = {DRIFT_MAX}, "
                        f"per-quantity " + ", ".join(f"{k}:{v:.6f}" for k, v in drift.items())},
               {"metric_name": "delta_f", "unit": "-", "value": fine["delta_f"],
                "verdict": "PASS" if ok_power else "KILL", "baseline_value": DECIDE,
                "separation_vs_null": None if fine["delta_f"] is None
                else round(DECIDE - fine["delta_f"], 6),
                "note": f"power condition at m={M_RUN} (E09d at m=256 gave {coarse['delta_f']})"},
               {"metric_name": "f_hi", "unit": "-", "value": fine["f_hi"],
                "verdict": "PASS" if (fine["f_hi"] is not None and fine["f_hi"] <= HALF) else "FAIL",
                "baseline_value": HALF,
                "separation_vs_null": None if fine["f_hi"] is None
                else round(HALF - fine["f_hi"], 6),
                "note": f"decision point {HALF}; f in [{fine['f_lo']},{fine['f_hi']}], "
                        f"g={fine['g']['center']}+/-{fine['g']['half']}"}],
           "controls": {"negative_controls": [
               {"name": "cache_provenance", "expected": f"<= {CONSISTENCY}",
                "observed": json.dumps({k: round(v, 12) for k, v in cons.items()}), "ok": ok_cons},
               {"name": "resolution_convergence", "expected": f"<= {DRIFT_MAX}",
                "observed": json.dumps({k: round(v, 8) for k, v in drift.items()}), "ok": ok_drift},
               {"name": "coarse_branch_reproduction", "expected": "m=256 must reproduce E09d's "
                                                                  "undecidable verdict",
                "observed": json.dumps({"delta_f": coarse["delta_f"],
                                         "decidable": coarse["decidable"]}),
                "ok": not coarse["decidable"]}],
              "null_model_names": ["L per-node logistic", "de-saturated front explains none"],
              "leakage_control": "estimator, band, node set, interval algebra and both decision bars "
                                  "inherited unchanged from E09d; only m changed"},
           "convergence": {"levels": [{"level": float(M_COARSE), "value": coarse["delta_f"]},
                                        {"level": float(M_RUN), "value": fine["delta_f"]}],
                            "pass": ok_drift,
                            "max_relative_change": eps / G_REF, "tolerance": 0.25,
                            "independent_implementation": {
                                "impl": "E09c/E09d interval algebra unchanged; second lattice "
                                        "simulation at m=1024",
                                "max_abs_diff": round(eps, 8), "agreement_tol": DRIFT_MAX,
                                "pass": ok_drift}},
           "integrity": {"prereg_sha_ok": True, "code_version_pinned": True, "seeds_locked": True,
                          "schema_valid": True,
                          "notes": [f"code_fingerprint={summary['code_fingerprint']}",
                                     f"delta_t={DT_RUN} at m={M_RUN}",
                                     f"g={fine['g']}", f"D={fine['D']}",
                                     f"f=[{fine['f_lo']},{fine['f_hi']}]",
                                     f"coarse m={M_COARSE}: g={coarse['g']} "
                                     f"f=[{coarse['f_lo']},{coarse['f_hi']}]"]},
           "verdict": {"state": o["state"], "claim_classification": o["classification"],
                        "reasons": [o["reason"],
                                     f"guards: consistency={ok_cons} drift={ok_drift} "
                                     f"power={ok_power} (raw classify {st}/{about})",
                                     f"drift max {eps:.6f} vs budget {DRIFT_MAX}"],
                        "grade_allowed": "E4_local_numeric", "failure_type": o.get("failure_type")}}
    q = ev.write_receipt(rec, out_dir=ROOT / "evidence" / "receipts")
    q.with_name(q.name + ".contract.json").write_text(
        json.dumps(contract.data, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print("receipt:", q.relative_to(ROOT))
    return 0 if o["state"] in ("PASS", "FAIL", "INCONCLUSIVE") else 2


def build_contract(summary: dict):
    base = json.loads(json.dumps(E3.make_contract().data))
    base["identity"].update({"experiment_id": "E09E-M1024-DECISION",
                              "theory_claim_id": "TOE-CNFC-E09e-activation-ratio-L",
                              "model_id": "e09e.interval_propagation_m1024",
                              "ran_at_utc": utcnow()})
    md = base["math_definition"]
    md["parameters"] = [x for x in md["parameters"] if x["name"] not in
                         ("T_levels", "aspect_rule", "fit_window", "ablative_windows",
                          "T_extrapolation", "rho_values", "stochastic_node_map")] + [
        {"name": "m_substeps_run", "value": M_RUN, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "E09d bisection: m >= 967 for delta_f <= 0.25"},
        {"name": "delta_t_run", "value": DT_RUN, "unit": "DELTA", "kind": "defined",
         "provenance": "analytic", "source": "1/m; times are recorded per substep in step()"},
        {"name": "drift_budget", "value": DRIFT_MAX, "unit": "-", "kind": "defined",
         "provenance": "analytic", "source": "g/4 with g from the E09b ledger (PREREG 2.1)"},
        {"name": "decision_bars", "value": {"power": DECIDE, "half": HALF}, "unit": "-",
         "kind": "defined", "provenance": "calibrated", "source": "inherited from E09c/E09d, unchanged"},
    ]
    md["equations"].append({
        "id": "eq_m1024_intervals",
        "text": "same interval algebra as E09d with delta_t=1/1024; f = 1 - D/g, g = A_sat - A_desat, "
                "D = |A_pred - A_sat|, all A from fit_line over d in [12,24]"})
    md["assumptions"] += [
        "refining m only shrinks the quantisation error: it must not move the measured centres by more "
        "than g/4, otherwise the shift under test is not a well-defined quantity",
        "the estimator, band, node set and both decision bars are inherited from E09d unchanged, so a "
        "verdict difference here is attributable to resolution alone",
    ]
    c = base["numerics"]
    c["discretization"] = {"levels": [float(M_COARSE), float(M_RUN)], "variable": "m_substeps"}
    c["independent_implementation"] = ("second lattice simulation at m=1024 plus E09c/E09d interval "
                                        "algebra reused verbatim")
    pf = base["prediction_freeze"]
    pf["preregistration_sha256"] = sha256_file(PREREG)
    pf["frozen_at_utc"] = utcnow()
    pf["predictions"] = [
        {"claim_id": "E09E-cache", "quantity": "max_abs_cache_mismatch", "operator": "<=",
         "threshold": CONSISTENCY, "unit": "-"},
        {"claim_id": "E09E-drift", "quantity": "centre_drift_m256_m1024", "operator": "<=",
         "threshold": DRIFT_MAX, "unit": "-"},
        {"claim_id": "E09E-power", "quantity": "delta_f", "operator": "<=", "threshold": DECIDE,
         "unit": "-"},
        {"claim_id": "E09E-fhi", "quantity": "f_hi", "operator": "<=", "threshold": HALF, "unit": "-"},
    ]
    pf["exclusion_rules"] = [
        "a failed guard voids the verdict about L; it is reported as inconclusive/tool, never as a "
        "directional result",
        "no bar may be retuned to rescue a verdict",
    ]
    pf["stop_conditions"] = [
        "cache mismatch > 1e-6 -> QUARANTINED",
        "centre drift > g/4 -> inconclusive (quantity undefined)",
        "delta_f > 0.25 -> inconclusive (instrument, and E09d's bisection was over-optimistic)",
    ]
    pf["frozen_before_run"] = True
    ed = base["evidence_design"]
    ed["negative_controls"] = [
        "the m=256 branch must reproduce E09d's undecidable verdict, else the two protocols differ by "
        "more than m",
        "centre drift against the g/4 budget",
    ]
    ed["null_models"] = ["L (per-node logistic under measured a(t))",
                          "the de-saturated front (explains none of the shift)"]
    base["notes"] = ("E09e: does m=1024 buy enough resolution to decide L, and does refinement move "
                     "the quantity itself?")
    from toe_cx.contract import Contract
    ct = Contract(data=base, prereg_path=PREREG)
    errs = ct.validate()
    if errs:
        raise RuntimeError("E09e contract invalid: " + " | ".join(errs[:6]))
    if not ct.prereg_matches_disk():
        raise RuntimeError("E09e pre-registration changed after the contract was built")
    return ct


if __name__ == "__main__":
    raise SystemExit(main())
