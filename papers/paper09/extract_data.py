"""Every number in paper09, recomputed from the committed ledgers. No hand-typed value.

Reads evidence/ledgers/{E30,E31,E32,E33,E35}_{summary,raw}.json and writes:
  data/facts.json      - the numbers the prose quotes (filled into {placeholders})
  data/fig_e30.json    - p -> false-alarm share (bar)
  data/fig_e33.json    - k -> observed share (bar)
  data/fig_three.json  - {independent, swapped, flipped} at a 1% dose (bar)
  data/fig_pred.json   - [{k, p, obs, pred}] per graph (scatter)
  data/fig_rank.json   - [{tag, p, share}] (scatter)
  data/fig_invert.json - [{k, p, r, kh, err}] (scatter)
"""
from __future__ import annotations

import io
import json
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
LED = REPO / "evidence" / "ledgers"
DATA = HERE / "data"
DATA.mkdir(exist_ok=True)


def load(name):
    return json.loads((LED / name).read_text(encoding="utf-8"))


def head():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return "unknown"


def dump(name, obj):
    with io.open(DATA / name, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(obj, ensure_ascii=False, indent=1))
        f.write("\n")


e30, e31, e32 = load("E30_summary.json"), load("E31_summary.json"), load("E32_summary.json")
e33, e35 = load("E33_summary.json"), load("E35_summary.json")

# ---------------------------------------------------------------- E30: the saturation curve
curve30 = {("%g" % c["p"]): round(100 * c["false_alarm_share"], 2) for c in e30["specificity_curve"]}
ex30 = e30["claims"]["W1"]["per_level"]
exist30 = {k: round(100 * v["detected"] / v["of"], 1) for k, v in ex30.items()}


def _pct_label(s):
    v = float(s)
    return "0" if v == 0 else ("%g%%" % (100 * v))


dump("fig_e30.json", {_pct_label(k): curve30[k] for k in curve30})

# ---------------------------------------------------------------- E33: the dose ladder
cell33 = {(c["k"], c["d"]): c for c in e33["cells"]}
ladder33 = {"k=%d" % k: round(100 * cell33[(k, 0.0)]["share"], 2) for k in (0, 1, 2, 3)}
dump("fig_e33.json", ladder33)
union33 = {k: round(100 * (1 - (1 - cell33[(1, 0.0)]["share"]) ** k), 2) for k in (1, 2, 3)}

# ---------------------------------------------------------------- E32: the single-edge probes
probe32 = {}
_agg = {}
for x in e32["probes"]:
    key = (x["fam"], x["kind"])
    a = _agg.setdefault(key, [0, 0])
    a[0] += x["cycles"]
    a[1] += x["trials"]
probe32 = {"%s-%s" % k: {"cycles": v[0], "trials": v[1],
                         "share": round(100 * v[0] / v[1], 2)}
           for k, v in sorted(_agg.items())}

# ---------------------------------------------------------------- three noise kinds at 1%
sw = {("%g" % c["q"]): c["share"] for c in e31["curves"]["swap_false_alarm"]}
three = {
    "独立翻转 p=1%": curve30["0.01"],
    "按行错位 q=1%": round(100 * sw["0.01"], 2),
    "方向翻转 f=1%": round(100 * e32["claims"]["W1"]["share"], 2),
}
dump("fig_three.json", three)
add32 = e32["claims"]["W2"]["share"]

# ---------------------------------------------------------------- E35: prediction, rank, inversion
pred_rows, rank_rows, inv_rows = [], [], []
for cells in e35["cells"]:
    for g in cells["per_graph"]:
        gg = next(x for x in e35["graphs"] if x["tag"] == g["tag"])
        N, c = gg["N"], gg["c"]
        k = cells["k"]
        pk = 1.0 if k > N - c else 1.0 - math.comb(N - c, k) / math.comb(N, k)
        pred_rows.append({"k": k, "p": round(100 * gg["p"], 2),
                          "obs": round(100 * g["share"], 2),
                          "pred": round(100 * pk, 2),
                          "pooled_pred": round(100 * cells["pred_exact"], 2)})
        if cells["k"] == 1:
            rank_rows.append({"tag": g["tag"], "p": round(100 * gg["p"], 2),
                              "share": round(100 * g["share"], 2)})
        if cells["k"] >= 2 and g["kh"] is not None:
            N, c = gg["N"], gg["c"]
            pk = 1.0 if cells["k"] > N - c else 1.0 - math.comb(N - c, cells["k"]) / math.comb(N, cells["k"])
            inv_rows.append({"k": cells["k"], "p": round(100 * gg["p"], 2),
                             "r": round(100 * g["r_clipped"], 2),
                             "kh": round(g["kh"], 2),
                             "err": round(abs(g["kh"] - cells["k"]), 2),
                             "used": bool(0.20 <= gg["p"] <= 0.80 and pk <= 0.85)})
dump("fig_pred.json", pred_rows)
dump("fig_rank.json", rank_rows)
dump("fig_invert.json", inv_rows)

w35 = e35["claims"]
w33 = e33["claims"]
w32 = e32["claims"]
w31 = e31["claims"]
w30 = e30["claims"]

facts = {
    "repo_head": head(),
    "prereg": {
        "e30": e30["prereg_sha256"][:12], "e31": e31["prereg_sha256"][:12],
        "e32": e32["prereg_sha256"][:12], "e33": e33["prereg_sha256"][:12],
        "e35": e35["prereg_sha256"][:12],
    },
    "states": {"E30": e30["state"], "E31": e31["state"], "E32": e32["state"],
               "E33": e33["state"], "E35": e35["state"]},
    "e30": {"curve": curve30, "exist": exist30,
            "p1": curve30["0.01"], "p2": curve30["0.02"], "p5": curve30["0.05"],
            "p10": curve30["0.1"], "p20": curve30["0.2"],
            "reps": e30["replicas"], "graphs": e30["n_graphs"], "rows": e30["n_rows"]},
    "e31": {"swap": {k: round(100 * v, 2) for k, v in sw.items()},
            "drop_clean": sum(c["false_alarms"] for c in e31["curves"]["drop_false_alarm"]),
            "drop_reps": sum(c["reps"] for c in e31["curves"]["drop_false_alarm"]),
            "swap_q1": round(100 * sw["0.01"], 2), "swap_q20": round(100 * sw["0.2"], 2),
            "lens": w31["W3"]},
    "e32": {"flip": round(100 * w32["W1"]["share"], 2), "add": round(100 * add32, 2),
            "curve": {("%g" % c["f"]): round(100 * c["share"], 2) for c in e32["curves"]["false_alarm"]},
            "probe": probe32,
            "ring_flip": probe32["A-flip"]["share"], "ring_flip_n": probe32["A-flip"]["cycles"],
            "ring_flip_of": probe32["A-flip"]["trials"],
            "ringB_flip": probe32["B-flip"]["share"], "ringB_flip_n": probe32["B-flip"]["cycles"],
            "ringB_flip_of": probe32["B-flip"]["trials"]},
    "e33": {"ladder": ladder33, "union": union33,
            "u1": round(100 * (1 - (1 - cell33[(1, 0.0)]["share"])), 2),
            "u2": union33[2], "u3": union33[3],
            "k1": ladder33["k=1"], "k2": ladder33["k=2"], "k3": ladder33["k=3"],
            "drop_pp": w33["W2"]["drop_pp"], "k1_d0": round(100 * w33["W2"]["share_d0"], 2),
            "k1_d5": round(100 * w33["W2"]["share_d05"], 2),
            "e30_p1": round(100 * w33["W4"]["e30_p1"], 2)},
    "e35": {"mean_p": round(100 * e35["closure_mean_p"], 2),
            "p_lo": round(100 * min(g["p"] for g in e35["graphs"]), 1),
            "p_hi": round(100 * max(g["p"] for g in e35["graphs"]), 1),
            "n_lo": min(g["N"] for g in e35["graphs"]), "n_hi": max(g["N"] for g in e35["graphs"]),
            "k1_obs": w35["W1"]["pooled_obs"], "k1_pred": w35["W1"]["pooled_pred"],
            "gap1": w35["W1"]["gap"], "in_band": w35["W1"]["in_band"],
            "ladder": w35["W2"]["ladder"],
            "obs1": round(100 * w35["W2"]["ladder"][0]["obs"], 2),
            "obs2": round(100 * w35["W2"]["ladder"][1]["obs"], 2),
            "obs3": round(100 * w35["W2"]["ladder"][2]["obs"], 2),
            "pred1": round(100 * w35["W2"]["ladder"][0]["pred"], 2),
            "pred2": round(100 * w35["W2"]["ladder"][1]["pred"], 2),
            "pred3": round(100 * w35["W2"]["ladder"][2]["pred"], 2),
            "gap2": round(100 * w35["W2"]["ladder"][1]["gap"], 2),
            "gap3": round(100 * w35["W2"]["ladder"][2]["gap"], 2),
            "rank_lo": min(r["share"] for r in rank_rows),
            "rank_hi": max(r["share"] for r in rank_rows),
            "err_exact": w35["W3"]["err_exact"], "err_union": w35["W3"]["err_union"],
            "adv": round(100 * w35["W3"]["advantage"], 2),
            "w4_mean": w35["W4"]["mean_err"], "w4_max": w35["W4"]["max_err"],
            "w4_used": w35["W4"]["cells_used"], "w4_skip": w35["W4"]["cells_skipped"],
            "worst": w35["W4"]["worst"][0],
            "worst_tag": w35["W4"]["worst"][0]["tag"],
            "worst_kh": w35["W4"]["worst"][0]["kh"],
            "worst_p": round(100 * next(g["p"] for g in e35["graphs"]
                                        if g["tag"] == w35["W4"]["worst"][0]["tag"]), 1),
            "worst_r": round(100 * next(x["r_clipped"] for c in e35["cells"]
                                        for x in c["per_graph"]
                                        if c["k"] == w35["W4"]["worst"][0]["k"]
                                        and x["tag"] == w35["W4"]["worst"][0]["tag"]), 1),
            "rho": w35["W5"]["rho"], "pure": e35["pure_noise_cycles_total"],
            "calls": e35["controls"]["C7_cost"]["decide_calls"],
            "seconds": e35["controls"]["C7_cost"]["seconds"],
            "graphs": len(e35["graphs"])},
    "verdicts": {
        "E30": {k: v["pass"] for k, v in w30.items()},
        "E31": {k: v["pass"] for k, v in w31.items()},
        "E32": {k: v["pass"] for k, v in w32.items()},
        "E33": {k: v["pass"] for k, v in w33.items()},
        "E35": {k: v["pass"] for k, v in w35.items()},
    },
}
dump("facts.json", facts)
print("facts written |", facts["states"], "| head", facts["repo_head"])
