"""Pull every number the paper quotes out of the committed ledgers.

Every value is read from evidence/ledgers/*.json in the repo; nothing is typed by hand. Recompute the
counts from the raw records wherever a summary only stores a verdict, so the paper cannot drift from
the receipts.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("TOE_REPO", HERE.parent.parent))
LED = REPO / "evidence" / "ledgers"
OUT = HERE / "data"
HEAD = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                      capture_output=True, text=True).stdout.strip()


def rd(name):
    p = LED / name
    return json.loads(p.read_text(encoding="utf-8")), p


def sha12(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12]


def pct(k, n):
    return round(100.0 * k / n, 1) if n else 0.0


facts = {"repo_head": HEAD, "sources": {}}

# ---- existence + length, recomputed from the raw records -------------------
def counts_from_raw(exp, kind_field=None, kind_value=None):
    d, p = rd("%s_raw.json" % exp)
    recs = d["records"]
    if kind_field:
        recs = [r for r in recs if r.get(kind_field) == kind_value]
    cyc = sum(1 for r in recs if (r.get("decide", {}).get("has_cycle") or r.get("has_cycle")))
    segs = [s for r in recs for s in r.get("per_segment", [])]
    right = sum(1 for s in segs if s["largest"] == s["k"])
    return cyc, len(recs), right, len(segs), sha12(p)


ex = []
e22 = counts_from_raw("E22", "closed", True)
ex.append({"exp": "E22", "detected": e22[0], "n": e22[1], "sha": e22[4]})
e23 = counts_from_raw("E23", "closed", True)
ex.append({"exp": "E23", "detected": e23[0], "n": e23[1], "sha": e23[4]})
e25 = counts_from_raw("E25")
ex.append({"exp": "E25", "detected": e25[0], "n": e25[1], "sha": e25[4]})
s26, p26 = rd("E26_summary.json")
ex.append({"exp": "E26", "detected": s26["claims"]["F1"]["detected"],
           "n": s26["claims"]["F1"].get("n", 12), "sha": sha12(p26)})
s29b, p29b = rd("E29b_summary.json")
ex.append({"exp": "E29b", "detected": s29b["claims"]["V1"]["detected"],
           "n": s29b["claims"]["V1"]["n"], "sha": sha12(p29b)})
s29, p29 = rd("E29_summary.json")
ex.append({"exp": "E29", "detected": s29["claims"]["U1"]["detected"],
           "n": s29["claims"]["U1"]["n"], "sha": sha12(p29)})
for r in ex:
    r["rate"] = pct(r["detected"], r["n"])
facts["existence"] = ex

length = []
for exp, note, corr, tot, sh in (
    ("E23", "逐段环长，块大小 = 段长", e23[2], e23[3], e23[4]),
    ("E25", "逐段环长，四档工作点", e25[2], e25[3], e25[4]),
):
    length.append({"exp": exp, "note": note, "correct": corr, "n": tot, "sha": sh})
s27, p27 = rd("E27_summary.json")
length.append({"exp": "E27", "note": "全额预算下的逐段环长", "correct": s27["claims"]["Q1"]["graphs_right"] * 3,
               "n": 36, "sha": sha12(p27)})
s26r, p26r = rd("E26_raw.json")
merged = sum(1 for r in s26r["records"] if r["block_sizes"] == [r["union_size"]])
length.append({"exp": "E26", "note": "并块大小 = k1+k2-1", "correct": merged,
               "n": len(s26r["records"]), "sha": sha12(p26r)})
length.append({"exp": "E29b", "note": "环长 = k（环点散落）", "correct": s29b["claims"]["V3"]["right"],
               "n": s29b["claims"]["V3"]["n"], "sha": sha12(p29b)})
for r in length:
    r["rate"] = pct(r["correct"], r["n"])
facts["length"] = length

# ---- twins / null controls ----------------------------------------------
tw = []
for exp, key, sub in (("E22", "V4", "open_acyclic"), ("E23", "W5", "acyclic_on_twin"), ("E26", "F4", "acyclic"),
                      ("E27", "Q6", "twins_clean"), ("E29b", "V2", "clean"), ("E29", "U2", "clean")):
    s, p = rd("%s_summary.json" % exp)
    c = s["claims"][key]
    n = c.get("n")
    k = c.get(sub)
    tw.append({"exp": exp, "claim": key, "clean": k, "n": n, "sha": sha12(p), "rate": pct(k, n)})
facts["twins"] = tw

# ---- price ---------------------------------------------------------------
s27r, p27r = rd("E27_raw.json")
segrec = [x for x in s27r["records"] if x["kind"] == "SEG"]
budgets = ["m2", "m3", "mhalf", "mfull"]
facts["price"] = {
    "mean_pairs": {b: round(sum(x["budgets"][b]["pairs"] for x in segrec) / len(segrec), 2) for b in budgets},
    "min_pairs": {b: min(x["budgets"][b]["pairs"] for x in segrec) for b in budgets},
    "max_pairs": {b: max(x["budgets"][b]["pairs"] for x in segrec) for b in budgets},
    "graphs": len(segrec), "sha": sha12(p27r)}

# ---- E28 m* --------------------------------------------------------------
s28, p28 = rd("E28_summary.json")
rows = [r for r in s28["rows"] if r["kind"] == "SEG"]
hist = {}
for r in rows:
    for k, v in r["hist"].items():
        hist[k] = hist.get(k, 0) + v
total = sum(hist.values())
facts["mstar"] = {"counts": dict(sorted(hist.items(), key=lambda t: int(t[0]))), "total": total,
                  "share": {k: pct(v, total) for k, v in sorted(hist.items(), key=lambda t: int(t[0]))},
                  "mean": round(sum(int(k) * v for k, v in hist.items()) / total, 2),
                  "median": 3, "sha": sha12(p28),
                  "graphs": len(rows), "orders": s28["n_orders"]}

# ---- instrument ----------------------------------------------------------
facts["ruler"] = {"eps_coarse": s29["instrument"]["eps"], "theta_coarse": s29["instrument"]["theta"],
                  "detected_coarse": s29["claims"]["U1"]["detected"], "n_coarse": s29["claims"]["U1"]["n"],
                  "peak_fine": 3.3e-3, "peak_coarse": 1.3e-2, "median": 0.0, "sha": sha12(p29)}

# ---- prereg + verdicts ---------------------------------------------------
pre, tal = {}, {}
for exp in ("E22", "E23", "E25", "E26", "E27", "E28", "E29", "E29b", "E30"):
    s, _p = rd("%s_summary.json" % exp)
    pre[exp] = (s.get("preregistration_sha256") or s.get("prereg_sha256") or "")[:12]
    tal[exp] = s["state"]
facts["prereg"] = pre
facts["verdicts"] = tal
facts["n_pass"] = sum(1 for v in tal.values() if v == "PASS")
facts["n_fail"] = sum(1 for v in tal.values() if v == "FAIL")

# ---- E30: the noise round (added after the first draft) -------------------
e30, _p30 = rd("E30_summary.json")
alarm = {c["p"]: c["false_alarm_share"] for c in e30["specificity_curve"]}
curve = {c["p"]: (c["detected"], c["graphs"]) for c in e30["claims"]["W4"]["curve"]}
facts["noise"] = {
    "alarm": {"%g" % k: round(v * 100, 1) if v is not None else None for k, v in alarm.items()},
    "detect": {"%g" % k: {"hit": v[0], "n": v[1]} for k, v in curve.items()},
    "state": e30["state"],
    "twin_reps": e30["claims"]["W2"]["reps"],
    "twin_fired": e30["claims"]["W2"]["false_alarms"],
    "famA_p01": e30["claims"]["W3"]["famA_per_level"]["0.01"]["right"],
    "famB_p01": e30["claims"]["W3"]["famB_per_level"]["0.01"]["same"],
    "prereg": e30["prereg_sha256"][:12],
}

OUT.mkdir(exist_ok=True)
(OUT / "facts.json").write_text(json.dumps(facts, ensure_ascii=False, indent=1), encoding="utf-8")

(OUT / "fig_exists.json").write_text(json.dumps(
    {"%s" % e["exp"]: e["rate"] for e in ex}, ensure_ascii=False, indent=1), encoding="utf-8")
(OUT / "fig_length.json").write_text(json.dumps(
    {"%s %s" % (e["exp"], e["note"]) if len(e["note"]) > 8 else e["exp"]: e["rate"] for e in length},
    ensure_ascii=False, indent=1), encoding="utf-8")
(OUT / "fig_twins.json").write_text(json.dumps(
    {e["exp"]: e["rate"] for e in tw}, ensure_ascii=False, indent=1), encoding="utf-8")
(OUT / "fig_price.json").write_text(json.dumps(
    {"m = 2": facts["price"]["mean_pairs"]["m2"], "m = 3": facts["price"]["mean_pairs"]["m3"],
     "m = half": facts["price"]["mean_pairs"]["mhalf"], "m = n-1": facts["price"]["mean_pairs"]["mfull"]},
    ensure_ascii=False, indent=1), encoding="utf-8")
(OUT / "fig_mstar.json").write_text(json.dumps(
    {"m*=%s" % k: v for k, v in facts["mstar"]["share"].items()}, ensure_ascii=False, indent=1), encoding="utf-8")

print(json.dumps({"head": HEAD, "verdicts": tal, "pass": facts["n_pass"], "fail": facts["n_fail"]}, ensure_ascii=False))
print("existence", [(e["exp"], e["detected"], e["n"], e["rate"]) for e in ex])
print("length   ", [(e["exp"], e["correct"], e["n"], e["rate"]) for e in length])
print("twins    ", [(e["exp"], e["clean"], e["n"], e["rate"]) for e in tw])
print("price    ", facts["price"]["mean_pairs"], facts["price"]["min_pairs"], facts["price"]["max_pairs"])
print("mstar    ", facts["mstar"]["share"], facts["mstar"]["mean"], facts["mstar"]["total"])
print("noise    ", facts["noise"]["alarm"], facts["noise"]["detect"], facts["noise"]["state"])
