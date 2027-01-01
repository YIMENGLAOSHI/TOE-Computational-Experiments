#!/usr/bin/env python3
"""Power-bar / decision-point coherence audit (report only; adjudicates nothing).

What it does
------------
1. Reads every committed contract and collects the thresholds each protocol froze, keyed by
   (quantity, comparison operator). If two protocols ever carry *different* thresholds for the same
   quantity, that is reported as a failure: after a run, moving a bar is the one action this
   repository has forbidden since E09b.
2. For every ledger that records a fraction interval (``f_lo`` / ``f_hi``), asks
   ``toe_cx.power_coherence.coherence`` whether the registered power bar could swallow a verdict the
   decision rule had already earned.
3. Re-reports the three historical criteria (E08-G1, E09b-B2, E09-S2a) under the same lens, without
   touching any old verdict.
4. Writes ``evidence/ledgers/power_coherence.json`` and ``reports/power_coherence.md``.

Design rules this file follows, because they were each paid for once already
-----------------------------------------------------------------------------
* Numbers come from committed artefacts (contracts, ledgers), never from this file or from prose.
* A missing input is a failure, not a silent skip: a guard that cannot read its data and exits 0 is
  the "gate that cannot fail" this repository keeps finding.
* ``--check`` compares byte-for-byte against the committed artefacts, so a bar moved in code without
  regenerating the report shows up in CI.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import power_coherence as PC                        # noqa: E402

CONTRACTS = ROOT / "evidence" / "receipts"
LEDGERS = ROOT / "evidence" / "ledgers"
OUT_JSON = LEDGERS / "power_coherence.json"
OUT_MD = ROOT / "reports" / "power_coherence.md"

# The three criterion shapes this repository actually uses. Kept as data so the audit can report a
# criterion it has never seen rather than quietly folding it into the wrong shape.
COHERENCE_QUANTITIES = ("f_lo", "f_hi")      # an interval about a point estimate
POWER_QUANTITY = "delta_f"                   # the width gate on that interval (HALF-width, see build())
DELTA_F_ROUNDING = 1e-6                      # ledgers round delta_f to 6 decimals


def _rd(p: Path):
    return json.loads(p.read_text("utf-8"))


def load_contracts() -> tuple[list[dict], dict, list[str]]:
    """Read every distinct contract once.

    Returns (bars, palette, prefixes):

    * ``bars`` - one entry per contract that carries a *decision rule*: its decision point, the power
      bar paired with it, and the claim ids those came from. The pairing rule is positional, not
      name-based: on ``delta_f`` (the half-width of the fraction interval) a power bar must sit
      strictly inside the decision point it guards (E09c: "0.25 is half of the 0.5 decision point"),
      so E09f's calibration band ``delta_f <= 0.7`` - which is wider than the decision point - is a
      prediction band, not a gate, and is paired out by that inequality rather than by parsing its id.
    * ``palette`` - every registered threshold, keyed by (quantity, operator), for the appendix table.
    * ``prefixes`` - the contract prefixes read, so a missing receipt corpus fails loudly.

    Receipts are duplicated per run (E09b alone commits two copies of one contract), so files are
    de-duplicated by the contract prefix that leads their filename rather than by path.
    """
    bars, palette, prefixes = [], {}, []
    # sort by POSIX relative path, not by Path object: on Windows str(Path) uses backslashes, which
    # reorders ties ("T12" vs "degree_preserving") and makes --check report stale for byte-identical
    # evidence. A report gate must not depend on the developer's path separator.
    for p in sorted(CONTRACTS.glob("*contract.json"), key=lambda q: q.relative_to(ROOT).as_posix()):
        prefix = p.name.split("_", 1)[0]
        if prefix in prefixes:
            continue
        prefixes.append(prefix)
        tag = p.name.split("_", 1)[1].replace(".contract.json", "") if "_" in p.name else p.name
        freeze = _rd(p).get("prediction_freeze") or {}
        preds = [c for c in (freeze.get("predictions") or ())
                 if isinstance(c.get("threshold"), (int, float))]
        for c in preds:
            palette.setdefault((str(c.get("quantity")), str(c.get("operator"))),
                               {}).setdefault(float(c["threshold"]), []).append(tag)

        upper = {(float(c["threshold"]), c.get("claim_id")) for c in preds
                 if c.get("quantity") == "f_hi" and c.get("operator") == "<="}
        lower = {(float(c["threshold"]), c.get("claim_id")) for c in preds
                 if c.get("quantity") == "f_lo" and c.get("operator") == ">="}
        upper_t = {t for t, _ in upper}
        lower_t = {t for t, _ in lower}
        if not upper_t and not lower_t:
            continue                                  # no decision rule in this contract
        if len(upper_t) > 1 or len(lower_t) > 1:
            bars.append({"tag": tag, "problem": "contract declares more than one decision point",
                         "upper": sorted(upper_t), "lower": sorted(lower_t)})
            continue
        if upper_t and lower_t and upper_t != lower_t:
            bars.append({"tag": tag, "problem": "the two halves of the decision rule disagree",
                         "upper": sorted(upper_t), "lower": sorted(lower_t)})
            continue
        decision = (upper_t or lower_t).pop()
        widths = {float(c["threshold"]) for c in preds
                  if c.get("quantity") == POWER_QUANTITY and c.get("operator") == "<="}
        inside = sorted(t for t in widths if 0.0 < t < decision)
        entry = {"tag": tag, "decision": decision, "decision_claims": sorted(
            {cid for _, cid in upper | lower if cid}),
            "width_thresholds": sorted(widths), "candidates": inside}
        if len(inside) != 1:
            entry["problem"] = ("no power bar narrower than the decision point"
                                if not inside else "more than one candidate power bar")
        else:
            entry["power_bar"] = inside[0]
            entry["power_claims"] = sorted({c.get("claim_id") for c in preds
                                            if c.get("quantity") == POWER_QUANTITY
                                            and c.get("operator") == "<="
                                            and float(c["threshold"]) == inside[0]})
        bars.append(entry)
    return bars, palette, prefixes


def interval_rows() -> list[dict]:
    """Every recorded fraction interval, with the ledger file it came from.

    ``null`` endpoints are skipped *and named*: E09c/E09d deliberately refuse to report a fraction
    when the gap itself is unresolved, and a guard that silently dropped those rows would hide the
    distinction between "no verdict" and "no data".
    """
    rows = []
    # Discovered from disk, not listed by hand: the first version named ("E09d","E09f") and silently
    # skipped every protocol registered after it - including E09e, i.e. the very run whose
    # delta_f=0.240706 closes the swallow zone this audit exists to expose. A hardcoded list here is
    # the same class of bug as a gate that cannot fail.
    for p in sorted(LEDGERS.glob("*_summary.json"), key=lambda q: q.relative_to(ROOT).as_posix()):
        name = p.stem.replace("_summary", "")
        d = _rd(p)
        branches = {}
        for k, v in (d.get("resolution_branches") or {}).items():
            branches[f"resolution_branches.{k}"] = v
        m_run = (d.get("params") or {}).get("m_run")
        for k, v in d.items():
            if not (isinstance(v, dict) and "f_lo" in v):
                continue
            # coarse_* already carries its m; E09e names its run point plainly as "fine"
            if k.startswith("coarse_"):
                branches[k] = v
            elif k == "fine" and m_run:
                branches[f"fine_m{m_run}"] = v
            elif k.startswith("fine_"):
                branches[k] = v
        if isinstance(d.get("overall"), dict) and "f_lo" in d["overall"]:
            branches["overall"] = d["overall"]
        for label, b in branches.items():
            lo, hi = b.get("f_lo"), b.get("f_hi")
            if lo is None or hi is None:
                rows.append({"protocol": name, "branch": label, "skipped": True,
                             "why": "fraction withheld: the interval did not resolve the gap"})
                continue
            rows.append({"protocol": name, "branch": label, "skipped": False,
                         "f_lo": float(lo), "f_hi": float(hi),
                         "delta_f": b.get("delta_f"), "delta_t": b.get("delta_t")})
    return rows


def build() -> dict:
    failures: list[str] = []
    bars, palette, prefixes = load_contracts()
    if not prefixes:
        failures.append("no contracts read from evidence/receipts")

    # --- 1. the decision machinery must be one thing, inherited unchanged
    decided = [b for b in bars if b.get("problem") is None]
    for b in bars:
        if b.get("problem"):
            failures.append(f"{b['tag']}: {b['problem']} (upper={b.get('upper')} lower={b.get('lower')} "
                            f"candidates={b.get('candidates')})")
    pairs = {(b["decision"], b["power_bar"]) for b in decided}
    if len(pairs) > 1:
        failures.append(f"decision point / power bar rewritten across protocols: "
                        f"{sorted(pairs)} (see {[b['tag'] for b in decided]})")
    decision = decided[0]["decision"] if decided else None
    power_bar = decided[0]["power_bar"] if decided else None
    if decision is None:
        failures.append("no registered decision rule (f_hi <= d or f_lo >= d) in any contract")
    if power_bar is None:
        failures.append(f"no registered power bar ({POWER_QUANTITY} < d) in any contract")

    palette_rows = []
    for (q, op), got in sorted(palette.items()):
        palette_rows.append({"quantity": q, "operator": op,
                             "thresholds": sorted(got),
                             "declared_in": sorted({t for ts in got.values() for t in ts})})

    # --- 2. the live L line
    coherence_rows = []
    intervals = interval_rows()
    if not intervals:
        failures.append("no fraction intervals found in evidence/ledgers")
    for r in intervals:
        if r["skipped"]:
            coherence_rows.append({**r, "audit": None})
            continue
        if decision is None or power_bar is None:
            continue
        # `delta_f` is the HALF-width of the fraction interval: f in [c - delta_f, c + delta_f]
        # (E09c: "0.25 is half of the 0.5 decision point"). Asserting that against the endpoints is
        # the cheapest way to notice a ledger whose two records of the same interval disagree.
        centre = 0.5 * (r["f_lo"] + r["f_hi"])
        half = 0.5 * (r["f_hi"] - r["f_lo"])
        # ledgers round delta_f to 6 decimals while the endpoints keep full precision, so the
        # comparison is at rounding scale, not at 1e-9 - a tighter tolerance reports the round-off
        # as a disagreement, which is the "parser bug dressed as a data bug" this repo keeps meeting
        if r.get("delta_f") is not None and abs(half - float(r["delta_f"])) > DELTA_F_ROUNDING:
            failures.append(f"{r['protocol']}/{r['branch']}: half-width from endpoints {half} "
                            f"disagrees with recorded delta_f {r['delta_f']}")
            continue
        audit = PC.coherence(centre, half, decision, power_bar)
        coherence_rows.append({**r, "audit": audit})
    swallowed = [r for r in coherence_rows if r["audit"] and r["audit"]["swallowed"]]

    # --- 3. historical criteria, reported and never re-adjudicated
    sensitivity_rows, rejection_rows = [], []
    e09b = LEDGERS / "E09b_summary.json"
    e08 = LEDGERS / "E08_summary.json"
    e09 = LEDGERS / "E09_summary.json"
    if e09b.exists() and palette.get(("abs_pred_minus_meas_activation_ratio", "<=")):
        j = _rd(e09b).get("judgement") or {}
        got = palette[("abs_pred_minus_meas_activation_ratio", "<=")]
        if len(got) != 1:
            failures.append(f"E09b's registered bar has {len(got)} values: {sorted(got)}")
        bar = sorted(got)[0]
        if j.get("effect_size") is None:
            failures.append("E09b ledger has no effect_size; the bar-vs-effect audit cannot run")
        else:
            a = PC.sensitivity(bar, float(j["effect_size"]))
            sensitivity_rows.append({"criterion": "E09b-B2", "protocol": "E09b",
                                     "registered_bar": bar, "observed_residual": j.get("diff_B2"),
                                     "audit": a})
    else:
        failures.append("E09b contract/ledger missing: historical audit incomplete")
    if e08.exists():
        g1 = ((_rd(e08).get("judgement") or {}).get("G") or {}).get("G1") or {}
        if g1.get("abs_diff") is None or g1.get("tolerance") is None:
            failures.append("E08 ledger has no G1 pair (abs_diff / tolerance)")
        else:
            a = PC.sensitivity(float(g1["tolerance"]), float(g1["abs_diff"]))
            sensitivity_rows.append({"criterion": "E08-G1", "protocol": "E08",
                                     "registered_bar": float(g1["tolerance"]),
                                     "observed_residual": float(g1["abs_diff"]), "audit": a})
    else:
        failures.append("E08 ledger missing: historical audit incomplete")
    if e09.exists():
        a_field = (_rd(e09).get("judgement") or {}).get("A") or {}
        if a_field.get("S2a_bar") is None or a_field.get("S2a_max") is None:
            failures.append("E09 ledger has no S2a pair (bar / observed)")
        else:
            a = PC.rejection_margin(float(a_field["S2a_max"]), float(a_field["S2a_bar"]))
            rejection_rows.append({"criterion": "E09-S2a", "protocol": "E09", "audit": a})

    # --- 4. findings: what a reader must not miss
    findings = []
    for r in swallowed:
        a = r["audit"]
        findings.append(
            f"{r['protocol']}/{r['branch']}: f_hi = {r['f_hi']} <= {decision} satisfies the decision "
            f"rule while delta_f = {r['delta_f']} > {power_bar} fails the power bar; the gate is "
            f"{a['bar_over_need']:.3f}x stricter than the rule needs (swallow zone {a['swallow_zone']:.6f})"
        )
    for s in sensitivity_rows:
        a = s["audit"]
        findings.append(f"{s['criterion']}: bar {a['bar']} vs effect {a['effect']} "
                        f"({a['bar_over_effect']:.3f}x) -> {a['verdict']} (historical, verdict unchanged)")
    for rr in rejection_rows:
        a = rr["audit"]
        findings.append(f"{rr['criterion']}: observed {a['observed']} vs bar {a['bar']} "
                        f"({a['ratio']:.3f}x) -> {a['verdict']} (power irrelevant to this class)")

    return {
        "schema": "power_coherence/1",
        "rule": ("power bar B must not be stricter than |decision - centre|; a stricter bar can refuse "
                 "an interval that already excludes the decision point"),
        "palette": palette_rows,
        "decision_machinery": decided,
        "decision_point": decision,
        "power_bar": power_bar,
        "coherence": coherence_rows,
        "sensitivity": sensitivity_rows,
        "rejection": rejection_rows,
        "findings": findings,
        "failures": failures,
        "ok": not failures,
    }


def _fmt(x, nd=6):
    if x is None:
        return "—"
    if isinstance(x, bool):
        return "✓" if x else "✗"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def render_md(audit: dict) -> str:
    L = []
    L.append("# 功效线 / 判决点的自洽性（生成物，勿手改）")
    L.append("")
    L.append("由 `ci/check_power_coherence.py --write` 生成；`--check` 会逐字节比对，改线未重生成即 CI 红。")
    L.append("")
    L.append(f"规则：**{audit['rule']}**")
    L.append("")
    L.append(f"在册判决点 $d = {_fmt(audit['decision_point'])}$，在册功效线 $B = {_fmt(audit['power_bar'])}$。")
    L.append("")
    L.append("## 1. L 线的分数区间")
    L.append("")
    L.append("| 协议 | 档 / 分支 | $f$ 区间 | 中心 $c$ | 半宽 $h$ | $|d-c|$ | $B/|d-c|$ | 判决规则 | 功效门 | 判定 | 判读 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in audit["coherence"]:
        if r.get("skipped"):
            L.append(f"| {r['protocol']} | `{r['branch']}` | 不报（{r['why']}） | — | — | — | — | — | — | — | — |")
            continue
        a = r["audit"]
        # the 判定 column names the bar's *position*, not the outcome; without this column a row
        # reading "✓ ✓ power_stricter" looks like a contradiction (E09e/fine_m1024 does exactly that)
        L.append("| {} | `{}` | [{}, {}] | {} | {} | {} | {} | {} | {} | `{}` | {} |".format(
            r["protocol"], r["branch"], _fmt(r["f_lo"]), _fmt(r["f_hi"]), _fmt(a["centre"]),
            _fmt(a["half"]), _fmt(a["halfwidth_needed_to_exclude"]), _fmt(a["bar_over_need"], 3),
            _fmt(a["decision_met"]), _fmt(a["gate_met"]), a["verdict"],
            ("**swallowed**" if a.get("swallowed") else a.get("note", ""))))
    L.append("")
    L.append("## 2. 回望历史判据（只报告，不改任何旧裁决）")
    L.append("")
    L.append("| 判据 | 类 | 阈 / 线 | 实测 | 比值 | 判定 |")
    L.append("|---|---|---|---|---|---|")
    for s in audit["sensitivity"]:
        a = s["audit"]
        L.append(f"| {s['criterion']} | 一致性 / 解释力 | {_fmt(a['bar'])} | {_fmt(s['observed_residual'])} "
                 f"| {_fmt(a['bar_over_effect'], 3)} | `{a['verdict']}` |")
    for r in audit["rejection"]:
        a = r["audit"]
        L.append(f"| {r['criterion']} | 否证 | {_fmt(a['bar'])} | {_fmt(a['observed'])} "
                 f"| {_fmt(a['ratio'], 3)} | `{a['verdict']}` |")
    L.append("")
    L.append("## 3. 发现")
    L.append("")
    for f in audit["findings"]:
        L.append(f"* {f}")
    L.append("")
    if audit["failures"]:
        L.append("## 4. 失败项")
        L.append("")
        for f in audit["failures"]:
            L.append(f"* **{f}**")
        L.append("")
    L.append("## 附：在册阈值一览（由契约的 `prediction_freeze` 汇总）")
    L.append("")
    L.append("| 量 | 算子 | 阈值 | 声明于 |")
    L.append("|---|---|---|---|")
    for p in audit["palette"]:
        L.append("| `{}` | `{}` | {} | {} |".format(
            p["quantity"], p["operator"], ", ".join(_fmt(t) for t in p["thresholds"]),
            ", ".join(p["declared_in"][:6]) + ("…" if len(p["declared_in"]) > 6 else "")))
    L.append("")
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="regenerate the ledger and report")
    ap.add_argument("--check", action="store_true", help="verify committed artefacts are current")
    args = ap.parse_args(argv)

    audit = build()
    md = render_md(audit)
    js = json.dumps(audit, ensure_ascii=False, indent=1, sort_keys=True) + "\n"
    md_text = md if md.endswith("\n") else md + "\n"

    if args.write:
        OUT_JSON.write_text(js, "utf-8")
        OUT_MD.write_text(md_text, "utf-8")
        print(f"wrote {OUT_JSON.relative_to(ROOT)} and {OUT_MD.relative_to(ROOT)}")
    if args.check:
        stale = []
        if not OUT_JSON.exists() or OUT_JSON.read_text("utf-8") != js:
            stale.append(str(OUT_JSON.relative_to(ROOT)))
        if not OUT_MD.exists() or OUT_MD.read_text("utf-8") != md_text:
            stale.append(str(OUT_MD.relative_to(ROOT)))
        for s in stale:
            print(f"  STALE {s} (rerun --write)")
        if stale:
            return 1

    print(f"power/decision coherence: {len(audit['coherence'])} interval rows, "
          f"{len(audit['sensitivity']) + len(audit['rejection'])} historical criteria, "
          f"{len(audit['findings'])} findings, {len(audit['failures'])} failures")
    for r in audit["coherence"]:
        if r.get("audit") and r["audit"]["swallowed"]:
            print(f"  SWALLOWED {r['protocol']}/{r['branch']}")
    for f in audit["failures"]:
        print("  FAIL", f)
    return 1 if audit["failures"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
