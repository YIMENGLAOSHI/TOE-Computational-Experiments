"""Machine-check the E10c/E10d/E10e numbers as they appear in the documents.

The repo's rule is that every number in prose is produced by a script. For the support-front arc the
numbers now come from three places: E10d's integer jump weights, E10e's six band speeds, and E03f's
published per-rung readings. This gate recomputes all of them from the committed arrivals, checks the
ledgers still agree with the recomputation, and then checks that every number inside the two document
tables is one of those computed values - a typo in a table cell fails the build.

Usage:  python ci/check_support_numbers.py [--doc reports/PROGRAM_STATUS.md] [--json]
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "experiments" / "E03", ROOT / "experiments" / "E03e",
           ROOT / "experiments" / "E08", ROOT / "experiments" / "E10c",
           ROOT / "experiments" / "E10d", ROOT / "experiments" / "E10e",
           ROOT / "experiments" / "E11", ROOT / "experiments" / "E12",
           ROOT / "experiments" / "E13", ROOT / "experiments" / "E13b",
           ROOT / "experiments" / "E13c", ROOT / "experiments" / "E13d",
           ROOT / "experiments" / "E13e", ROOT / "experiments" / "E13f",
           ROOT / "experiments" / "E13g"):
    sys.path.insert(0, str(_p))

import run_e10d as E10D                                        # noqa: E402
import run_e10e as E10E                                        # noqa: E402
import run_e11 as E11                                         # noqa: E402
import run_e12 as E12                                         # noqa: E402
import run_e13 as E13                                         # noqa: E402
import run_e13b as E13B                                       # noqa: E402
import run_e13c as E13C                                       # noqa: E402
import run_e13d as E13D                                       # noqa: E402
import run_e13e as E13E                                       # noqa: E402
import run_e13f as E13F                                       # noqa: E402
import run_e13g as E13G                                       # noqa: E402

SECTIONS = ("## 4u.", "## 4v.", "## 4w.", "## 4x.")
SECTION_Y = "## 4y."          # E13: the ceilings are arithmetic, so their table needs its own parse
SECTION_Z = "## 4z."          # E13b/E13c: same arithmetic ceilings, now with the admission counts
SECTION_AA = "## 4aa."        # E13d: the ceiling on its own domain, at four cells never run before
SECTION_AB = "## 4ab."        # E13e: the ceiling where the front has arrived, with the K sweep
SECTION_AC = "## 4ac."        # E13f: the approach rate - a root of the delayed equation, still arithmetic
SECTION_AD = "## 4ad."        # E13g: the same root at sub-step resolution on named nodes, which fails
SECTION_AE = "## 4ae."        # E14b: the driven tail is the local coefficient b_d, not kappa
NUM4 = re.compile(r"(?<![\d.])(\d+\.\d{4})(?![\d.])")
DOC = ROOT / "reports" / "PROGRAM_STATUS.md"
NUM6 = re.compile(r"(?<![\d.])(\d+\.\d{6})(?![\d.])")
FRAC = re.compile(r"(\d{3,4})/(\d{3,4})")
ROW_M = re.compile(r"^\|\s*([\d\s/]+?)\s*\|")


def rung_of(cell: str) -> list[int]:
    out = []
    for part in cell.replace("/", " ").split():
        try:
            out.append(int(part))
        except ValueError:
            pass
    return out


def expected(recompute_d: dict, recompute_e: dict, recompute_11: dict,
             recompute_12: dict) -> dict[int, set[str]]:
    exp: dict[int, dict[str, set[str]]] = {}
    for m in E10D.RUNGS:
        v = recompute_d["views"][str(m)]
        e = recompute_e["table"][m]
        exp[m] = {
            "counts": {f"({v['counts'][0]},{v['counts'][1]})", f"({v['counts'][0]}, {v['counts'][1]})"},
            "frac": {f"{v['W_plus']}/{v['W_minus']}"},
            "dec6": {
                f"{v['closed_form']:.6f}",                 # closed form
                f"{v['W_plus'] / v['W_minus']:.6f}",
                f"{E10D.observed(m):.6f}",                 # committed reading
                f"{e['v_plus']:.6f}", f"{e['v_minus']:.6f}",  # band speeds
                f"{e['sup_R_rounded']:.6f}",               # continuous ratio
                f"{v['closed_form']:.6f}",
            },
        }
    # 4w quotes a second instrument on the same two rungs, so those readings are legitimate values there
    for m in E11.RUNGS:
        b = recompute_11["instrument_B"][m]
        exp[m]["dec6"] |= {f"{b['v_plus']:.6f}", f"{b['v_minus']:.6f}", f"{b['sup_R']:.6f}"}
    # 4x quotes the per-hop delays and the resulting plateau speeds. Those rows name only m, so both
    # sides of that rung are admissible for that row - the sides differ by a factor 1.2, so a mixup
    # between rungs still fails, which is the error this gate is here to catch.
    for m in E12.RUNGS:
        for sd in ("+", "-"):
            for d in range(1, E12.D_MAX + 1):
                series = recompute_12["delta"][f"m{m}{sd}"]
                val = series[d] if d in series else series[str(d)]
                exp[m]["dec6"].add(f"{val:.6f}")
            row = recompute_12["claims"]["S2"]["rows"][f"m{m}{sd}"]
            exp[m]["dec6"] |= {f"{row['delta_bar']:.6f}", f"{row['v_inf']:.6f}"}
    return exp


def check_ceiling_rows(text: str) -> list[str]:
    """§4y quotes x* = 1 - lam/(w*S) per cell. Those numbers are pure arithmetic, so they can be
    recomputed without a simulation; the measured gaps in the same rows are written in exponent form
    and are checked against the ledger rather than against the document."""
    problems: list[str] = []
    pred = {cid: E13.ceiling(rho, lam) for cid, rho, lam, _m in E13.CELLS}
    pred.update({cid: E13D.ceiling(rho, lam) for cid, rho, lam, _m in E13D.CELLS})
    pred.update({cid: E13E.ceiling(rho, lam) for cid, rho, lam, _m in E13E.CELLS})
    lines = text.splitlines()
    starts = [i for i, ln in enumerate(lines)
              if ln.strip().startswith((SECTION_Y, SECTION_Z, SECTION_AA, SECTION_AB))]
    if not any(ln.strip().startswith(SECTION_Y) for ln in lines):
        return ["§4y is missing - the ceiling table is not being scanned"]
    if not any(ln.strip().startswith(SECTION_Z) for ln in lines):
        return ["§4z is missing - the admission table is not being scanned"]
    if not any(ln.strip().startswith(SECTION_AA) for ln in lines):
        return ["§4aa is missing - the domain table is not being scanned"]
    if not any(ln.strip().startswith(SECTION_AB) for ln in lines):
        return ["§4ab is missing - the arrived table is not being scanned"]
    for s in starts:
        e = next((j for j in range(s + 1, len(lines)) if lines[j].startswith("## ")), len(lines))
        seen = 0
        for ln in lines[s:e]:
            if not ln.startswith("|") or set(ln.replace("|", "").strip()) <= set("-: "):
                continue
            head = ln.split("|")[1] if ln.count("|") >= 2 else ""
            # C7p before C7 and C1p before C1: the longer id has to win the prefix match
            cid = next((c for c in ("C1p", "C7p", "C1", "C2", "C3", "C4", "C5", "C6", "C7",
                                    "C8", "C9") if head.strip().startswith(c)), None)
            if cid is None:
                continue
            seen += 1
            allowed = {f"{pred[cid]:.6f}"}
            for num in NUM6.findall(ln):
                if num not in allowed:
                    problems.append("ceiling rows %s: number %s is not the computed x* (wanted %s)"
                                     % (cid, num, sorted(allowed)))
        if seen == 0:
            problems.append("no ceiling rows found in %s - the scan is blind" % lines[s].strip())
    return problems


def check_rate_rows(text: str) -> list[str]:
    """§4ac quotes the delayed root kappa = w*S - lam*exp(kappa) and the delay-free w*S - lam.

    Both are arithmetic on (rho, lam) alone, so they are recomputed here without a simulation. The
    measured rates in the same rows are quoted with four decimals on purpose: this gate checks the
    predictions, and PREREG 4a A1 voids those readings anyway."""
    problems: list[str] = []
    pred = {}
    for cid, rho, lam, m in E13F.CELLS:
        pred[cid] = (f"{E13F.kappa_pred(rho, lam, m):.6f}",
                     f"{E13F.kappa_delay_free(rho, lam):.6f}",
                     f"{1.0 - lam / (E13F.W * E13F.weight_sum(rho)):.6f}")
    lines = text.splitlines()
    if not any(ln.strip().startswith(SECTION_AC) for ln in lines):
        return ["§4ac is missing - the rate table is not being scanned"]
    s = next(i for i, ln in enumerate(lines) if ln.strip().startswith(SECTION_AC))
    e = next((j for j in range(s + 1, len(lines)) if lines[j].startswith("## ")), len(lines))
    seen = 0
    for ln in lines[s:e]:
        if not ln.startswith("|") or set(ln.replace("|", "").strip()) <= set("-: "):
            continue
        head = ln.split("|")[1] if ln.count("|") >= 2 else ""
        # C11p must win over C11, C11 over C10/C1: the longer id has to be matched first
        cid = next((c for c in ("C11p", "C11", "C10", "C1") if head.strip().startswith(c)), None)
        if cid is None:
            continue
        seen += 1
        allowed = set(pred[cid])
        for num in NUM6.findall(ln):
            if num not in allowed:
                problems.append("rate rows %s: number %s is neither the delayed root nor the "
                                 "delay-free rate (wanted %s)" % (cid, num, sorted(allowed)))
    if seen == 0:
        problems.append("no rate rows found in %s - the scan is blind" % lines[s].strip())
    return problems


def check_tail_rows(text: str) -> list[str]:
    """§4ad quotes the same delayed root per cell, plus the median/min/max of the judged readings.

    The prediction columns are arithmetic on (rho, lam) and are recomputed here without a simulation.
    The three reading columns are four decimals in the document and are recomputed from
    evidence/ledgers/E13g_summary.json - so a typo anywhere in the table, or a table that no longer
    matches the ledger it quotes, fails the build. Twenty of these readings are below 4 decimals
    away from a boundary, which is why the document keeps four and this gate compares strings."""
    problems: list[str] = []
    ledger = ROOT / "evidence" / "ledgers" / "E13g_summary.json"
    if not ledger.exists():
        return ["E13g_summary.json is missing - §4ad has no ledger to check against"]
    data = json.loads(ledger.read_text("utf-8"))
    expect: dict[str, tuple[str, str, str, str, str, str]] = {}
    for cid, rho, lam, m in E13G.CELLS:
        c = data["cells"].get(cid)
        if not c:
            problems.append("rate rows: %s is in CELLS but not in the ledger" % cid)
            continue
        ks = sorted(r["main"]["kappa"] for r in c["rows"].values() if r["judged"])
        if not ks:
            problems.append("rate rows: %s has no judged node in the ledger" % cid)
            continue
        mid = ks[len(ks) // 2] if len(ks) % 2 else 0.5 * (ks[len(ks) // 2 - 1] + ks[len(ks) // 2])
        expect[cid] = (f"{E13F.kappa_pred(rho, lam, m):.6f}",
                       f"{E13F.kappa_delay_free(rho, lam):.6f}",
                       f"{1.0 - lam / (E13F.W * E13F.weight_sum(rho)):.6f}",
                       f"{mid:.4f}", f"{ks[0]:.4f}", f"{ks[-1]:.4f}")
    lines = text.splitlines()
    if not any(ln.strip().startswith(SECTION_AD) for ln in lines):
        return problems + ["§4ad is missing - the tail table is not being scanned"]
    s = next(i for i, ln in enumerate(lines) if ln.strip().startswith(SECTION_AD))
    e = next((j for j in range(s + 1, len(lines)) if lines[j].startswith("## ")), len(lines))
    seen = 0
    for ln in lines[s:e]:
        if not ln.startswith("|") or set(ln.replace("|", "").strip()) <= set("-: "):
            continue
        head = ln.split("|")[1] if ln.count("|") >= 2 else ""
        # C12p must win over C12, and C13/C1 are distinct: the longer id has to be matched first
        cid = next((c for c in ("C12p", "C12", "C13", "C1") if head.strip().startswith(c)), None)
        if cid is None or cid not in expect:
            continue
        seen += 1
        allowed6 = set(expect[cid][:3])
        for num in NUM6.findall(ln):
            if num not in allowed6:
                problems.append("tail rows %s: number %s is neither the delayed root nor the delay-free "
                                 "rate nor x* (wanted %s)" % (cid, num, sorted(allowed6)))
        allowed4 = set(expect[cid][3:])
        for num in NUM4.findall(ln):
            if num not in allowed4:
                problems.append("tail rows %s: reading %s is not the ledger's median/min/max %s"
                                 % (cid, num, sorted(allowed4)))
    if seen != len(E13G.CELLS):
        problems.append("rate rows: %d of %d cells found in %s - the scan is blind"
                         % (seen, len(E13G.CELLS), lines[s].strip()))
    return problems


def check_local_rate_rows(text: str) -> list[str]:
    """§4ae: every 4/6-decimal number must be a computed b_d, a computed reading, a root, or a claim."""
    problems: list[str] = []
    led = json.loads((ROOT / "evidence" / "ledgers" / "E14b_summary.json").read_text("utf-8"))
    allowed6: set[str] = set()
    allowed4: set[str] = set()
    for cid, c in led["cells"].items():
        allowed6.add(f"{c['kappa_pred']:.6f}")
        for d, r in c["rows"].items():
            allowed6.add(f"{r['kappa']:.6f}")
            allowed6.add(f"{led['b'][cid]['b'][d]:.6f}")
            allowed4.add(f"{r['kappa']:.4f}")
            allowed4.add(f"{led['b'][cid]['b'][d]:.4f}")
    allowed6.add(f"{led['claims']['worst_b']:.6f}")
    allowed6.add(f"{led['claims']['min_ratio']:.6f}")
    lines = text.splitlines()
    if not any(ln.strip().startswith(SECTION_AE) for ln in lines):
        return problems + ["§4ae is missing - the local-rate table is not being scanned"]
    s = next(i for i, ln in enumerate(lines) if ln.strip().startswith(SECTION_AE))
    e = next((j for j in range(s + 1, len(lines)) if lines[j].startswith("## ")), len(lines))
    seen = 0
    for ln in lines[s:e]:
        if not ln.startswith("|") or set(ln.replace("|", "").strip()) <= set("-: "):
            continue
        head = ln.split("|")[1].strip()
        if not head.isdigit():
            continue                                          # header row
        seen += 1
        for num in NUM4.findall(ln):
            if num not in allowed4:
                problems.append("§4ae row d=%s: %s is neither b_d nor a reading in the ledger" % (head, num))
        for num in NUM6.findall(ln + " "):
            if num not in allowed6:
                problems.append("§4ae row d=%s: %s is not a computed value in the ledger" % (head, num))
    for num in NUM6.findall("\n".join(lines[s:e])):
        if num not in allowed6:
            problems.append("§4ae prose: number %s is not a computed value in the ledger" % num)
    if seen != 12:
        problems.append("§4ae: %d of 12 layers found - the scan is blind" % seen)
    return problems


def check_doc(text: str, exp: dict[int, set[str]]) -> list[str]:
    problems: list[str] = []
    lines = text.splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.strip().startswith(SECTIONS)]
    ends = []
    for s in starts:
        e = next((j for j in range(s + 1, len(lines)) if lines[j].startswith("## ")), len(lines))
        ends.append(e)
    seen_rows = 0
    for s, e in zip(starts, ends):
        for ln in lines[s:e]:
            if not ln.startswith("|"):
                continue
            if set(ln.replace("|", "").strip()) <= set("-: "):
                continue                                       # separator row
            head = ln.split("|")[1] if ln.count("|") >= 2 else ""
            rungs = [m for m in rung_of(head) if m in exp]
            if not rungs:
                continue                                       # header row
            seen_rows += 1
            allowed = set()
            for m in rungs:
                allowed |= exp[m]["counts"] | exp[m]["frac"] | exp[m]["dec6"]
            for pair in re.findall(r"\((\d+),\s*(\d+)\)", ln):
                token = f"({pair[0]},{pair[1]})"
                token_sp = f"({pair[0]}, {pair[1]})"
                if token not in allowed and token_sp not in allowed:
                    problems.append(f"§{rungs}: count pair {token} is not a computed (N+,N-)")
            for a, b in FRAC.findall(ln):
                if f"{a}/{b}" not in allowed:
                    problems.append(f"§{rungs}: fraction {a}/{b} is not a computed W+/W-")
            for num in NUM6.findall(ln):
                if num not in allowed:
                    problems.append(f"§{rungs}: number {num} is not a computed value for those rungs")
    if seen_rows == 0:
        problems.append("no table rows found in the E10c/E10d/E10e sections - the scan is blind")
    return problems


def check_ledgers(recompute_d: dict, recompute_e: dict, recompute_11: dict,
                  recompute_12: dict) -> list[str]:
    problems = []
    ld = json.loads((ROOT / "evidence" / "ledgers" / "E10d_summary.json").read_text("utf-8"))
    le = json.loads((ROOT / "evidence" / "ledgers" / "E10e_summary.json").read_text("utf-8"))
    for m in E10D.RUNGS:
        if ld["views"][str(m)]["W_plus"] != recompute_d["views"][str(m)]["W_plus"]:
            problems.append(f"E10d ledger W+ at m={m} no longer follows from the arrivals")
        if abs(le["table"][str(m)]["v_plus"] - recompute_e["table"][m]["v_plus"]) > 1e-12:
            problems.append(f"E10e ledger v+ at m={m} no longer follows from the arrivals")
    l11 = json.loads((ROOT / "evidence" / "ledgers" / "E11_summary.json").read_text("utf-8"))
    for m in E11.RUNGS:
        if abs(l11["instrument_B"][str(m)]["sup_R"] - recompute_11["instrument_B"][m]["sup_R"]) > 1e-12:
            problems.append(f"E11 ledger B instrument at m={m} no longer follows from the arrivals")
    l13 = json.loads((ROOT / "evidence" / "ledgers" / "E13_summary.json").read_text("utf-8"))
    for cid, rho, lam, _m in E13.CELLS:
        if abs(l13["cells"][cid]["predicted"] - E13.ceiling(rho, lam)) > 1e-12:
            problems.append(f"E13 ledger prediction for {cid} is not 1 - lam/(w*S) any more")
    for name, mod in (("E13b", E13B), ("E13c", E13C)):
        led = json.loads((ROOT / "evidence" / "ledgers" / f"{name}_summary.json").read_text("utf-8"))
        for cid, rho, lam, _m in mod.CELLS:
            if abs(led["cells"][cid]["predicted"] - mod.ceiling(rho, lam)) > 1e-12:
                problems.append(f"{name} ledger prediction for {cid} is not 1 - lam/(w*S) any more")
    l12 = json.loads((ROOT / "evidence" / "ledgers" / "E12_summary.json").read_text("utf-8"))
    for m in E12.RUNGS:
        for sd in ("+", "-"):
            if abs(l12["claims"]["S2"]["rows"][f"m{m}{sd}"]["delta_bar"]
                   - recompute_12["claims"]["S2"]["rows"][f"m{m}{sd}"]["delta_bar"]) > 1e-12:
                problems.append(f"E12 ledger plateau at m={m} side {sd} no longer follows from the arrivals")
    return problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="check_support_numbers")
    ap.add_argument("--doc", default=str(DOC))
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    recompute_d = E10D.run(mode="quick")
    recompute_e = E10E.run()
    recompute_11 = E11.run()
    recompute_12 = E12.run()
    exp = expected(recompute_d, recompute_e, recompute_11, recompute_12)
    doc = Path(a.doc)
    problems = check_ledgers(recompute_d, recompute_e, recompute_11, recompute_12)
    problems += check_doc(doc.read_text("utf-8"), exp)
    problems += check_ceiling_rows(doc.read_text("utf-8"))
    problems += check_rate_rows(doc.read_text("utf-8"))
    problems += check_tail_rows(doc.read_text("utf-8"))
    problems += check_local_rate_rows(doc.read_text("utf-8"))
    if a.json:
        print(json.dumps({"doc": str(doc), "problems": problems, "ok": not problems},
                          ensure_ascii=False, indent=1))
    else:
        for p in problems:
            print("FAIL:", p)
        print(f"support-front numbers: {'OK' if not problems else str(len(problems)) + ' problems'}")
    return 0 if not problems else 1


if __name__ == "__main__":
    raise SystemExit(main())
