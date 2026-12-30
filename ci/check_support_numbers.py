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
           ROOT / "experiments" / "E11", ROOT / "experiments" / "E12"):
    sys.path.insert(0, str(_p))

import run_e10d as E10D                                        # noqa: E402
import run_e10e as E10E                                        # noqa: E402
import run_e11 as E11                                         # noqa: E402
import run_e12 as E12                                         # noqa: E402

SECTIONS = ("## 4u.", "## 4v.", "## 4w.", "## 4x.")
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
