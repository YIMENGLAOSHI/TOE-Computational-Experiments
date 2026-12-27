"""E08' evaluation: fit first-arrival times over the radius range the committed instrument uses.

Pre-registered in experiments/E08/PREREGISTRATION.md section 7c BEFORE this data existed:

  - graded window d in [12, 24], matching the radii reached inside the extremal fit window
    t in [0.45, 0.9] * (T + 2) for T = 25;
  - [2, 8] reported as the diagnostic that produced E08's void (near-field transient), and the full
    range reported for sensitivity - neither may be chosen after the fact to improve agreement;
  - thresholds unchanged from E08 section 3: G1 0.10 (full quantisation budget 0.25 reported),
    G2 0.05 on the (256, 512) pair, G3 1e-9, G4 R^2 >= 0.98.

Both outcomes are publishable and this script does not decide between them; it only produces numbers.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
for _p in (ROOT / "experiments" / "E03", ROOT / "experiments" / "E03b",
           ROOT / "experiments" / "E03d", ROOT / "experiments" / "E03e",
           ROOT / "experiments" / "E03f"):
    sys.path.insert(0, str(_p))

import importlib.util as _u

spec = _u.spec_from_file_location("run_e08", ROOT / "experiments" / "E08" / "run_e08.py")
E08 = _u.module_from_spec(spec)
spec.loader.exec_module(E08)

DERIVED = ROOT / "data" / "derived"
COMMITTED = {"sup_R": 1.220126, "v_plus": 0.884330, "v_minus": 0.724786}   # E03e/E03f m=256 rung
GRADED = (12, 24)
DIAG = (2, 8)
FULL = (2, 24)


def load(m: int) -> dict | None:
    q = DERIVED / f"E08p_arrivals_m{m}_ax0.json"
    return json.loads(q.read_text("utf-8")) if q.exists() else None


def fit_window(raw: dict, lo: int, hi: int) -> dict:
    up = {int(d): v for d, v in raw["arrivals"].items()}

    def side(sign: int):
        pts = [(float(abs(d)), up[d]) for d in up
               if d * sign > 0 and lo <= abs(d) <= hi]
        return E08.fit_line(pts)
    fp, fm = side(+1), side(-1)
    return {"fit_plus": fp, "fit_minus": fm,
            "v_plus": None if not fp or fp["v"] is None else round(fp["v"], 6),
            "v_minus": None if not fm or fm["v"] is None else round(fm["v"], 6),
            "sup_R": (None if not (fp and fm and fp.get("v") and fm.get("v"))
                       else round(fp["v"] / fm["v"], 6)),
            "n_plus": None if not fp else fp["n"], "n_minus": None if not fm else fm["n"]}


def main() -> int:
    out = {"committed_reference_m256": COMMITTED, "graded_window": list(GRADED),
            "diagnostic_window": list(DIAG), "full_window": list(FULL),
            "thresholds": {"G1": E08.G1_TOL, "G1_full_budget": E08.G1_FULL_BUDGET,
                            "G2": E08.G2_TOL, "G4_r2": E08.G4_R2}, "rungs": {}}
    for m in (256, 512):
        raw = load(m)
        if raw is None:
            print(f"m={m}: not collected yet")
            continue
        row = {"windows": {name: fit_window(raw, lo, hi)
                             for name, (lo, hi) in (("graded_12_24", GRADED),
                                                      ("diagnostic_2_8", DIAG),
                                                      ("full_2_24", FULL))}}
        g = row["windows"]["graded_12_24"]
        row["G1_abs_diff_vs_committed"] = (None if g["sup_R"] is None else
                                             round(abs(g["sup_R"] - COMMITTED["sup_R"]), 6))
        row["G1_pass"] = (row["G1_abs_diff_vs_committed"] is not None
                           and row["G1_abs_diff_vs_committed"] <= E08.G1_TOL)
        row["seconds"] = raw.get("seconds")
        out["rungs"][str(m)] = row
        print(f"m={m}  graded d in [12,24]: sup_R = {g['sup_R']}  "
               f"(v+ {g['v_plus']}, v- {g['v_minus']})  "
               f"| diff vs committed {row['G1_abs_diff_vs_committed']} "
               f"{'PASS' if row['G1_pass'] else 'FAIL'} @ {E08.G1_TOL}")
        print(f"       diagnostic d in [2,8]: sup_R = {row['windows']['diagnostic_2_8']['sup_R']}  "
               f"full d in [2,24]: {row['windows']['full_2_24']['sup_R']}")
    if "256" in out["rungs"] and "512" in out["rungs"]:
        a = out["rungs"]["256"]["windows"]["graded_12_24"]["sup_R"]
        b = out["rungs"]["512"]["windows"]["graded_12_24"]["sup_R"]
        if a and b:
            out["G2_residual"] = round(abs(b / a - 1.0), 6)
            out["G2_pass"] = out["G2_residual"] <= E08.G2_TOL
            print(f"G2 (256 -> 512) residual {out['G2_residual']} "
                   f"{'PASS' if out['G2_pass'] else 'FAIL'} @ {E08.G2_TOL}")
    elif "256" in out["rungs"]:
        out["G2_residual"] = None
        out["G2_pass"] = None
        print("G2: waiting on m=512")
    (DERIVED / "E08p_eval.json").parent.mkdir(parents=True, exist_ok=True)
    (DERIVED / "E08p_eval.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print(f"\nwrote {DERIVED.relative_to(ROOT) / 'E08p_eval.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
