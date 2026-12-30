"""E13 probe - what does the front look like, one radius at a time?

E12 established that the per-hop delay Delta(d) is not constant: it starts at exactly 1 + 1/m and
climbs toward a plateau around 1.13 on the + side. That is a reading, not an explanation. The next
question for any analytic model is what changes with radius: the amplitude of the front, its width, or
the time it takes a receiving node to climb from its input to the onset threshold.

This is a PROBE, in the sense E07's delay probe was one: it runs the committed dynamics, records
numbers, and asserts nothing. No receipt, no verdict, no claim. It exists so that the next
pre-registration can freeze a relation that has actually been looked at, instead of one imagined.

Usage:
  python -m experiments.E13.probe_front_profile --T 12 --m 64
  python -m experiments.E13.probe_front_profile --T 12 --m 64 --m2 256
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

RHO = 0.35


def run_cell(T: int, m: int) -> dict:
    t0 = time.perf_counter()
    g = E3D.build(T, seed=E3.SEED_BASE)
    src, _ = E3D.choose_source(g, T + 2)
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=RHO, rho_axis=0.0, variant="reference", t_end=T + 2,
             source=(src if src >= 0 else None), anisotropy=True, measure_axes=[0, 1])
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    x_src = g.pos[src][0]
    shells = {}
    for v in range(g.n):
        if v == src:
            continue
        shells.setdefault(int(round(g.pos[v][0] - x_src)), []).append(v)
    peak = {d: 0.0 for d in shells}
    trace = {}
    for _ in range(T + 2):
        st = mod.step(st, 1.0)
        for d, vs in shells.items():
            mx = max(st.x[v] for v in vs)
            if mx > peak[d]:
                peak[d] = mx
            trace.setdefault(d, []).append(mx)
    onset = {}
    for d, vs in shells.items():
        ts = [st.onset[v] for v in vs if st.onset[v] is not None]
        if ts:
            onset[d] = min(ts)
    arrival = {}
    for v, a in st.onset.items():
        if a is None or v == src:
            continue
        d = int(round(g.pos[v][0] - x_src))
        if d > 0:
            arrival.setdefault(d, a)
            arrival[d] = min(arrival[d], a)

    rows = []
    for d in sorted(k for k in arrival if 1 <= k <= max(arrival)):
        rows.append({"d": d, "tau": round(arrival[d], 9),
                      "peak": round(peak.get(d, 0.0), 9),
                      "delta": round(arrival[d] - arrival.get(d - 1, 0.0), 9) if d - 1 in arrival else None})
    gammas = []
    for i in range(1, len(rows)):
        a, b = rows[i - 1]["peak"], rows[i]["peak"]
        if a > 0 and b > 0:
            gammas.append({"d": rows[i]["d"], "gamma": round(b / a, 6)})
    ds = 1.0 / m
    # per-substep linear growth factor if the node saw S upstream neighbours at weight 1
    growth = {}
    for S in (1.0, 2.0, 3.0):
        growth[str(int(S))] = round(1.0 + ds * (0.9 * S - 0.05), 9)
    return {"T": T, "m": m, "n": g.n, "seconds": round(time.perf_counter() - t0, 1),
            "source": int(src), "rows": rows, "gamma": gammas,
            "per_substep_growth_1_substep": ds,
            "linear_growth_factor_for_S_upstream": growth,
            "note": "peaks are maxima over bucket-end snapshots, so they are lower bounds on the "
                    "true intra-bucket peak"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="probe_front_profile")
    ap.add_argument("--T", type=int, default=12)
    ap.add_argument("--m", type=int, default=64)
    ap.add_argument("--m2", type=int, default=0, help="second rung, to see what depends on the grid")
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    out = {"cells": [run_cell(a.T, a.m)]}
    if a.m2:
        out["cells"].append(run_cell(a.T, a.m2))
    for c in out["cells"]:
        print(f"T={c['T']} m={c['m']} n={c['n']} ({c['seconds']} s)")
        print("   d  tau        peak       delta    gamma")
        prev = None
        for i, r in enumerate(c["rows"]):
            gam = c["gamma"][i - 1]["gamma"] if i >= 1 else None
            print("  %2d  %-10.6f %-10.6f %-8s %s" % (r["d"], r["tau"], r["peak"],
                                                       ("%.6f" % r["delta"]) if r["delta"] is not None else "-",
                                                       ("%.4f" % gam) if gam is not None else "-"))
    path = Path(a.out) if a.out else (_ROOT / "data" / "derived" /
                                       f"E13_probe_profile_T{a.T}_m{a.m}" + (f"_m{a.m2}" if a.m2 else "") + ".json")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not a.out:
        print("NOT overwriting existing probe file:", path)
        return 0
    path.write_text(json.dumps(out, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
    print("wrote", path.relative_to(_ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
