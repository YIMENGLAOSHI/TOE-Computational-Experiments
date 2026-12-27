"""E07 probe: measure the EFFECTIVE propagation delay of the committed rule, from the code.

Context. While building E06 I assumed the coupling delay is "the whole previous bucket" and wrote a
two-level recursion S_n = a*S_{n-1} + b*P*S_{n-2}. Its first-arrival slope is exactly one hop per two
buckets, i.e. v = 1/2 - and my surrogate printed v+ = v- = 0.5. The committed lattice gives
v+ = 0.870655 / v- = 0.743020, so the assumption was wrong. `step()` reads
`lag = hist[max(0, len(hist)-1-m)]` while `hist` is appended per substep and trimmed to
`keep = m + 1 + HIST_WINDOW_MARGIN`, so the effective lag lives near the trim boundary: sub-bucket,
not per-bucket.

A previous revision of this probe tried to drive one substep at a time via `step(st, 1.0/m)`. That was
also wrong - `step()` internally runs m substeps of size dt/m, so passing dt = 1/m changes the
discretisation to 1/m^2 per substep and measures a different system. The fix is to drive exactly like
the protocols do (one `step(st, 1.0)` per bucket) and read the *fractional* onset timestamps that
`step()` records internally.

This probe asserts nothing scientific and runs no protocol: it prints facts about the code so E06'
can be written against a measured delay instead of an assumed one.
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03d"))
sys.path.insert(0, str(ROOT / "experiments" / "E03e"))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
from toe_cx import graphfamilies as gf                        # noqa: E402
from toe_cx.causal_model import LocalCausalDAG, HIST_WINDOW_MARGIN  # noqa: E402

T, M = 20, 64                       # small enough to be a probe, big enough for a fit window
EPS = E3.PARAMS["epsilon_onset"]


def slopes(m: int, T: int = T) -> dict:
    ext = 2 * (T + 2) + 1
    g = gf.lattice_dag_open(2, extent=ext, n_buckets=T)
    src, _ = E3D.choose_source(g, T + 2)
    win = [0.45 * (T + 2), 0.9 * (T + 2)]
    p = dict(E3D.PARAMS, family="lattice_open_d2", n=g.n, seed=E3.SEED_BASE, m_substeps=m,
             rho=E3D.RHO_TREAT, rho_axis=0.0, variant="reference", t_end=T + 2,
             front_window=win, front_steps=24, cone_slack_tol=2.0 / m, anisotropy=True,
             measure_axes=[0, 1], source=(src if src >= 0 else None), linear=True,
             epsilon_onset=EPS)
    mod = LocalCausalDAG(g)
    st = mod.initialize(p, None, random.Random(E3.SEED_BASE))
    for _ in range(T + 2):
        st = mod.step(st, 1.0)                       # exactly as the protocols drive it
    sx = g.pos[src][0]
    ev = []
    for v, a in st.onset.items():
        if a is None or v == src:
            continue
        ev.append((a, int(round(g.pos[v][0] - sx))))
    ev.sort()

    def front(sign: int):
        pts, best = [], 0.0
        for t, d in ev:
            if (d > 0) != (sign > 0) or d == 0:
                continue
            best = max(best, abs(d))
            if win[0] <= t <= win[1]:
                pts.append((t, float(best)))
        if len(pts) < 3:
            return None, len(pts)
        n = len(pts)
        sx_ = sum(t for t, _ in pts)
        sy = sum(r for _, r in pts)
        sxx = sum(t * t for t, _ in pts)
        sxy = sum(t * r for t, r in pts)
        den = n * sxx - sx_ * sx_
        return ((n * sxy - sx_ * sy) / den if den else None), n

    vp, np_ = front(+1)
    vm, nm = front(-1)
    earliest: dict[int, float] = {}
    for t, d in ev:                      # ev is sorted by time, so the first hit is the earliest
        if d and d not in earliest:
            earliest[d] = round(t, 6)
    first = {d: earliest[d] for d in sorted(earliest, key=abs) if abs(d) <= 4}
    return {"m": m, "extent": ext, "v_plus": vp, "v_minus": vm,
            "ratio": None if not (vp and vm) else vp / vm,
            "first_arrival_by_displacement": {str(k): round(v, 6) for k, v in first.items()},
            "n_points": [np_, nm]}


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="probe_delay")
    ap.add_argument("--quick", action="store_true",
                    help="two rungs instead of four, for CI (the delay law is visible at m=16/64)")
    a = ap.parse_args(argv)
    print(f"HIST_WINDOW_MARGIN = {HIST_WINDOW_MARGIN}, T = {T}, eps_on = {EPS}, rho = "
          f"{E3D.RHO_TREAT}, linear=True (saturation removed, clamp kept)")
    rungs = (16, 64) if a.quick else (16, 32, 64, 128)
    rows = [slopes(m) for m in rungs]
    print("\n  m      v+        v-        v+/v-     t(d=1)   t(d=2)   t(d=3)")
    for r in rows:
        fa = r["first_arrival_by_displacement"]
        _ = fa
        print(f"{r['m']:>5}  "
              f"{('%9.6f' % r['v_plus']) if r['v_plus'] else '     None'}"
              f"{('%9.6f' % r['v_minus']) if r['v_minus'] else '     None'}"
              f"{('%9.5f' % r['ratio']) if r['ratio'] else '     None'}"
              f"  {fa.get('1', '-'):>7} {fa.get('2', '-'):>7} {fa.get('3', '-'):>7}")
    print("""
reading: if the delay were one whole bucket per hop (E06's assumption), t(d) = 2d - 1 and v = 0.5.
if t(d) = d exactly, the rule is a clean one-hop-per-bucket cone and v = 1.
anything in between is the sub-bucket lag produced by hist[len-1-m] plus the eps threshold,
and that intermediate value is what a surrogate has to reproduce to be equivalent.""")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
