"""S3 spike: does removing my clamp + using the measured delay law actually give an asymmetric,
sub-lattice-like profile?

Runs before any E06' protocol code is written, on purpose: my last explanation for the surrogate's
v+ = v- = 0.5 was "the two-bucket delay", and explanations are cheap. This computes three variants of
the same 1D recursion and prints the numbers that a claim has to match.

Variant A - as built in E06: clamp to [0,1], lag from the start of the previous bucket.
Variant B - unclamped (pure transport, the logistic-free limit the far field actually obeys).
Variant C - unclamped with the drive applied to the *current* front (no bucket-level lag).

Reference to beat (committed, non-synthetic): E03e at T=25, m=64: v+ = 0.870655, v- = 0.743020,
sup_R = 1.171779.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03d"))
sys.path.insert(0, str(ROOT / "experiments" / "E03e"))

import run_e03 as E3                                          # noqa: E402
import run_e03d as E3D                                        # noqa: E402
import run_e03e as E3E                                        # noqa: E402

RHO, W, LAM = E3D.RHO_TREAT, E3.PARAMS["coupling_w"], E3.PARAMS["lambda_leak"]
EPS, THETA = E3.PARAMS["epsilon_onset"], E3.PARAMS["theta"]
MULT = (3.0, 3.0, 3.0 * RHO)
LO, HI = E3E.WINDOW_LO, E3E.WINDOW_HI


def fit(pts, lo, hi):
    pts = [(t, r) for t, r in pts if lo <= t <= hi]
    if len(pts) < 3:
        return None, len(pts)
    n = len(pts)
    sx = sum(t for t, _ in pts)
    sy = sum(r for _, r in pts)
    sxx = sum(t * t for t, _ in pts)
    sxy = sum(t * r for t, r in pts)
    den = n * sxx - sx * sx
    return ((n * sxy - sx * sy) / den if den else None), n


def walk(T: int, m: int, *, clamp: bool, lag_mode: str) -> dict:
    """1D walk on displacement (dy folded in as multiplicity), source injected at t=0."""
    reach = (T + 2) + 8
    off = reach
    n = 2 * reach + 1
    ds = 1.0 / m
    keep = 1.0 - LAM * ds
    drive = W * ds
    cur = [0.0] * n
    prev = [0.0] * n
    cur[off] = 1.0 if clamp else 1.0
    prev[off] = 1.0
    t_on, t_th = {}, {}
    now = 0.0
    for b in range(1, T + 3):
        src_field = prev if lag_mode == "bucket" else cur
        X = list(cur)
        for k in range(m):
            new = [0.0] * n
            for i, v in enumerate(src_field):
                if v:
                    new[i + 1] += MULT[0] * v
                    new[i] += MULT[1] * v
                    new[i - 1] += MULT[2] * v
            X = [X[i] * keep + drive * new[i] for i in range(n)]
            if clamp:
                X = [0.0 if v < 0 else (1.0 if v > 1 else v) for v in X]
            X[off] = 1.0
            now = round(b - 1 + (k + 1) * ds, 12)
            for i, v in enumerate(X):
                d = i - off
                if not d:
                    continue
                if v > EPS and d not in t_on:
                    t_on[d] = now
                if v >= THETA and d not in t_th:
                    t_th[d] = now
        prev, cur = cur, X
    lo, hi = LO * (T + 2), HI * (T + 2)

    def prof(sign):
        ev = sorted((tt, abs(d)) for d, tt in t_on.items() if (d > 0) == (sign > 0))
        out, best = [], 0.0
        for tt, r in ev:
            best = max(best, r)
            out.append((tt, float(best)))
        return out

    vp, np_ = fit(prof(+1), lo, hi)
    vm, nm = fit(prof(-1), lo, hi)
    return {"T": T, "m": m, "clamp": clamp, "lag": lag_mode,
            "v_plus": None if vp is None else round(vp, 6),
            "v_minus": None if vm is None else round(vm, 6),
            "ratio": None if not (vp and vm) else round(vp / vm, 6),
            "n_pts": [np_, nm]}


def main() -> int:
    ref = "+ reference (E03e committed, T=25 m=64): v+ 0.870655  v- 0.743020  sup_R 1.171779"
    print(ref)
    print("-" * len(ref))
    for clamp in (True, False):
        for lag in ("bucket", "current"):
            for (T, m) in ((25, 64), (20, 64), (12, 16)):
                r = walk(T, m, clamp=clamp, lag_mode=lag)
                print(f"  clamp={str(clamp):5s} lag={lag:7s} T={T:>2} m={m:>3}  "
                      f"v+={r['v_plus']}  v-={r['v_minus']}  ratio={r['ratio']}  pts={r['n_pts']}")
    print("""
what each outcome would mean:
  clamp=True  & lag=bucket  -> reproduces my E06 surrogate: symmetric cone-bound, ratio 1.0
  clamp=True  & lag=current -> if still symmetric, my 'delay' explanation was wrong and it is the
                               [0,1] clamp that destroys the asymmetry (the clamp is NOT in the pure
                               linear theory; the committed model applies it, which E05 hid because
                               the two agree bit-exactly at the onset threshold)
  clamp=False               -> pure transport; if this is asymmetric and lands near 0.87/0.74 then
                               the surrogate must DROP the clamp, and E05's bit-identity becomes the
                               thing to re-examine, not E06's delay""")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
