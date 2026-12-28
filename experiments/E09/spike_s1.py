"""S1 spike: verify the closed-form solution of the committed single-node rule against RK4.

ODE (from rate(), constant drive a):  dx/dt = w*a*(1 - x) - lam*x  =  (w*a) - (w*a + lam) x
Closed form:  kappa = w*a + lam ;  xinf = w*a/kappa ;  x(t) = xinf + (x0 - xinf) e^{-kappa t}
Crossing time for a level v (needs xinf > v >= x0):  t(v) = -(1/kappa) ln[(v - xinf)/(x0 - xinf)]
Delay:  t(eps -> theta) = (1/kappa) ln[(eps - xinf)/(theta - xinf)]

If this fails, my algebra is wrong and E09 S2 must not run (PREREG section 4, last row).
"""
import math

W, LAM, EPS, THETA = 0.9, 0.05, 1e-6, 0.5


def rk4_delay(a, x0=EPS, h=1e-5, tmax=60.0):
    f = lambda x: W * a * (1.0 - x) - LAM * x

    def substep(xa, dt):
        k1 = f(xa)
        k2 = f(xa + 0.5 * dt * k1)
        k3 = f(xa + 0.5 * dt * k2)
        k4 = f(xa + dt * k3)
        return xa + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

    x, t, xprev = x0, 0.0, x0
    hit = {EPS: 0.0, THETA: None}
    xinf = W * a / (W * a + LAM)
    while t < tmax:
        if hit[THETA] is None and x > 0.999999 * xinf:
            return None          # asymptote below/near theta: crossing will never happen
        xnext = substep(x, h)
        xprev, x, t = x, xnext, t + h
        if hit[THETA] is None and x >= THETA:
            # The RK4 state is only sampled on the grid, so "x >= THETA at t" carries an O(h)
            # quantisation. The first version of this spike compared that grid value against the
            # exact formula and reported FAIL at 1e-4 = h, which was a defect of the reference,
            # not of the algebra: bisection on the crossing step pins it to ~1e-13 instead.
            lo, hi, xlo = t - h, t, xprev
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                xm = substep(xlo, mid - lo)
                if xm >= THETA:
                    hi = mid
                else:
                    lo, xlo = mid, xm
                if hi - lo < 1e-13:
                    break
            hit[THETA] = hi
        if hit[THETA] is not None:
            break
    return hit[THETA]


def closed_delay(a):
    kap = W * a + LAM
    xinf = W * a / kap
    if xinf <= THETA:
        return None, xinf, kap
    return (1.0 / kap) * math.log((EPS - xinf) / (THETA - xinf)), xinf, kap


def main() -> int:
    print(f"{'a':>6} {'x_inf':>8} {'kappa':>8} {'closed':>10} {'rk4':>10} {'diff':>10}  verdict")
    worst = 0.0
    for a in (0.6, 1.0, 2.0, 3.0, 0.125, 0.05):
        cd, xinf, kap = closed_delay(a)
        rd = rk4_delay(a)
        if cd is None or rd is None:
            agree = (cd is None) == (rd is None)
            print(f"{a:6.3f} {xinf:8.4f} {kap:8.4f} {'no-solution' if cd is None else cd:>10} "
                   f"{'no-solution' if rd is None else rd:>10} {'-':>10}  "
                   f"{'both-none OK' if agree else 'MISMATCH (existence)'}")
            if not agree:
                return 1
            continue
        d = abs(cd - rd)
        worst = max(worst, d)
        print(f"{a:6.3f} {xinf:8.4f} {kap:8.4f} {cd:10.6f} {rd:10.6f} {d:10.2e}  "
              f"{'OK' if d <= 1e-6 else 'FAIL'}")
    print(f"\nworst |closed - rk4| = {worst:.3e} (bar 1e-6) -> "
          f"{'S1 passes, E09 S2 may run' if worst <= 1e-6 else 'S1 FAILS, stop'}")
    return 0 if worst <= 1e-6 else 2


if __name__ == "__main__":
    raise SystemExit(main())
