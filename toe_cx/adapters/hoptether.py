"""hoptether adapter (L2 candidate): 2D point-mass + tethered spring-damper jump.

Written against upstream sim/tether_sim.py (constants and formulas reproduced below).
Two fixes the review of plan 2.4 asked for are implemented *here* rather than by editing
upstream, and are labelled so nobody mistakes them for upstream behaviour:

  * mass is a parameter, not a module-level global overwritten inside run_single
    (re-entrancy / parallel safety);
  * the slack->taut switch is a non-smooth event, so the reference integrator (fixed-step
    RK4, as upstream) is paired with an event-locating variant used as the independent
    implementation. A dt-refinement test alone does not validate a non-smooth problem.

Upstream judgement, kept identical: max|theta| < 15 deg and no crossing of the anchor plane.
"""

from __future__ import annotations

import math
from typing import Any, Mapping

UPSTREAM_REPO = "YIMENGLAOSHI/hoptether"
UPSTREAM_FILE = "sim/tether_sim.py"
# T1: 上游引用必须是**不可变 commit SHA**。此前为 `main@日期` 标签——同名分支会继续前进，
# 于是"已固定快照"只是措辞：同一份适配器声明会随上游新提交指向不同代码，
# 历史实验无法长期复现。日期保留为注释性元数据，不再充当身份。
UPSTREAM_COMMIT = "5868a67528f09efeff30448448ddef5e200becc3"
UPSTREAM_COMMIT_DATE = "2026-12-25T13:46:08Z"
UPSTREAM_FILE_BLOBS = {
    "sim/tether_sim.py": "9a1195815ebfc6a779692c4b19a76046d19c727a"
}
UPSTREAM_PIN = UPSTREAM_COMMIT

G = 9.81                # m/s^2
MASS = 1.0              # kg   [assumed upstream]
L0 = 2.0                # m    [assumed upstream]
X0 = 0.0
INIT_OFFSET = 0.2       # m    [assumed upstream]
DT = 0.001              # s
T_END = 4.0             # s
THETA_MAX_DEG = 15.0    # frozen acceptance, upstream
K_GRID = [1.0, 5.0, 20.0, 100.0]
C_GRID = [0.0, 0.5, 2.0]
V0_GRID = [2.0, 4.0, 6.0]
ALPHA_GRID = [0.0, 2.0, 5.0, 15.0, 90.0]


def hoptether_provenance() -> dict[str, Any]:
    return {"upstream_repo": UPSTREAM_REPO, "upstream_file": UPSTREAM_FILE,
            "pinned": UPSTREAM_PIN, "pin_kind": "immutable_commit",
             "commit_sha": UPSTREAM_COMMIT, "commit_date": UPSTREAM_COMMIT_DATE,
             "file_blob_sha1": dict(UPSTREAM_FILE_BLOBS), "path": "reference_reimplementation",
            "local_fixes": ["mass passed as parameter, no module global mutation",
                            "event-locating integrator paired as independent check"]}


def _accel(state, k, c, l0, m):
    x, y, vx, vy = state
    r = math.hypot(x, y)
    ax, ay = 0.0, -G
    if r > l0:
        ux, uy = x / r, y / r
        f = -k * (r - l0) - c * (vx * ux + vy * uy)
        ax += f * ux / m
        ay += f * uy / m
    return (vx, vy, ax, ay)


def _deriv(t, state, k, c, l0, m):
    return list(_accel(state, k, c, l0, m))


def rk4_step(state, dt, k, c, l0, m):
    a1 = _accel(state, k, c, l0, m)
    a2 = _accel(tuple(s + 0.5 * dt * d for s, d in zip(state, a1)), k, c, l0, m)
    a3 = _accel(tuple(s + 0.5 * dt * d for s, d in zip(state, a2)), k, c, l0, m)
    a4 = _accel(tuple(s + dt * d for s, d in zip(state, a3)), k, c, l0, m)
    return tuple(s + dt / 6.0 * (p + 2 * q + 2 * r + t)
                 for s, p, q, r, t in zip(state, a1, a2, a3, a4))


def simulate_rk4(k, c, v0, alpha_deg, m=MASS, l0=L0, dt=DT, t_end=T_END,
                 init_offset=INIT_OFFSET):
    """Upstream-equivalent fixed-step RK4 trajectory (2D point mass, massless tether)."""
    a = math.radians(alpha_deg)
    st = (X0, -(l0 + init_offset), v0 * math.sin(a), v0 * math.cos(a))
    theta_max, e_diss, overshoot, t = 0.0, 0.0, False, 0.0
    n = int(round(t_end / dt))
    for i in range(n):
        x, y, vx, vy = st
        r = math.hypot(x, y)
        if r > l0:
            ux, uy = x / r, y / r
            e_diss += c * (vx * ux + vy * uy) ** 2 * dt
        if y >= 0.0:
            overshoot = True
        elif y < 0.0:
            theta_max = max(theta_max, abs(math.degrees(math.atan2(x, -y))))
        st = rk4_step(st, dt, k, c, l0, m)
    return {"theta_max_deg": theta_max, "energy_dissipated": e_diss,
            "overshoot": overshoot, "pass": theta_max < THETA_MAX_DEG and not overshoot,
            "integrator": "rk4_fixed_step", "steps": n, "dt": dt,
            "provenance": hoptether_provenance()}


def simulate_event_located(k, c, v0, alpha_deg, m=MASS, l0=L0, dt=DT, t_end=T_END,
                           init_offset=INIT_OFFSET, max_steps=200000):
    """Independent implementation: the slack/taut switch at r = l0 is a non-smooth event, so it
    is located by bisection instead of being smeared across a fixed step. Refining a fixed step
    alone does not validate a non-smooth problem (plan 2.4)."""
    a = math.radians(alpha_deg)
    st = [X0, -(l0 + init_offset), v0 * math.sin(a), v0 * math.cos(a)]
    t, theta_max, e_diss, overshoot, steps = 0.0, 0.0, 0.0, False, 0
    floor = dt * 1e-6            # guarantees progress: a located crossing can be ~0 long
    while t < t_end:
        steps += 1
        if steps > max_steps:
            raise RuntimeError(f"event locator exceeded {max_steps} steps - pathological regime")
        r0 = math.hypot(st[0], st[1])
        taut0 = r0 > l0
        s_new = list(rk4_step(tuple(st), dt, k, c, l0, m))
        h = dt
        if (math.hypot(s_new[0], s_new[1]) > l0) != taut0:
            lo, hi = 0.0, dt
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                s_mid = rk4_step(tuple(st), mid, k, c, l0, m)
                if (math.hypot(s_mid[0], s_mid[1]) > l0) == taut0:
                    lo = mid
                else:
                    hi = mid
            h = max(lo, floor)
            s_new = list(rk4_step(tuple(st), h, k, c, l0, m))
            if math.hypot(s_new[0], s_new[1]) > l0:
                rr = math.hypot(s_new[0], s_new[1]) or 1.0
                e_diss += c * (s_new[2] * s_new[0] / rr + s_new[3] * s_new[1] / rr) ** 2 * h
            if st[1] < 0 <= s_new[1]:
                overshoot = True
            st, t = s_new, t + h
            continue
        if math.hypot(s_new[0], s_new[1]) > l0:
            rr = math.hypot(s_new[0], s_new[1]) or 1.0
            e_diss += c * (s_new[2] * s_new[0] / rr + s_new[3] * s_new[1] / rr) ** 2 * h
        if st[1] < 0 <= s_new[1]:
            overshoot = True
        if s_new[1] < 0.0:
            theta_max = max(theta_max, abs(math.degrees(math.atan2(s_new[0], -s_new[1]))))
        st, t = s_new, t + h
    return {"theta_max_deg": theta_max, "energy_dissipated": e_diss, "overshoot": overshoot,
            "pass": theta_max < THETA_MAX_DEG and not overshoot, "integrator": "event_located",
            "dt": dt, "steps": steps, "provenance": hoptether_provenance()}


class HoptetherTetherReference:
    """PhysicsModel-shaped wrapper so the common runner can drive the tether ODE.

    mode="ode" and the resolution variable is the *time step*, so the convergence suite of
    ExperimentRunner is a real dt-refinement study (plan 2.4: 积分误差需做 dt/2、dt/4 收敛).
    """

    model_id = "hoptether.tether.reference"
    provenance = "reference_reimplementation"
    resolution_var = "dt"
    mode = "ode"
    state_units = {"x": "m", "y": "m", "vx": "m/s", "vy": "m/s"}

    def __init__(self, graph=None):
        pass

    def initialize(self, parameters, initial_state, rng):
        a = math.radians(float(parameters.get("alpha_deg", 0.0)))
        v0 = float(parameters.get("v0", 4.0))
        l0 = float(parameters.get("l0", L0))
        off = float(parameters.get("init_offset", INIT_OFFSET))
        return [X0, -(l0 + off), v0 * math.sin(a), v0 * math.cos(a)]

    def rhs(self, t, state, controls=None):
        p = {**(controls or {})}
        r = math.hypot(state[0], state[1])
        l0 = float(p.get("l0", L0))
        k, c, m = float(p.get("k", 20.0)), float(p.get("c", 0.5)), float(p.get("m", MASS))
        ax, ay = 0.0, -G
        if r > l0:
            ux, uy = state[0] / r, state[1] / r
            f = -k * (r - l0) - c * (state[2] * ux + state[3] * uy)
            ax, ay = ax + f * ux / m, ay + f * uy / m
        return [state[2], state[3], ax, ay]

    def observables(self, state):
        r = math.hypot(state[0], state[1])
        return {"height_m": state[1], "radius_m": r,
                "tether_stretched": 1.0 if r > L0 else 0.0,
                "speed_m_per_s": math.hypot(state[2], state[3])}

    def conserved_or_balance_terms(self, state):
        m = MASS
        ke = 0.5 * m * (state[2] ** 2 + state[3] ** 2)
        pe = m * G * state[1]
        return {"kinetic_energy_J": ke, "potential_energy_J": pe,
                "mechanical_energy_J": ke + pe,
                "note": "damped + driven: report the balance, do not assert conservation"}


def reproduction_gate(dt_a: float = DT, dt_b: float = DT / 4, **kw) -> dict:
    """The plan's own acceptance for this line: dt and dt/4 (and the event-locating path)
    must agree before any sweep conclusion is trusted."""
    base = dict(k=20.0, c=0.5, v0=4.0, alpha_deg=0.0)
    base.update(kw)
    a = simulate_rk4(dt=dt_a, **base)
    b = simulate_rk4(dt=dt_b, **base)
    ev = simulate_event_located(dt=dt_a, **base)
    d = abs(a["theta_max_deg"] - b["theta_max_deg"])
    e = abs(a["theta_max_deg"] - ev["theta_max_deg"])
    return {"theta_rk4_coarse": round(a["theta_max_deg"], 6),
            "theta_rk4_fine": round(b["theta_max_deg"], 6),
            "theta_event_located": round(ev["theta_max_deg"], 6),
            "abs_diff_refinement_deg": round(d, 6), "abs_diff_vs_event_deg": round(e, 6),
            "pass": d < 0.5 and e < 0.5, "provenance": hoptether_provenance()}
