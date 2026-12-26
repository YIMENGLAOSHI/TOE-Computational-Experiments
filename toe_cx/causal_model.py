"""E01 model: retarded local update on a finite causal DAG (plan 7.2, state dimension 1).

    dx_v/dt = -lambda * x_v  +  w * (1 - x_v) * sum_{u in Pa(v)} x_u(t - DELTA)
    x_v in [0, 1],  x_src pinned to the injected value,  DELTA = 1 causal hop-unit

Three decisions are load-bearing and are declared in the contract, not hidden here:
  * the drive is retarded by DELTA, so influence needs one delay unit per edge - this is
    what makes the cone test of plan 7.4 a real test of the implementation;
  * the (1 - x_v) factor bounds the state. A leaky *linear* drive on graphs of mean degree
    > 1 is exponentially unstable and would report a blow-up as a "front";
  * m_substeps (Euler steps per DELTA) is the refinement variable: delay-grid error is
    O(1/m), so v_eff converges as m -> 2m and the convergence suite has content.

variant="inplace_broken" reads parents at the current time instead of t - DELTA, letting one
delay unit cross several edges. Plan 4.2.3 negative control: if the cone test does not fire,
the checker is idle and the cell is quarantined.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from random import Random
from typing import Any, Mapping

from . import graphfamilies as gf
from .model import PhysicsModel


@dataclass
class CascadeState:
    x: dict[int, float] = field(default_factory=dict)
    onset: dict[int, float | None] = field(default_factory=dict)
    act: dict[int, float | None] = field(default_factory=dict)
    t: float = 0.0
    hist: list[list[float]] = field(default_factory=list)
    max_hop_jump: float = 0.0


class LocalCausalDAG(PhysicsModel):
    model_id = "e01.local_causal_dag"
    provenance = "reference_reimplementation"
    resolution_var = "m_substeps"
    mode = "native"
    state_units = {"x": "dimensionless [0,1]", "t": "delay units DELTA"}

    def __init__(self, graph: "gf.DAG | None" = None):
        self.graph = graph
        self.p: dict[str, Any] = {}
        self._src = 0
        self._ddist: list[float] = []
        self._hops: list[float] = []

    # ------------------------------------------------------------------ lifecycle
    def initialize(self, parameters: Mapping[str, Any], initial_state: Any,
                   rng: Random) -> CascadeState:
        p = dict(parameters)
        if p.get("variant") not in (None, "reference", "inplace_broken"):
            raise ValueError(f"unknown variant {p.get('variant')!r}")
        g = self.graph or gf.build(p["family"], int(p["n"]), int(p.get("seed", 0)),
                                   edge_prob=p.get("edge_prob", 0.12))
        self.graph, self.p = g, p
        self._src = self.source_node()
        self._ddist = g.directed_dist(self._src)
        self._hops = g.hops_from(self._src)
        self._order = sorted(range(g.n), key=lambda i: (g.rank[i], i))
        rho = float(p.get("rho", 1.0))
        # w_uv = rho for left-moving edges, 1 otherwise. rho defaults to 1.0, in which case the
        # factors are exactly 1.0 and E01's arithmetic is bit-for-bit unchanged.
        if rho == 1.0 or g.pos is None or g.dim == 0:
            self._innw = [[(u, 1.0) for u in g.inn[v]] for v in range(g.n)]
        else:
            self._innw = [[(u, rho if (g.pos[v][0] - g.pos[u][0]) < -1e-12 else 1.0)
                          for u in g.inn[v]] for v in range(g.n)]
        self._m = 1
        x0 = [0.0] * g.n
        x0[self._src] = min(1.0, float(p.get("perturbation", 1.0)))
        st = CascadeState(x={i: v for i, v in enumerate(x0)},
                          onset={i: (0.0 if i == self._src else None) for i in range(g.n)},
                          act={i: (0.0 if i == self._src else None) for i in range(g.n)},
                          t=0.0, hist=[list(x0)])
        return st

    def source_node(self) -> int:
        """Frozen rule (pre-registration A3): the node whose forward cone covers the most of
        the graph, ties to the smallest rank. Chosen from graph structure only."""
        g, p = self.graph, self.p
        if p.get("source") is not None:
            return int(p["source"])
        best_size, best_i = -1, None
        for i in range(g.n):
            s = len(g.reach(i))
            if s > best_size or (s == best_size and best_i is not None and i < best_i):
                best_size, best_i = s, i
        return best_i if best_i is not None else 0

    # ------------------------------------------------------------------- dynamics
    def step(self, state: CascadeState, dt: float = 1.0,
             controls: Mapping[str, Any] | None = None) -> CascadeState:
        g, p = self.graph, self.p
        lam, w = float(p["lambda_leak"]), float(p["coupling_w"])
        theta, eps_on = float(p["theta"]), float(p.get("epsilon_onset", 1e-6))
        noise = float(p.get("noise_xi", 0.0))
        m = max(1, int(p.get("m_substeps", 1)))
        self._m = m
        ds = dt / m                       # one call spans exactly one DELTA = dt
        self._slack = 2.0 * ds            # sub-grid slack admitted by the cone criterion
        broken = p.get("variant") == "inplace_broken"
        pin = p.get("drive", "persistent") == "persistent"
        rng = Random(int(p.get("seed", 0)) * 1000003 + int(state.t * m))
        inn, src = g.inn, self._src
        for _ in range(m):
            # hist[k] is the value at sub-step k; delay DELTA = m sub-steps, so the
            # retarded snapshot is index len-1-m. (len-m would be a delay of DELTA-ds,
            # which for m=1 degenerates to instantaneous coupling.)
            lag = state.hist[max(0, len(state.hist) - 1 - m)]
            cur = dict(state.x)
            for v in self._order:
                if v == src:
                    if pin:
                        cur[v] = min(1.0, float(p.get("perturbation", 1.0)))
                    continue
                xv = state.x[v]
                if broken:   # NEGATIVE CONTROL: unweighted, instantaneous parents
                    drive = w * sum(state.x[u] for u in inn[v]) * (1.0 - xv)
                else:
                    drive = w * sum(f * lag[u] for u, f in self._innw[v]) * (1.0 - xv)
                nv = xv + ds * (drive - lam * xv)
                if noise:
                    nv += ds * noise * (rng.random() - 0.5)
                cur[v] = 0.0 if nv < 0 else (1.0 if nv > 1 else nv)
            state.x = cur
            state.t += ds
            state.hist.append(list(cur[i] for i in range(g.n)))
            for v in self._order:
                if v == src:
                    continue
                if state.onset[v] is None and cur[v] > eps_on:
                    state.onset[v] = state.t
                    if math.isfinite(self._ddist[v]):
                        # how far *outside* the light cone the response appeared (0 = respected)
                        state.max_hop_jump = max(state.max_hop_jump,
                                                 (self._ddist[v] - 1.0) - state.t)
                if state.act[v] is None and cur[v] >= theta:
                    state.act[v] = state.t
        return state

    # ---------------------------------------------------------------- observables
    def front_radius(self, state: CascadeState, t: float, key: str = "act") -> float | None:
        """Largest undirected hop distance among nodes marked by `key` no later than t."""
        best = None
        for v, a in state.__dict__[key].items():
            if v == self._src:
                continue
            if a is not None and a <= t + 1e-12 and math.isfinite(self._hops[v]):
                best = self._hops[v] if best is None else max(best, self._hops[v])
        return best

    def observables(self, state: CascadeState) -> dict[str, float | None]:
        g, p = self.graph, self.p
        out = self._observables_core(state)
        if p.get("anisotropy"):
            out.update(self._directional_observables(state, p))
        return out

    def _observables_core(self, state: CascadeState) -> dict[str, float | None]:
        g, p = self.graph, self.p
        reach = g.reach(self._src)
        influenced = [v for v, a in state.onset.items() if a is not None and v != self._src]
        violated = [v for v in influenced if v not in reach]
        tol = float(p.get("cone_slack_tol", getattr(self, "_slack", 2.0 * dt_default(p))))
        early = [v for v in influenced if math.isfinite(self._ddist[v])
                 and state.onset[v] < self._ddist[v] - 1.0 - tol]
        t_end = float(p.get("t_end", 8))
        lo, hi = p.get("front_window") or (0.25 * t_end, 0.9 * t_end)
        pts = []
        k = int(p.get("front_steps", 8))
        key = p.get("front_key", "onset")     # front = first nonzero response; act = sustained
        for i in range(k + 1):
            t = lo + (hi - lo) * i / k
            r = self.front_radius(state, t, key=key)
            if r:
                pts.append((t, float(r)))
        n_act = sum(1 for v, a in state.act.items() if a is not None and v != self._src)
        return {
            "violation_rate": len(violated) / max(len(influenced), 1),
            "premature_onset_rate": len(early) / max(len(influenced), 1),
            "max_hop_jump": state.max_hop_jump,
            "influence_fraction": len(influenced) / max(g.n - 1, 1),
            "activation_fraction": n_act / max(g.n - 1, 1),
            "v_eff": _ols(pts),
            "front_radius_final": self.front_radius(state, t_end),
            "front_monotonic": float(_monotone_front(state, self._hops)),
            "activation_depth_mean": _mean([self._ddist[v] for v in state.act
                                            if state.act[v] is not None and v != self._src
                                            and math.isfinite(self._ddist[v])]),
            "amplitude_at_front": _amp_at_front(self, state),
            "onset_delay_mean": _onset_delay_mean(self, state),
            "log_gain_slope": _log_gain_slope(self, state),
            "activation_depth_max": _max_depth(state, self._ddist, self._src),
            "cone_violation_depth": float(state.max_hop_jump),
            "inventory_final": float(sum(state.x.values())),
            "peak_inventory": float(max(sum(s) for s in state.hist)),
            "source_reach_fraction": len(reach) / max(g.n - 1, 1),
        }
    def _directional_observables(self, state: CascadeState, p: Mapping[str, Any]):
        """E03: signed projection fronts (plan 六 E03: 因果锥、各向异性、有效速度).

        v_+ / v_- are OLS slopes of the extremal positive / negative x-projection reached by
        the onset front; A = v_+ / v_- is dimensionless, so it is a property of the rule+graph
        and not of the embedding units. upstream_leak counts responses among nodes the source
        cannot influence at all - it must be exactly zero (A2)."""
        g = self.graph
        t_end = float(p.get("t_end", 8))
        lo, hi = p.get("front_window") or (0.25 * t_end, 0.9 * t_end)
        k = int(p.get("front_steps", 24))
        if g.pos is None:
            proj = [float(g.layers[v] - g.layers[self._src]) for v in range(g.n)]
        else:
            per = (g.period[0] if g.period else None)
            proj = []
            for v in range(g.n):
                d = g.pos[v][0] - g.pos[self._src][0]
                if per:                            # shortest signed displacement on a ring
                    d = (d + per / 2.0) % per - per / 2.0
                proj.append(d)

        field = state.act if p.get("front_key", "act") == "act" else state.onset

        def extremal(t, sign, src_field=None):
            fld = src_field if src_field is not None else field
            best = None
            for v, a in fld.items():
                if a is None or v == self._src:
                    continue
                pv = sign * proj[v]
                if pv <= 1e-12:
                    continue
                if a <= t + 1e-12:
                    best = pv if best is None else max(best, pv)
            return best

        def slope(sign, fld=None):
            pts = []
            for i in range(k + 1):
                t = lo + (hi - lo) * i / k
                r = extremal(t, sign, fld)
                if r:
                    pts.append((t, r))
            return _ols(pts)

        vp, vm = slope(1.0), slope(-1.0)
        # support (epsilon-onset) fronts: these ride the graph light cone by construction and
        # are reported as the CONE measurement, not as the anisotropy measurement.
        sp = slope(1.0, state.onset)
        sm = slope(-1.0, state.onset)
        ancestors = {u for u in range(g.n) if self._ddist[u] == math.inf}
        leak = sum(1 for v, a in state.onset.items()
                    if a is not None and v in ancestors and v != self._src)
        hop_v = self._observables_core(state).get("v_eff")
        return {"v_plus": vp, "v_minus": vm,
            "v_plus_support": sp, "v_minus_support": sm,
            "support_cone_speed": max([x for x in (sp, sm) if x is not None], default=None),
                "anisotropy": None if (vm in (None, 0) or vp is None) else vp / vm,
                "upstream_leak": float(leak),
                "cone_slack": None if hop_v is None else 1.0 - hop_v,
                "hop_front_speed": hop_v}

    def constraints(self, state: CascadeState) -> dict[str, float | None]:
        o = self.observables(state)
        return {"causal_cone_violation": o["violation_rate"],
                "onset_order_violation": o["premature_onset_rate"]}

    def conserved_or_balance_terms(self, state: CascadeState) -> dict[str, float]:
        """Bounded, driven and leaky: report an inventory balance, never a conservation law."""
        total = sum(state.x.values())
        return {"total_inventory": float(total),
                "leak_loss_estimate": float(self.p["lambda_leak"] * total),
                "saturation_capacity": float(self.graph.n)}


def dt_default(p: Mapping[str, Any]) -> float:
    """Fallback used only if the runner never set _slack: assume dt=1, m=1."""
    return 2.0 * float(p.get("dt", 1.0)) / max(1, int(p.get("m_substeps", 1)))


def _max_depth(state: CascadeState, ddist: list[float], src: int) -> float | None:
    ds = [ddist[v] for v, a in state.act.items()
          if a is not None and v != src and math.isfinite(ddist[v])]
    return float(max(ds)) if ds else None


def _shells(mod: "LocalCausalDAG", state: CascadeState) -> dict[int, float]:
    g = mod.graph
    out: dict[int, list[float]] = {}
    for v in range(g.n):
        d = mod._ddist[v]
        if math.isfinite(d):
            out.setdefault(int(d), []).append(state.x[v])
    return {k: max(vs) for k, vs in sorted(out.items())}


def _onset_delay_mean(mod: "LocalCausalDAG", state: CascadeState) -> float | None:
    """Mean onset time over shells 1..gain_depth_cap.

    This is the refinement-sensitive quantity. Amplitudes settle to the fixed point
    x* = wS/(wS+lambda), which is exactly the stationary value of the explicit Euler map,
    so any end-of-run amplitude statistic is m-independent *by construction* and would make
    the convergence suite self-satisfying. Transient arrival times are not.
    """
    cap = int(mod.p.get("gain_depth_cap", 4))
    vals = [a for v, a in state.onset.items()
            if a is not None and v != mod._src and math.isfinite(mod._ddist[v])
            and 1 <= mod._ddist[v] <= cap]
    return sum(vals) / len(vals) if vals else None


def _amp_at_front(mod: "LocalCausalDAG", state: CascadeState) -> float | None:
    sh = _shells(mod, state)
    return float(sh[max(sh)]) if sh else None


def _log_gain_slope(mod: "LocalCausalDAG", state: CascadeState) -> float | None:
    """OLS slope of ln(max amplitude) vs hop depth = the per-hop log gain of the network.
    Negative means geometric attenuation with depth. The depth window is capped by the
    frozen parameter gain_depth_cap: without a cap the deepest shells are dominated by
    sub-grid arrival timing, and the statistic stops being a model property."""
    cap = int(mod.p.get("gain_depth_cap", 4))
    pts = [(float(d), math.log(a)) for d, a in _shells(mod, state).items()
           if a and a > 1e-300 and 1 <= d <= cap]
    return _ols(pts)


def _monotone_front(state: CascadeState, hops: list[float]) -> bool:
    prev = -1.0
    ts = sorted(a for a in state.onset.values() if a is not None)
    for t in ts:
        r = 0.0
        for v, a in state.onset.items():
            if a is not None and a <= t and math.isfinite(hops[v]):
                r = max(r, hops[v])
        if r < prev - 1e-12:
            return False
        prev = max(prev, r)
    return True


def _ols(pts):
    n = len(pts)
    if n < 2:
        return None
    mx = sum(a for a, _ in pts) / n
    my = sum(b for _, b in pts) / n
    den = sum((a - mx) ** 2 for a, _ in pts)
    return None if den == 0 else sum((a - mx) * (b - my) for a, b in pts) / den


def _mean(vals):
    vals = [v for v in vals if v is not None]
    return sum(vals) / len(vals) if vals else None
