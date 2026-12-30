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
from .hist_ring import HistRing
from .model import PhysicsModel


#: the delay needs exactly m+1 past snapshots; keeping the whole trajectory made an
#: 70k-node cell cost ~200 MB and the E03d T=20 rung was killed by the OOM killer.
#: The queue length is O(m) by construction, so at n=75,625 a Python list-of-lists row (~1.4 MB)
#: puts m=1024 over a 3.9 GB box. Rows are therefore stored by `toe_cx.hist_ring.HistRing`
#: as array('d') (~0.61 MB/row): identical doubles, identical iteration order, so every
#: number this model has ever produced stays byte-identical (gate: ci/check_hist_equivalence.py).
HIST_WINDOW_MARGIN = 2


@dataclass
class CascadeState:
    x: dict[int, float] = field(default_factory=dict)
    onset: dict[int, float | None] = field(default_factory=dict)
    # E09 only: w*sum(f*x_lag) minima per tracked node, empty unless `track_inputs` is passed
    tracked_inputs: dict[int, float] = field(default_factory=dict)
    # E13g only: per-sub-step values of named nodes, empty unless `track_values` is passed.
    # A bucket is m sub-steps and a node crosses from below onset to its ceiling inside one bucket,
    # so the rate at which it approaches that ceiling exists only at this resolution.
    tracked_values: dict[int, list[float]] = field(default_factory=dict)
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
        axis = int(p.get("rho_axis", 0))     # E03d: which spatial axis carries the suppression
        # rho defaults to 1.0 -> every factor is exactly 1.0 and E01's arithmetic stays
        # bit-for-bit identical (asserted by ci/check_no_drift.py).
        if rho == 1.0 or g.pos is None or g.dim == 0 or axis >= g.dim:
            self._innw = [[(u, 1.0) for u in g.inn[v]] for v in range(g.n)]
        else:
            self._innw = [[(u, rho if (g.pos[v][axis] - g.pos[u][axis]) < -1e-12 else 1.0)
                          for u in g.inn[v]] for v in range(g.n)]
        self._m = 1
        x0 = [0.0] * g.n
        x0[self._src] = min(1.0, float(p.get("perturbation", 1.0)))
        st = CascadeState(x={i: v for i, v in enumerate(x0)},
                          onset={i: (0.0 if i == self._src else None) for i in range(g.n)},
                          act={i: (0.0 if i == self._src else None) for i in range(g.n)},
                          t=0.0, hist=HistRing(g.n, None, [list(x0)]))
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
        """Advance one DELTA. dt is the delay unit; m splits it into sub-steps.

        integrator="euler" (default) reproduces every issued receipt bit-for-bit.
        integrator="heun" adds a corrector so the arrival-time statistic becomes second order
        in ds for ~2x the arithmetic - E03d needed that because a first-order scheme needs
        m>=64 to satisfy the same numeric precondition, which is ~1 h per cell at T=20.
        """
        g, p = self.graph, self.p
        lam, w = float(p["lambda_leak"]), float(p["coupling_w"])
        theta, eps_on = float(p["theta"]), float(p.get("epsilon_onset", 1e-6))
        noise = float(p.get("noise_xi", 0.0))
        m = max(1, int(p.get("m_substeps", 1)))
        self._m = m
        ds = dt / m
        self._slack = 2.0 * ds            # sub-grid slack admitted by the cone criterion
        keep = m + 1 + HIST_WINDOW_MARGIN
        # Adopt whatever the state arrived with: a legacy pickle or a hand-built CascadeState still
        # carries a list, and the ring must be substitutable for it without a migration step.
        if not isinstance(state.hist, HistRing):
            state.hist = HistRing.from_rows(state.hist, g.n)
        if state.hist.capacity != keep:
            state.hist.set_capacity(keep)
        broken = p.get("variant") == "inplace_broken"
        pin = p.get("drive", "persistent") == "persistent"
        heun = (not broken) and str(p.get("integrator", "euler")).lower() == "heun"
        linear = bool(p.get("linear", False))
        rng = Random(int(p.get("seed", 0)) * 1000003 + int(state.t * m))
        src, inn = self._src, g.inn
        inj = min(1.0, float(p.get("perturbation", 1.0))) if pin else None

        def rate(vals, lagged):
            out = {}
            for v in self._order:
                if v == src:
                    continue
                xv = vals[v]
                s = 0.0
                for u, f in self._innw[v]:
                    s += f * (vals[u] if broken else lagged[u])
                # LINEAR (E05): with self-saturation removed the rule becomes exactly
                # dx/dt = w * sum(f x_lag) - lam x, i.e. the pulled-front limit that the epsilon
                # onset is supposed to live in. Off by default so every committed number (E01-E04,
                # E03d/e) is bit-identical; ci/check_no_drift.py enforces that.
                out[v] = (w * s - lam * xv) if linear else w * s * (1.0 - xv) - lam * xv
            return out

        def clamp(x):
            return 0.0 if x < 0.0 else (1.0 if x > 1.0 else x)

        # E09 probe: per-node weighted incoming sum w*sum(f*x_lag) for a *named* subset of nodes.
        # Empty by default, so nothing changes for E01-E08; ci/check_no_drift.py and
        # test_track_inputs_is_default_off prove the default-off claim.
        track_nodes = set(int(v) for v in p.get("track_inputs") or ())
        # Accumulate on the state, not in a local: step() is called once per bucket and a local dict
        # would reset every call, leaving only the final bucket's samples (16 instead of 224) - the
        # first version of this probe did exactly that and the series-length test caught it.
        if track_nodes:
            for v in sorted(track_nodes):
                state.tracked_inputs.setdefault(v, [])

        # E13g probe: the value of named nodes at every sub-step. Same default-off contract as
        # track_inputs (nothing reaches state.x, hist, onset or act), because the claim it serves is
        # about a rate that only exists between two bucket ends.
        track_vals = tuple(sorted(set(int(v) for v in p.get("track_values") or ())))
        if track_vals:
            for v in track_vals:
                state.tracked_values.setdefault(v, [])

        t_prev = state.t                       # clock before this substep; t_act is recorded at
                                               # t_prev + ds, so the probe must compare against that
        for _ in range(m):
            # the retarded snapshot sits at index len-1-m; (len-m) would be a delay of
            # DELTA-ds, which for m=1 degenerates to instantaneous coupling
            lag = state.hist[max(0, len(state.hist) - 1 - m)]
            if track_nodes:
                for v in track_nodes:
                    a_v = 0.0
                    for u, fu in self._innw[v]:
                        a_v += fu * lag[u]
                    state.tracked_inputs[v].append(w * a_v)
            d1 = rate(state.x, lag)
            cur = dict(state.x)
            for v, dv in d1.items():
                nv = state.x[v] + ds * dv
                if noise:
                    nv += ds * noise * (rng.random() - 0.5)
                cur[v] = clamp(nv)
            if heun:
                d2 = rate(cur, lag)
                for v, dv in d2.items():
                    cur[v] = clamp(0.5 * (state.x[v] + cur[v] + ds * dv))
            if inj is not None:
                cur[src] = inj
            state.x = cur
            t_prev = state.t
            state.t = round(state.t + ds, 12)
            # The ring drops the oldest row when it is full, i.e. exactly the `del hist[:k]` the
            # list needed - but without re-shifting 75k references per sub-step.
            state.hist.append([cur[i] for i in range(g.n)])
            if track_vals:
                for v in track_vals:
                    state.tracked_values[v].append(cur[v])
            # onset/act are recorded after the whole sub-step so the light-cone bookkeeping
            # matches the frozen convention (one edge per DELTA, measured on snapshots)
            for v, xv in cur.items():
                if v == src:
                    continue
                if state.onset.get(v) is None and xv > eps_on:
                    state.onset[v] = state.t
                    if math.isfinite(self._ddist[v]):
                        state.max_hop_jump = max(state.max_hop_jump,
                                                 (self._ddist[v] - 1.0) - state.t)
                if state.act.get(v) is None and xv >= theta:
                    state.act[v] = state.t
        if track_nodes:
            state.tracked_inputs = {v: [round(x, 12) for x in seq]
                                     for v, seq in state.tracked_inputs.items()}
        if track_vals:
            state.tracked_values = {v: [round(x, 12) for x in seq]
                                     for v, seq in state.tracked_values.items()}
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
        # E03d: fronts are measured per spatial axis so a rotation of the suppressed axis can be
        # detected. Axis 0 keeps the legacy key names so E03/E03b/E03c numbers stay comparable.
        axes = list(p.get("measure_axes") or range(1 if g.dim == 0 else min(g.dim, 2)) or [0])
        proj: dict[int, list[float]] = {}
        for ax in axes:
            if g.pos is None or ax >= g.dim:
                proj[ax] = [float(g.layers[v] - g.layers[self._src]) for v in range(g.n)]
            else:
                per = (g.period[ax] if (g.period and ax < len(g.period)) else None)
                col = []
                for v in range(g.n):
                    d = g.pos[v][ax] - g.pos[self._src][ax]
                    if per:                    # shortest signed displacement on a ring
                        d = (d + per / 2.0) % per - per / 2.0
                    col.append(d)
                proj[ax] = col

        field = state.act if p.get("front_key", "act") == "act" else state.onset

        def extremal(t, sign, src_field=None, ax=None):
            fld = src_field if src_field is not None else field
            pv_axis = proj[ax if ax is not None else axes[0]]
            best = None
            for v, a in fld.items():
                if a is None or v == self._src:
                    continue
                pv = sign * pv_axis[v]
                if pv <= 1e-12:
                    continue
                if a <= t + 1e-12:
                    best = pv if best is None else max(best, pv)
            return best

        def slope(sign, fld=None, ax=None):
            pts = []
            for i in range(k + 1):
                t = lo + (hi - lo) * i / k
                r = extremal(t, sign, fld, ax)
                if r:
                    pts.append((t, r))
            return _ols(pts)

        def ratio(ax):
            a_p, a_m = slope(1.0, None, ax), slope(-1.0, None, ax)
            return None if (a_p is None or not a_m) else a_p / a_m

        primary = axes[0]
        vp, vm = slope(1.0, None, primary), slope(-1.0, None, primary)
        sp = slope(1.0, state.onset, primary)          # support front: rides the light cone,
        sm = slope(-1.0, state.onset, primary)          # cone evidence, not anisotropy evidence
        per_axis: dict[str, float | None] = {}
        for ax in axes:
            per_axis[f"v_plus_axis{ax}"] = slope(1.0, None, ax)
            per_axis[f"v_minus_axis{ax}"] = slope(-1.0, None, ax)
            per_axis[f"anisotropy_axis{ax}"] = ratio(ax)
            per_axis[f"v_plus_support_axis{ax}"] = slope(1.0, state.onset, ax)
            per_axis[f"v_minus_support_axis{ax}"] = slope(-1.0, state.onset, ax)

        ancestors = {u for u in range(g.n) if self._ddist[u] == math.inf}
        leak = sum(1 for v, a in state.onset.items()
                    if a is not None and v in ancestors and v != self._src)
        hop_v = self._observables_core(state).get("v_eff")
        return {"rho_axis": float(p.get("rho_axis", 0)),
                "measured_axes": float(len(axes)),
                **per_axis,
                "v_plus": vp, "v_minus": vm,
                "anisotropy": None if (vm in (None, 0) or vp is None) else vp / vm,
                "v_plus_support": sp, "v_minus_support": sm,
                "support_cone_speed": max([x for x in (sp, sm) if x is not None], default=None),
                "upstream_leak": float(leak),
                "cone_slack": None if hop_v is None else 1.0 - hop_v,
                "hop_front_speed": hop_v,
                # legacy aliases kept for one generations' continuity, not for new claims
                **({} if len(axes) < 2 else {
                    "cross_axis_leak": None if (per_axis.get("anisotropy_axis1") is None
                                                 or per_axis.get("anisotropy_axis0") is None)
                    else abs(per_axis["anisotropy_axis1"] - 1.0)})}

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
