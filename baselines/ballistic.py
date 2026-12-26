"""Analytic standard baseline (plan 7.3 group E): the graph-theoretic light cone.

For any retarded local update with one delay unit per edge:
  * support(influence at time t)  subset of  reach(src)
  * onset[v] >= directed_dist(src, v) - 1 - slack        (slack = dt/m sub-grid allowance)
  * front radius r(t) <= t + 1 hops, so v_eff <= 1 hop / delay unit
These are the numbers a "new" propagation result must beat or explain. Reporting a
speed above the cone is not a discovery, it is a bug report.
"""

from __future__ import annotations

import math


def cone_onset_lower_bound(dist: float, slack: float) -> float:
    return max(0.0, dist - 1.0 - slack)


def ballistic_front(t: float, max_hops: float) -> float:
    """Ideal ballistic front in hops: r(t) = min(t + 1, max_hops)."""
    return min(t + 1.0, max_hops)


def cone_violations(onsets: dict[int, float | None], ddist: list[float],
                    reach: set[int], src: int, slack: float) -> dict[str, float]:
    """Compare a measured response against the analytic cone, item by item."""
    outside = [v for v, a in onsets.items() if a is not None and v != src and v not in reach]
    early = []
    depth = 0.0
    for v, a in onsets.items():
        if a is None or v == src or not math.isfinite(ddist[v]):
            continue
        lb = cone_onset_lower_bound(ddist[v], slack)
        if a < lb:
            early.append(v)
            depth = max(depth, lb - a)
    n = max(len([a for a in onsets.values() if a is not None]) - 1, 1)
    return {"violation_rate": len(outside) / n,
            "premature_rate": len(early) / n,
            "violation_depth": depth,
            "cone_speed_bound": 1.0}


def budget_equal_baseline(name: str) -> dict[str, float]:
    """Placeholder interface for plan 4.2.2 (same-compute-budget classical baselines).
    Returns Nothing unless a real baseline exists: an unset baseline must not read as a pass."""
    raise NotImplementedError(f"baseline {name!r} not provided - register it in baselines/ or "
                             f"mark the metric INCONCLUSIVE instead of comparing to air")
