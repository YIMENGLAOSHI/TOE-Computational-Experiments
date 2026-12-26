# toe-cx-allow: numpy   (optional spectral fast path; stdlib path always present)
"""E01 observables (plan 7.4). Every estimator is named, with a frozen fit window.

Two *independent* implementations are provided for the spectral dimension:
  ds_eigen : normalised-Laplacian eigenspectrum (numpy fast path)
  ds_walk  : exact distribution propagation, standard library only
They are compared item-by-item; disagreement means the tool is wrong, which is a
quarantine, not a result (plan 十).
"""

from __future__ import annotations

import math
import random
from typing import Sequence

try:                                    # optional fast path, declared in the contract
    import numpy as _np
except Exception:                       # pragma: no cover - environment without numpy
    _np = None


# ---------------------------------------------------------------- light cones
def front_radius(infest: Sequence[tuple[int, float]], t: int, src: int,
                 sdist) -> float | None:
    """Max spatial distance among nodes activated by sweep <= t. sdist(i,j)->float."""
    best = None
    for v, ta in enumerate(infest):
        if ta is not None and ta <= t:
            d = sdist(src, v)
            best = d if best is None else max(best, d)
    return best


def front_speed(infest: Sequence[float | None], src: int, adj: list[list[int]],
                window: tuple[int, int], sdist) -> float | None:
    """OLS slope of front radius vs sweep inside the frozen window (unit: graph hops/sweep)."""
    pts = []
    for t in range(window[0], window[1] + 1):
        r = front_radius(infest, t, src, sdist)
        if r is not None and r > 0:
            pts.append((float(t), r))
    return ols_slope(pts)


def ols_slope(pts: Sequence[tuple[float, float]]) -> float | None:
    n = len(pts)
    if n < 2:
        return None
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    den = sum((p[0] - mx) ** 2 for p in pts)
    return None if den == 0 else sum((p[0] - mx) * (p[1] - my) for p in pts) / den


def relative_spread(vals: Sequence[float]) -> float | None:
    """max|min - 1 across scale levels: the scale-stability statistic for E01-B."""
    v = [x for x in vals if x is not None and x != 0]
    if len(v) < 2:
        return None
    lo, hi = min(v), max(v)
    return abs(hi / lo - 1.0) if lo > 0 else None


def bootstrap_ci(vals: Sequence[float], nb: int = 600, seed: int = 20261225,
                 alpha: float = 0.05) -> tuple[float, float] | None:
    v = [x for x in vals if x is not None]
    if len(v) < 3:
        return None
    rng = random.Random(seed)
    n = len(v)
    means = sorted(sum(rng.choice(v) for _ in range(n)) / n for _ in range(nb))
    return (round(means[int(alpha / 2 * nb)], 6), round(means[int((1 - alpha / 2) * nb) - 1], 6))


# ---------------------------------------------------------------- ball growth
def ball_growth_dim(adj: list[list[int]], sources: Sequence[int],
                    window: tuple[int, int]) -> float | None:
    """d_B from volume growth ln B(r) vs ln r over the frozen r window (graph geodesic)."""
    pts = []
    n = len(adj)
    for s in sources:
        dist = [math.inf] * n
        dist[s] = 0
        q = [s]
        while q:
            nxt = []
            for u in q:
                for v in adj[u]:
                    if dist[v] == math.inf:
                        dist[v] = dist[u] + 1
                        nxt.append(v)
            q = nxt
        rmax = int(max(x for x in dist if x != math.inf)) if any(x != math.inf for x in dist) else 0
        for r in range(window[0], min(window[1], rmax) + 1):
            b = sum(1 for d in dist if d <= r)
            if b > 1 and r > 1:
                pts.append((math.log(r), math.log(b)))
    return ols_slope(pts)


# ---------------------------------------------------------------- spectral dim
def laplacian_spectrum(adj: list[list[int]]):
    """(eigenvalues mu, eigenvectors phi) of I - D^-1/2 A D^-1/2, numpy.

    Returns None when any node is isolated (return probability then degenerate) or when
    numpy is unavailable; callers must record the reason instead of silently passing.
    """
    if _np is None:
        return None
    n = len(adj)
    A = _np.zeros((n, n))
    for u, nb in enumerate(adj):
        for v in nb:
            A[u, v] = 1.0
    deg = A.sum(axis=1)
    if (deg == 0).any():
        return None
    d = _np.sqrt(deg)
    M = A / _np.outer(d, d)
    lam, vec = _np.linalg.eigh(_np.eye(n) - M)
    return [float(x) for x in lam], vec


def normalized_laplacian_eigs(adj: list[list[int]]) -> list[float] | None:
    sp = laplacian_spectrum(adj)
    return None if sp is None else [max(0.0, x) for x in sp[0]]


def return_prob_from_eigs(adj: list[list[int]], ts: Sequence[int], sources: Sequence[int]) -> list[float]:
    """P(t) = sum_k (1-mu_k)^t phi_k(s)^2, degree-weighted over `sources`.

    With L = I - D^-1/2 A D^-1/2 and P_walk = D^-1 A = D^1/2 (I-L) D^-1/2, the diagonal of
    P_walk^t is exactly sum_k (1-mu_k)^t phi_k(s)^2, so this is the *same* quantity the
    stdlib distribution-propagation routine computes - which is what makes the pair an
    independent-implementation cross-check rather than two different estimators.
    """
    sp = laplacian_spectrum(adj)
    if sp is None:
        return []
    eigs, vec = sp
    deg = [len(a) for a in adj]
    tot = float(sum(deg[s] for s in sources))
    if tot == 0:
        return []
    # Lazy walk (P + I)/2 is used on BOTH paths: the simple walk returns only at even
    # times on bipartite graphs, which makes d ln P / d ln t oscillate without being physics.
    out = []
    for t in ts:
        acc = 0.0
        for s in sources:
            pk = 0.0
            for k, mu in enumerate(eigs):
                pk += ((1.0 - 0.5 * mu) ** t) * float(vec[s, k]) ** 2
            acc += deg[s] * max(1e-12, pk)
        out.append(acc / tot)
    return out


def return_prob_walk_stdlib(adj: list[list[int]], ts: Sequence[int],
                            sources: Sequence[int]) -> list[float]:
    """Exact deterministic return-probability proxy, standard library only.

    Propagates the full distribution p_k and reads off the mass at the start nodes.
    Averaged over the given sources with stationary (degree) weights.
    """
    n = len(adj)
    deg = [len(a) for a in adj]
    if any(deg[s] == 0 for s in sources):
        return []
    out = []
    tmax = max(ts)
    per_src = {}
    for s in sources:
        p = [0.0] * n
        p[s] = 1.0
        curve = {}
        for t in range(1, tmax + 1):
            q = [0.5 * x for x in p]                    # laziness: stay with prob 1/2
            for u in range(n):
                pu = p[u]
                if pu == 0.0:
                    continue
                du = deg[u]
                if du == 0:
                    q[u] += pu
                    continue
                for v in adj[u]:
                    q[v] += 0.5 * pu / du
            p = q
            if t in ts:
                curve[t] = p[s]
        per_src[s] = curve
    w = [deg[s] for s in sources]
    tot = float(sum(w))
    for t in ts:
        out.append(max(1e-12, sum(per_src[s].get(t, 0.0) * wi for s, wi in zip(sources, w)) / tot))
    return out


def spectral_dimension(ts: Sequence[int], P: Sequence[float], window: tuple[int, int],
                       min_points: int = 3) -> float | None:
    """d_s = -2 d ln P / d ln t, OLS slope of ln P on ln t inside the frozen window.

    Requires >= min_points: with only two samples the "slope" is an exact interpolation of
    noise and would still report a confident dimension - the failure mode this whole repo
    exists to refuse.
    """
    pts = [(math.log(t), math.log(p)) for t, p in zip(ts, P)
           if window[0] <= t <= window[1] and p > 0 and t > 1]
    if len(pts) < min_points:
        return None
    sl = ols_slope(pts)
    return None if sl is None else -2.0 * sl


# ---------------------------------------------------------------- coarse grain
def block_graph(adj: list[list[int]], blocks: Sequence[int]) -> tuple[list[list[int]], dict[str, float]]:
    """Undirected block (merged-cell) graph. Returns adjacency and the loss stats that
    quantify whether the coarse model stays in the same family (plan 四 粗粒化/RG)."""
    remap: dict[int, int] = {}
    for b in sorted(set(blocks)):
        remap[b] = len(remap)
    k = len(remap)
    sets = [set() for _ in range(k)]
    for i, b in enumerate(blocks):
        sets[remap[b]].add(i)
    cadj: list[set[int]] = [set() for _ in range(k)]
    intra = 0
    for u, nb in enumerate(adj):
        for v in nb:
            a, c = remap[blocks[u]], remap[blocks[v]]
            if a == c:
                intra += 1
            else:
                cadj[a].add(c)
                cadj[c].add(a)
    edges_before = sum(len(a) for a in adj) / 2.0
    edges_after = sum(len(a) for a in cadj) / 2.0
    loss = {
        "nodes_before": float(len(adj)), "nodes_after": float(k),
        "edges_before": edges_before, "edges_after": edges_after,
        "intra_block_edges_absorbed": float(intra / 2.0),
        "edge_retention": round(edges_after / edges_before, 6) if edges_before else None,
    }
    return [sorted(s) for s in cadj], loss
