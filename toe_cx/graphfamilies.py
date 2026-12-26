"""E01 graph families A-E (plan 7.3). Deterministic given a seed.

Naming discipline (plan 2.1 / 四): these are *causal* DAGs. A CDSI cable-net graph is not
a causal set and must never be passed in as one - the two share only the word "graph".

Two orderings per node, deliberately separated:
  rank   - strict topological index; every edge goes rank-up (guarantees acyclicity)
  layers - coarse causal bucket; the model transmits influence across one edge per bucket
Every family is built with the same bucket count ~ n**(1/(dim+1)) so families are compared
at equal causal resolution instead of equal node bookkeeping.

family             construction                                        tests
lattice_dag_d{d}   Z^d (torus, MIC) x buckets, Chebyshev cone edges    deterministic geometric cone
random_layered     random bipartite links between buckets              just graph randomness?
sprinkling_d{d}    Poisson points, cover relation of causal order      continuum-approximation candidate
degree_preserving  bucket-preserving edge-swap MCMC, same degrees      geometry vs degree profile
empty / shuffled   no links / random forward links, same count         null models
"""

from __future__ import annotations

import math
from collections import Counter
from itertools import product
from random import Random
from typing import Callable


class DAG:
    """Finite DAG with a strict topological `rank` and a coarse causal `layer`."""

    __slots__ = ("n", "rank", "layers", "pos", "out", "inn", "edges", "dim", "_und",
                 "period", "note")

    def __init__(self, n: int, rank: list[int], layers: list[int] | None = None,
                 pos: list[tuple[float, ...]] | None = None, dim: int = 1):
        self.n = n
        self.rank = rank
        self.layers = layers if layers is not None else list(rank)
        self.pos = pos
        self.out: list[list[int]] = [[] for _ in range(n)]
        self.inn: list[list[int]] = [[] for _ in range(n)]
        self.edges: list[tuple[int, int]] = []
        self.dim = dim
        #: provenance remark for transforms (e.g. "sign census held fixed"), so a receipt can
        #: state WHICH rewire produced a null instead of trusting the caller's label.
        self.note: str | None = None
        #: period of the embedding per spatial direction (None = not periodic). Needed because
        #: a torus has no global "left/right": the projection must be wrap-aware.
        self.period: list[float | None] = [None] * max(1, dim)

    def add_edge(self, u: int, v: int) -> None:
        if not self.rank[v] > self.rank[u]:
            raise ValueError(f"edge {u}->{v} is not rank-forward: the graph would need a cycle")
        if self.layers[v] < self.layers[u]:
            raise ValueError(f"edge {u}->{v} goes backward in causal buckets")
        self.out[u].append(v)
        self.inn[v].append(u)
        self.edges.append((u, v))

    def finalize(self) -> "DAG":
        self.edges = sorted(set(self.edges))
        self.out = [sorted(set(a)) for a in self.out]
        self.inn = [sorted(set(a)) for a in self.inn]
        self._und = self.undirected_adj()
        return self

    # ---------------- structural diagnostics (inputs to the cone / dimension tests)
    def is_acyclic(self) -> bool:
        """Kahn sweep over the true edges. rank-forwardness implies acyclicity, so a
        False here means the generator or an adapter broke the invariant."""
        indeg = [len(a) for a in self.inn]
        stack = [i for i, d in enumerate(indeg) if d == 0]
        seen = 0
        while stack:
            u = stack.pop()
            seen += 1
            for v in self.out[u]:
                indeg[v] -= 1
                if indeg[v] == 0:
                    stack.append(v)
        return seen == self.n

    def reach(self, src: int) -> set[int]:
        seen: set[int] = set()
        stack = [src]
        while stack:
            for v in self.out[stack.pop()]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        return seen

    def directed_dist(self, src: int) -> list[float]:
        """Shortest directed hop distance from src (inf == unreachable)."""
        d = [math.inf] * self.n
        d[src] = 0
        for u in sorted(range(self.n), key=lambda i: self.rank[i]):
            if d[u] == math.inf:
                continue
            for v in self.out[u]:
                if d[u] + 1 < d[v]:
                    d[v] = d[u] + 1
        return d

    def undirected_adj(self) -> list[list[int]]:
        adj: list[set[int]] = [set() for _ in range(self.n)]
        for u, v in self.edges:
            adj[u].add(v)
            adj[v].add(u)
        return [sorted(a) for a in adj]

    def hops_from(self, src: int) -> list[float]:
        """Undirected geodesic hop distance: the radius measure used by both the front
        and the ball-growth dimension, so the two estimators share one metric."""
        adj = getattr(self, "_und", None) or self.undirected_adj()
        d = [math.inf] * self.n
        d[src] = 0
        q = [src]
        while q:
            nxt = []
            for u in q:
                for v in adj[u]:
                    if d[v] == math.inf:
                        d[v] = d[u] + 1
                        nxt.append(v)
            q = nxt
        return d

    def embedding_dist(self, i: int, j: int) -> float:
        if self.pos is None or self.dim == 0:
            return float(abs(self.rank[i] - self.rank[j]))
        return math.sqrt(sum((a - b) ** 2 for a, b in zip(self.pos[i][:self.dim],
                                                          self.pos[j][:self.dim])))

    def n_buckets(self) -> int:
        return len(set(self.layers))

    def bucket_nodes(self) -> dict[int, list[int]]:
        out: dict[int, list[int]] = {}
        for i, b in enumerate(self.layers):
            out.setdefault(b, []).append(i)
        return out

    def summary(self) -> dict[str, float]:
        return {"n": self.n, "edges": len(self.edges), "buckets": self.n_buckets(),
                "mean_degree": round(2.0 * len(self.edges) / self.n, 4) if self.n else 0.0,
                "acyclic": self.is_acyclic(), "dim": self.dim}


def bucket_count(n: int, dim: int) -> int:
    """Frozen resolution rule: one lattice spacing per spatial direction, so a family with
    dim spatial directions gets n**(1/(dim+1)) buckets."""
    return max(3, round(n ** (1.0 / (dim + 1))))


# ---------------------------------------------------------------- family A
def lattice_dag_open(spatial_dim: int = 1, n_total: int = 64,
                     extent: int | None = None, n_buckets: int | None = None) -> DAG:
    """Same cone construction as lattice_dag but with OPEN boundaries (no MIC wrap).

    E03 needs it: a signed directional front is not definable on a ring, because a signal that
    travels right and comes back around the far side enters the "left" projection half. Using
    the periodic family for anisotropy would measure wrap-around, not direction (rev4)."""
    if spatial_dim < 1:
        raise ValueError("spatial_dim must be >= 1")
    ext = extent or max(2, round(n_total ** (1.0 / (spatial_dim + 1))))
    L = n_buckets or max(3, round(n_total ** (1.0 / (spatial_dim + 1))))
    sites = list(product(range(ext), repeat=spatial_dim))
    idx = {s: k for k, s in enumerate(sites)}
    rank, layers, pos = [], [], []
    for t in range(L):
        for a, s in enumerate(sites):
            rank.append(t * len(sites) + a)
            layers.append(t)
            pos.append(tuple(float(x) for x in s))
    g = DAG(len(sites) * L, rank, layers, pos, spatial_dim)      # period stays None
    for t in range(L - 1):
        for a, s in enumerate(sites):
            u = t * len(sites) + a
            for delta in product((0, 1, -1), repeat=spatial_dim):
                nb = tuple(s[k] + delta[k] for k in range(spatial_dim))
                if any(c < 0 or c >= ext for c in nb):
                    continue                                     # open edge: simply absent
                g.add_edge(u, (t + 1) * len(sites) + idx[nb])
    return g.finalize()


def lattice_dag(spatial_dim: int = 1, n_total: int = 64, extent: int | None = None,
                n_buckets: int | None = None) -> DAG:
    """Z^d with periodic (MIC) boundary layered in causal buckets; cone edges
    (i,b)->(j,b+1) for Chebyshev-nearest neighbours including the vertical one."""
    if spatial_dim < 1:
        raise ValueError("spatial_dim must be >= 1 for a lattice DAG")
    ext = extent or max(2, round(n_total ** (1.0 / (spatial_dim + 1))))
    L = n_buckets or max(3, round(n_total ** (1.0 / (spatial_dim + 1))))
    sites = list(product(range(ext), repeat=spatial_dim))
    idx = {s: k for k, s in enumerate(sites)}
    rank, layers, pos = [], [], []
    for t in range(L):
        for a, s in enumerate(sites):
            rank.append(t * len(sites) + a)
            layers.append(t)
            pos.append(tuple(float(x) for x in s))
    g = DAG(len(sites) * L, rank, layers, pos, spatial_dim)
    g.period = [float(ext)] * spatial_dim          # MIC torus: wrap-aware projections
    for t in range(L - 1):
        for a, s in enumerate(sites):
            u = t * len(sites) + a
            for delta in product((0, 1, -1), repeat=spatial_dim):
                nb = tuple((s[k] + delta[k]) % ext for k in range(spatial_dim))
                g.add_edge(u, (t + 1) * len(sites) + idx[nb])
    return g.finalize()


# ---------------------------------------------------------------- family B
def random_layered_dag(n_total: int, edge_prob: float = 0.12, seed: int = 0) -> DAG:
    rng = Random(seed)
    L = bucket_count(n_total, 1)
    layers = [min(L - 1, i * L // n_total) for i in range(n_total)]
    g = DAG(n_total, list(range(n_total)), layers, [(float(i % n_total),) for i in range(n_total)], dim=0)
    by: dict[int, list[int]] = {}
    for i, b in enumerate(layers):
        by.setdefault(b, []).append(i)
    for b in range(L - 1):
        for u in by.get(b, []):
            for v in by.get(b + 1, []):
                if rng.random() < edge_prob:
                    g.add_edge(u, v)
    return g.finalize()


# ---------------------------------------------------------------- family C
def poisson_sprinkling(n_total: int, dim: int = 1, seed: int = 0, volume: float = 1.0) -> DAG:
    """Poisson sprinkling in [0,V]^dim x [0,T]; edges = cover relation of the causal order
    (spatial distance <= dt) after removing two-step shortcuts. dim=1 is the 1+1 Minkowski
    causal-set toy that d_s flow studies normally start from."""
    rng = Random(seed)
    L = bucket_count(n_total, dim)
    T = volume * L
    pts = [tuple(rng.uniform(0, volume) for _ in range(dim)) + (rng.uniform(0, T),)
           for _ in range(n_total)]
    pts.sort(key=lambda p: p[dim])
    tc = [p[dim] for p in pts]
    nbr: list[set[int]] = [set() for _ in range(n_total)]
    cand: list[tuple[int, int]] = []
    for u in range(n_total):
        for v in range(u + 1, n_total):
            dt = tc[v] - tc[u]
            if dt <= 0:
                continue
            dx2 = sum((pts[u][k] - pts[v][k]) ** 2 for k in range(dim))
            if dx2 <= dt * dt * (1 + 1e-12):
                cand.append((u, v))
                nbr[u].add(v)
    keep = set(cand)
    for u, v in cand:
        if any(v in nbr[w] for w in nbr[u] if w != v):
            keep.discard((u, v))
    layers = [min(L - 1, int(tc[i] / T * L)) for i in range(n_total)]
    g = DAG(n_total, list(range(n_total)), layers, pts, dim)
    for u, v in sorted(keep):
        if layers[v] < layers[u]:
            continue            # intra-bucket link: dropped, recorded by the caller's summary
        g.add_edge(u, v)
    return g.finalize()


# ---------------------------------------------------------------- family D
def degree_preserving_rewire(g: DAG, seed: int = 0, sweeps: int = 40) -> DAG:
    """Edge-swap MCMC preserving every node's in/out degree, restricted to rank-forward and
    bucket-forward pairs. Destroys geometric locality, keeps the degree profile (plan 7.3-D).

    O(sweeps * E) with an index list kept in sync with the edge set - a per-sweep sort turns
    this into a quadratic wall and tempts people to shrink the chain below mixing."""
    rng = Random(seed)
    present = set(g.edges)
    if len(present) < 2:
        return g
    lst = sorted(present)
    n_e = len(lst)
    for _ in range(sweeps * n_e):
        i, j = rng.randrange(n_e), rng.randrange(n_e)
        if i == j:
            continue
        (u1, v1), (u2, v2) = lst[i], lst[j]
        if u1 == u2 or v1 == v2 or u1 == v2 or u2 == v1:
            continue
        if not (g.rank[v2] > g.rank[u1] and g.rank[v1] > g.rank[u2]
                and g.layers[v2] >= g.layers[u1] and g.layers[v1] >= g.layers[u2]):
            continue
        a, b = (u1, v2), (u2, v1)
        if a in present or b in present:
            continue
        present.discard((u1, v1)); present.discard((u2, v2))
        present.add(a); present.add(b)
        lst[i], lst[j] = a, b
    out = DAG(g.n, list(g.rank), list(g.layers), list(g.pos) if g.pos else None, g.dim)
    for u, v in sorted(present):
        out.add_edge(u, v)
    return out.finalize()


# ---------------------------------------------------------------- family E
def empty_graph(g: DAG) -> DAG:
    return DAG(g.n, list(g.rank), list(g.layers), list(g.pos) if g.pos else None, g.dim).finalize()


def shuffled_links(g: DAG, seed: int = 0) -> DAG:
    """Same node set, same number of links, links re-drawn among forward-compatible pairs.
    Keeps bucket counts and density, destroys which node influences which."""
    rng = Random(seed)
    pool = [(u, v) for u in range(g.n) for v in range(g.n)
            if g.rank[v] > g.rank[u] and 0 < g.layers[v] - g.layers[u] <= 2]
    if len(pool) < len(g.edges):
        return g
    rng.shuffle(pool)
    out = DAG(g.n, list(g.rank), list(g.layers), list(g.pos) if g.pos else None, g.dim)
    used_out: dict[int, int] = {}
    for u, v in pool:
        if len(out.edges) >= len(g.edges):
            break
        if (u, v) in out.edges or used_out.get(u, 0) >= max(1, len(g.out[u])):
            continue
        used_out[u] = used_out.get(u, 0) + 1
        out.add_edge(u, v)
    return out.finalize()


# ---------------------------------------------------------------- registry
FAMILIES: dict[str, Callable[..., DAG]] = {}


def _register(name: str):
    def deco(fn):
        FAMILIES[name] = fn
        return fn
    return deco


@_register("lattice_dag_d1")
def _f_lat1(n: int, seed: int = 0, **kw) -> DAG:
    return lattice_dag(1, n)


@_register("lattice_dag_d2")
def _f_lat2(n: int, seed: int = 0, **kw) -> DAG:
    return lattice_dag(2, n)


@_register("lattice_dag_d3")
def _f_lat3(n: int, seed: int = 0, **kw) -> DAG:
    return lattice_dag(3, n)


@_register("lattice_open_d1")
def _f_op1(n: int, seed: int = 0, **kw) -> DAG:
    return lattice_dag_open(1, n)


@_register("lattice_open_d2")
def _f_op2(n: int, seed: int = 0, **kw) -> DAG:
    return lattice_dag_open(2, n)


@_register("random_layered")
def _f_rand(n: int, seed: int = 0, **kw) -> DAG:
    return random_layered_dag(n, kw.get("edge_prob", 0.12), seed)


@_register("sprinkling_d1")
def _f_sp1(n: int, seed: int = 0, **kw) -> DAG:
    return poisson_sprinkling(n, 1, seed)


@_register("sprinkling_d2")
def _f_sp2(n: int, seed: int = 0, **kw) -> DAG:
    return poisson_sprinkling(n, 2, seed)


def sign_preserving_rewire(g: DAG, seed: int = 0, sweeps: int = 60) -> DAG:
    """Degree-preserving edge swaps that ALSO hold the signed-displacement multiset fixed.

    Why this exists (E03b): plain degree_preserving_rewire lets a swap turn a left-moving bar
    into a right-moving one, so the null's directional flux changes together with its
    arrangement. Then 'A did not return to 1' cannot be attributed to the planted geometry -
    the null moves on a different axis than the model. This variant accepts a swap only when
    the counts of (dx<0, dx=0, dx>0) edges are exactly unchanged, i.e. it randomises WHERE the
    directed structure sits while holding both the degree profile and the direction census
    fixed. A remains non-neutral here would mean the census, not the arrangement, carries it.

    Requires g.pos; falls back to plain rewire (with a recorded note) when absent."""
    if not g.pos or g.dim == 0:
        out = degree_preserving_rewire(g, seed=seed, sweeps=sweeps)
        g.note = "sign census unavailable (no embedding): fell back to degree-only rewire"
        return out
    rng = Random(seed)

    def sig(u, v):
        d = g.pos[v][0] - g.pos[u][0]
        return -1 if d < -1e-12 else (1 if d > 1e-12 else 0)

    present = set(g.edges)
    if len(present) < 2:
        return g
    census = Counter(sig(u, v) for u, v in present)
    lst = sorted(present)
    n_e = len(lst)
    accepted = 0
    for _ in range(sweeps * n_e):
        i, j = rng.randrange(n_e), rng.randrange(n_e)
        if i == j:
            continue
        (u1, v1), (u2, v2) = lst[i], lst[j]
        a, b = (u1, v2), (u2, v1)
        if u1 == u2 or v1 == v2 or u1 == v2 or u2 == v1:
            continue
        if not (g.rank[v2] > g.rank[u1] and g.rank[v1] > g.rank[u2]
                and g.layers[v2] >= g.layers[u1] and g.layers[v1] >= g.layers[u2]):
            continue
        if a in present or b in present:
            continue
        before = Counter((sig(u1, v1), sig(u2, v2)))
        after = Counter((sig(*a), sig(*b)))
        if before != after:                       # direction census must be untouched
            continue
        present -= {(u1, v1), (u2, v2)}
        present |= {a, b}
        lst[i], lst[j] = a, b
        accepted += 1
    out = DAG(g.n, list(g.rank), list(g.layers), list(g.pos) if g.pos else None, g.dim)
    out.period = list(g.period) if g.period else [None] * max(1, g.dim)
    for u, v in sorted(present):
        out.add_edge(u, v)
    out = out.finalize()
    assert Counter(sig(u, v) for u, v in out.edges) == census, "sign census drifted"
    out.note = f"sign-census held fixed; {accepted} accepted swaps"
    return out


def local_sign_preserving_rewire(g: "DAG", seed: int = 0, swap_fraction: float = 0.1,
                                 radius: float | None = None, max_tries_factor: int = 200):
    """E03c null: perturb the ARRANGEMENT locally, holding degree sequence, the
    {dx<0, dx=0, dx=1} sign census, and percolation.

    Why a second rewire exists: the global sign_preserving_rewire is unbiased but destroys the
    connected lattice, so at rho=0.35 it sustains NO front (v+=v-=0) and the anisotropy ratio
    is undefined there - E03b therefore had to report INCONCLUSIVE, and that failure mode was
    recorded in its pre-registration section 8 (iii). Restricting swaps to spatial neighbours
    keeps a locally ordered medium (so transport survives) while the long-range arrangement -
    the thing the planted anisotropy acts on - is scrambled.

    swap_fraction ~ fraction of bars relocated; radius ~ half-width of the allowed displacement
    in embedding units (default: one bucket step, the finest possible non-trivial scramble).
    """
    if not g.pos or g.dim == 0:
        raise ValueError("local rewire needs an embedding (g.pos, g.dim)")
    rng = Random(seed)
    xs = sorted({p0[0] for p0 in g.pos})
    h = (xs[1] - xs[0]) if len(xs) > 1 else 1.0          # embedding grid step
    span = (xs[-1] - xs[0]) + h                          # extent of the embedding axis
    per = g.period[0] if (g.period and g.period[0]) else span

    def sig(u, v):
        d = g.pos[v][0] - g.pos[u][0]
        return -1 if d < -1e-12 else (1 if d > 1e-12 else 0)

    periodic = bool(g.period and g.period[0])

    def xdist(u, v):
        """Spatial displacement used for the locality bound.

        Wrapped shortest distance is ONLY meaningful on a periodic embedding. On an open
        lattice (period=None) wrapping made a bar spanning the whole sheet look local - the
        test caught a 39-site 'local' bar. Non-local swaps silently destroy percolation, which
        is precisely the E03b failure mode this null exists to avoid."""
        d = g.pos[v][0] - g.pos[u][0]
        if periodic:
            return abs((d + per / 2) % per - per / 2)
        return abs(d)

    # default locality: one spatial site per causal bucket -> swaps stay geometrically local,
    # so the medium keeps its connected, ordered character (that is the whole point of E03c)
    half = radius if radius is not None else max(h, per / max(g.n_buckets(), 1))
    present = set(g.edges)
    census0 = Counter(sig(u, v) for u, v in present)
    n_swap = max(1, int(round(swap_fraction * len(present))))
    moved, tries, i = 0, 0, 0
    lst = sorted(present)
    while moved < 2 * n_swap and tries < max_tries_factor * max(len(present), 1):
        tries += 1
        i = rng.randrange(len(lst))
        j = rng.randrange(len(lst))
        (u1, v1), (u2, v2) = lst[i], lst[j]
        if u1 == u2 or v1 == v2 or u1 == v2 or u2 == v1:
            continue
        a, b = (u1, v2), (u2, v1)
        if a in present or b in present:
            continue
        if not (g.rank[v2] > g.rank[u1] and g.rank[v1] > g.rank[u2]
                 and g.layers[v2] >= g.layers[u1] and g.layers[v1] >= g.layers[u2]):
            continue
        # locality: each new endpoint pair must stay within half of a bucket step
        if xdist(u1, v2) > half + 1e-9 or xdist(u2, v1) > half + 1e-9:
            continue
        if Counter((sig(*a), sig(*b))) != Counter((sig(u1, v1), sig(u2, v2))):
            continue
        present -= {(u1, v1), (u2, v2)}
        present |= {a, b}
        # keep the index list in sync with the set: leaving lst[j] stale would later remove an
        # edge that no longer exists, silently changing the bar count (caught by the assert)
        lst[i], lst[j] = a, b
        moved += 2
    out = DAG(g.n, list(g.rank), list(g.layers), list(g.pos), g.dim)
    out.period = list(g.period)
    for u, v in sorted(present):
        out.add_edge(u, v)
    out = out.finalize()
    assert Counter(sig(u, v) for u, v in out.edges) == census0, "sign census drifted"
    out.note = (f"local sign-preserving rewire: fraction={swap_fraction} radius={half:.3g} "
                 f"moved={moved} tries={tries}")
    return out


def with_transform(family: str, n: int, seed: int, kind: str, **kw) -> DAG:
    """Null-model variants (family B/D/E of plan 7.3) built on top of a base graph."""
    g = build(family, n, seed, **kw)
    if kind == "empty":
        return empty_graph(g)
    if kind == "degree_preserving":
        return degree_preserving_rewire(g, seed=seed)
    if kind == "sign_preserving":
        return sign_preserving_rewire(g, seed=seed)
    if kind.startswith("local_sign"):
        frac = float(kind.split(":")[1]) if ":" in kind else 0.1
        return local_sign_preserving_rewire(g, seed=seed, swap_fraction=frac)
    if kind == "shuffled_links":
        return shuffled_links(g, seed=seed)
    raise KeyError(f"unknown transform {kind!r}")


def build(family: str, n: int, seed: int, **kw) -> DAG:
    if family not in FAMILIES:
        raise KeyError(f"unknown family {family!r}; available: {sorted(FAMILIES)}")
    return FAMILIES[family](n=n, seed=seed, **kw)
