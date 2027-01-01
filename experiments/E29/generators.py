"""E29's family: a ring planted inside a random DAG, with the ring nodes *not* adjacent.

E23's rings were tidy: chains of rings, each ring contiguous. A stranger's graph is not tidy. Here the
ring nodes are sampled from the interior, the rest of the graph is random forward noise, and the ring
itself may wrap around the source. The truth (which nodes form the ring, and its length) comes from the
construction only.
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0
BASE_SEED = 129000
SIZES = (14, 16)
K_VALUES = (3, 4, 5)
PER_CELL = 4


def planted_ring(n, k, seed, with_ring=True):
    rng = random.Random(seed)
    par = {v: [] for v in range(n)}
    for v in range(1, n):
        c = min(rng.choice([1, 1, 2, 2, 3]), v)
        for u in sorted(rng.sample(range(max(0, v - 4), v), c)):
            par[v].append((u, round(rng.uniform(0.5, 1.0), 3)))
    ring = sorted(rng.sample(range(2, n), k))
    if with_ring:
        for a, b in zip(ring, ring[1:]):
            par[b].append((a, round(rng.uniform(0.5, 1.0), 3)))
        par[ring[0]].append((ring[-1], round(rng.uniform(0.5, 1.0), 3)))   # the closing edge
    for v in par:
        par[v] = sorted(set(par[v]))
    par[0] = []                                                             # pure source
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    meta = {"n": n, "k": k, "ring": ring, "with_ring": with_ring}
    return (par, w, lam, {0: SRC_VALUE}), n, meta


def cases(kind="RING"):
    for n in SIZES:
        for k in K_VALUES:
            for i in range(PER_CELL):
                seed = BASE_SEED + 1000 * n + 100 * k + i
                with_ring = (kind == "RING")
                net, nn, meta = planted_ring(n, k, seed, with_ring)
                yield "%s-%d-%d-%d" % (kind, n, k, i), (net, nn), meta
