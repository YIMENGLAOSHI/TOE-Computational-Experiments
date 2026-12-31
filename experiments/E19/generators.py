"""E19's two families: labels come from the construction, never from a function.

DAG(n): node 0 is the pinned source; every edge points forward, so the graph is acyclic by
construction, whatever the seed does.

CYC(n, k): a backbone chain plus two forward chords, plus one closing edge that returns to the
chain k nodes back. The cycle exists by construction and its length is k by construction. That is
the whole point of this family: E18's label defect cannot happen here, because nothing has to be
inferred -- the runner is told what it built (PREREGISTRATION.md 2).
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0


def _weights(rng, n):
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    return w, lam


def dag_n(seed, n):
    """A random DAG on n nodes with forward edges only. Acyclic by construction."""
    rng = random.Random(seed)
    par = {}
    for v in range(1, n):
        k = min(rng.choice([1, 1, 2, 2, 3]), v)
        par[v] = [(u, round(rng.uniform(0.5, 1.0), 3)) for u in sorted(rng.sample(range(v), k))]
    w, lam = _weights(rng, n)
    return (par, w, lam, {0: SRC_VALUE}), n


def cyc_nk(seed, n, k):
    """A chain 0->...->n-1, two forward chords, and one closing edge of length exactly k."""
    if not (2 <= k <= n - 1):
        raise ValueError("need 2 <= k <= n-1, got n=%d k=%d" % (n, k))
    rng = random.Random(seed)
    par = {v: [(v - 1, round(rng.uniform(0.5, 1.0), 3))] for v in range(1, n)}
    # two forward chords: they keep the graph acyclic and stop the family from being a bare ring
    for _ in range(2):
        u = rng.randrange(0, n - 2)
        v = rng.randrange(u + 2, n)
        par[v].append((u, round(rng.uniform(0.5, 1.0), 3)))
    for v in par:
        par[v] = sorted(par[v])
    # close a cycle over k adjacent backbone nodes, never through the pinned source
    j = rng.randrange(1, n - k + 1)
    head, tail = j + k - 1, j
    par[tail].append((head, round(rng.uniform(0.5, 1.0), 3)))
    for v in par:
        par[v] = sorted(par[v])
    w, lam = _weights(rng, n)
    return (par, w, lam, {0: SRC_VALUE}), n, {"k": k, "back_edge": [head, tail],
                                              "cycle_path": list(range(tail, head + 1)) + [tail]}


SEED_DAG = 19000
SEED_CYC = 29000
SIZES = (12, 24, 48)
K_VALUES = (2, 3, 4, 6)
PER_CELL = 60          # per size, DAG family
PER_CYC_CELL = 5       # per (k, size) combination


def dag_cases():
    for idx, n in enumerate(SIZES):
        for i in range(PER_CELL):
            yield "DAG-%d-%02d" % (idx, i), dag_n(SEED_DAG + 100 * idx + i, n), {"planted": False}


def cyc_cases():
    for k in K_VALUES:
        for idx, n in enumerate(SIZES):
            for i in range(PER_CYC_CELL):
                seed = SEED_CYC + 1000 * k + 10 * idx + i
                net, n_, meta = cyc_nk(seed, n, k)
                yield "CYC-%d-%d-%d" % (k, idx, i), (net, n_), {"planted": True, **meta}
