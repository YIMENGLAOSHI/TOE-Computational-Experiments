"""E26's family: two cycles that share exactly one hub node (a figure eight).

Every earlier family had vertex-disjoint cycles, so "how big is the largest mutual block" could always be
read as a single cycle length. Here the two cycles meet at the hub, which is where that reading should break.
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0
PAIRS = ((3, 3), (3, 5), (4, 6))
PER = 4
BASE_SEED = 98000


def figure_eight(k1, k2, seed, closed=True):
    """Node 0 pure source -> hub h; h -> A -> h and h -> B -> h, sharing only h.

    closed=False removes both return edges (A_last -> h, B_last -> h): same y node count, acyclic.
    """
    rng = random.Random(seed)
    n = k1 + k2                       # node 0 is the source and is not counted in the cycles
    n = k1 + k2 - 1 + 1              # hub + (k1-1) + (k2-1) nodes + source
    par = {v: [] for v in range(n)}
    hub = 1
    a = list(range(2, 2 + k1 - 1))
    b = list(range(2 + k1 - 1, 2 + k1 - 1 + k2 - 1))
    def edge(u, v):
        par[v].append((u, round(rng.uniform(0.5, 1.0), 3)))
    edge(0, hub)
    edge(hub, a[0])
    for u, v in zip(a, a[1:]):
        edge(u, v)
    edge(hub, b[0])
    for u, v in zip(b, b[1:]):
        edge(u, v)
    if closed:
        edge(a[-1], hub)
        edge(b[-1], hub)
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    meta = {"k1": k1, "k2": k2, "hub": hub, "cycle_a": [hub] + a, "cycle_b": [hub] + b,
            "union": [hub] + a + b, "union_size": k1 + k2 - 1, "n": n, "closed": closed}
    return (par, w, lam, {0: SRC_VALUE}), n, meta


def cases(kind="FIG"):
    for k1, k2 in PAIRS:
        for i in range(PER if kind == "FIG" else 1):
            seed = BASE_SEED + 100 * (k1 + k2) + i
            net, n, meta = figure_eight(k1, k2, seed, closed=(kind == "FIG"))
            yield "%s-%d%d-%d" % (kind, k1, k2, i), (net, n), meta
