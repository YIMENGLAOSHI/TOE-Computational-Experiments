"""E22's out-of-sample family: an L x L torus grid whose rows wrap, so each row is a cycle of length L.

Nothing here is shared with E16/E19's generators (chain + one back edge) or with
toe_cx.graphfamilies (causal DAGs with a strict rank). The cycle structure is a property of the
construction and the protocol reads it off, not into, the data.
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0


def _weights(rng, n):
    return ({v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)},
            {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)})


def grid_ring(L, seed, closed=True):
    """Rows wrap (each row is an L-cycle); columns only go down, so rows never meet again.

    closed=False drops the row wrap edges: the same grid, acyclic, same node count.
    """
    rng = random.Random(seed)
    n = L * L
    par = {v: [] for v in range(n)}
    for i in range(L):
        for j in range(L):
            v = i * L + j
            if closed:
                par[i * L + (j + 1) % L].append((v, round(rng.uniform(0.5, 1.0), 3)))
            elif j + 1 < L:
                par[i * L + j + 1].append((v, round(rng.uniform(0.5, 1.0), 3)))
            if i + 1 < L:
                par[(i + 1) * L + j].append((v, round(rng.uniform(0.5, 1.0), 3)))
    for v in par:
        par[v] = sorted(par[v])
        if v == 0:
            par[v] = []          # node 0 is the pinned source: nothing can drive it
    w, lam = _weights(rng, n)
    meta = {"L": L, "n": n, "closed": closed,
            "row_cycles": [list(range(i * L, i * L + L)) for i in range(1, L)],
            "row0_nodes": list(range(0, L)),
            "open_row0_nodes": list(range(1, L))}
    return (par, w, lam, {0: SRC_VALUE}), n, meta


SEEDS = {"RING": 59100, "OPEN": 69100}
L_VALUES = (4, 5, 6)
PER_CELL = 4


def cases(kind="RING"):
    for L in L_VALUES:
        for i in range(PER_CELL):
            seed = SEEDS[kind] + 100 * L + i
            net, n, meta = grid_ring(L, seed, closed=(kind == "RING"))
            yield "%s-%d-%d" % (kind, L, i), (net, n), meta
