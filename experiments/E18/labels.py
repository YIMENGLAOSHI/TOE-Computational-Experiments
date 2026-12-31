"""The label function the loop families should have used: are there nodes on a closed cycle?

Why this file exists. `experiments/E16/run_e16.py::cycle_nodes` walks *parents* from the back edge's
head and returns every node it can reach that way -- that is the **ancestor set** of the head, not
the set of nodes on a cycle. For a genuine back edge it is over-inclusive; worse, `loop_graph` never
checked that a back edge closes anything, so some of its "LOOP1"/"LOOP2" graphs contain **no cycle at
all**. Measured on E18's seeds: 7 of 12 LOOP1 graphs and 2 of 12 LOOP2 graphs are acyclic.

E16's ledgers are frozen evidence and are left exactly as they are. This module supplies the correct
label so the re-score in `reports/E18_receipts.md` can be recomputed by anyone, and
`tests/test_e18_labels.py` pins both facts: this function agrees with a brute-force reachability
check, and E16's function does not.
"""
from __future__ import annotations

import sys
from typing import Mapping


def _edges(par: Mapping, n: int) -> dict:
    adj = {v: [] for v in range(n)}
    for v, ps in par.items():
        for u, _f in ps:
            adj[u].append(v)
    return adj


def sccs(par: Mapping, n: int) -> list:
    """Tarjan, iterative: strongly connected components with more than one node."""
    adj = _edges(par, n)
    idx, low = {}, {}
    on_stack, stack, out = set(), [], []
    counter = [0]

    for root in range(n):
        if root in idx:
            continue
        work = [(root, 0)]
        while work:
            u, i = work[-1]
            if i == 0:
                idx[u] = low[u] = counter[0]
                counter[0] += 1
                stack.append(u)
                on_stack.add(u)
            recurse = False
            for j in range(i, len(adj[u])):
                v = adj[u][j]
                if v not in idx:
                    work[-1] = (u, j + 1)
                    work.append((v, 0))
                    recurse = True
                    break
                if v in on_stack:
                    low[u] = min(low[u], idx[v])
            if recurse:
                continue
            if low[u] == idx[u]:
                comp = []
                while True:
                    w = stack.pop()
                    on_stack.discard(w)
                    comp.append(w)
                    if w == u:
                        break
                if len(comp) > 1:
                    out.append(sorted(comp))
            work.pop()
            if work:
                p = work[-1][0]
                low[p] = min(low[p], low[u])
    return sorted(out)


def true_cycles(par: Mapping, n: int) -> list:
    """Every multi-node strongly connected component, i.e. every set of nodes on a closed cycle."""
    return sccs(par, n)


def has_cycle(par: Mapping, n: int) -> bool:
    return bool(sccs(par, n))


def reachable(par: Mapping, n: int, start: int) -> set:
    """Forward reachability (children), for the brute-force cross-check in the tests."""
    adj = _edges(par, n)
    seen, stack = set(), [start]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


if __name__ == "__main__":  # pragma: no cover
    print(sccs({1: [(0, 1.0)], 2: [(1, 1.0)]}, 3))                       # acyclic -> []
    print(sccs({1: [(0, 1.0), (2, 1.0)], 2: [(1, 1.0)]}, 3))             # 1 <-> 2 -> [[1, 2]]
