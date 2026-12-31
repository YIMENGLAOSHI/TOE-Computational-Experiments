"""E18's gate: a pure function of the measured influence matrix. No topology, no labels.

`causal_gate(M, n)` takes only `M[u] = {v : pushing u moved v}` and the node count, and reports
whether the influence relation contains a directed cycle. It never sees the edge table, the added
back edges, the cycle set, or the truth label -- `tests/test_e18_causal.py` enforces that on the
source by AST, so the gate cannot be quietly handed the answer later.
"""
from __future__ import annotations

from typing import Iterable, Mapping

THETA = 1e-9        # frozen in PREREGISTRATION.md 2 (rev1, see 6)
EPS = 0.05          # frozen in PREREGISTRATION.md 2


def moved(baseline: Mapping, kicked: Mapping, theta: float = THETA) -> set:
    """Which nodes shifted by at least theta (relative), self excluded."""
    out = set()
    for v, x0 in baseline.items():
        denom = max(abs(x0), 1e-12)
        if v in kicked and abs(kicked[v] - x0) / denom >= theta:
            out.add(v)
    return out


def mutual_pairs(M: Mapping) -> list:
    """Pairs (u, v) with u != v that moved each other -- the structural signature of feedback."""
    out = []
    for u, vs in M.items():
        for v in vs:
            if v != u and u in M.get(v, set()):
                out.append((min(u, v), max(u, v)))
    return sorted(set(out))


def find_cycle(M: Mapping) -> list:
    """Return one directed cycle as a node list, or [] if the relation is acyclic.

    Plain DFS on the measured relation; no ordering, no heuristics. A 2-cycle counts -- and it is
    exactly what a back edge produces.
    """
    nodes = set(M) | {v for vs in M.values() for v in vs}
    colour = {}
    stack = []

    def visit(u):
        colour[u] = 1
        stack.append(u)
        for v in sorted(M.get(u, ())):
            if v == u:
                continue
            c = colour.get(v, 0)
            if c == 1:
                return stack[stack.index(v):] + [v]
            if c == 0:
                found = visit(v)
                if found:
                    return found
        stack.pop()
        colour[u] = 2
        return []

    for u in sorted(nodes):
        if colour.get(u, 0) == 0:
            found = visit(u)
            if found:
                return found
    return []


def causal_gate(M: Mapping, n: int | None = None) -> dict:
    """The whole discriminant: a cycle in the measured influence relation means feedback."""
    cyc = find_cycle(M)
    pairs = mutual_pairs(M)
    n_edges = sum(1 for u, vs in M.items() for v in vs if v != u)
    return {"has_cycle": bool(cyc), "witness_cycle": cyc, "n_mutual_pairs": len(pairs),
            "mutual_pairs": pairs[:10], "n_influence_edges": n_edges, "n_nodes": n}


def null_kick_invariant(baseline: Mapping, rerun: Mapping) -> bool:
    """eps = 0 must reproduce the baseline bit for bit, not merely within theta."""
    if set(baseline) != set(rerun):
        return False
    return all(baseline[v] == rerun[v] for v in baseline)


if __name__ == "__main__":  # a two-line sanity check, not a test
    print(causal_gate({0: {1}, 1: {2}}))
    print(causal_gate({0: {1}, 1: {0}}))
