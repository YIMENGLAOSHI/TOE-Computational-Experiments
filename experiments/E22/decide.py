"""The decision procedure E18-E22 built, packaged so a third party can call it on their own graph.

Input: an influence matrix M (u -> {v : pushing u moved v}) and the node count. Nothing else.
Output: whether the influence relation closes a loop, the mutual blocks (which carry the cycle size),
and a witness. It never sees the edge table or any label -- tests/test_e22.py pins that by AST.

This is not a proof of anything; it is the cheapest form of the three measured facts:
  E19  a closure with a cycle exists            -> has_cycle
  E19  C(k,2) mutual pairs among k cycle nodes  -> blocks[].n_pairs, blocks[].size
  E21  |Delta| ranking recovers the cyclic order -> order_of (needs the deltas, not just M)
"""
from __future__ import annotations

from typing import Mapping


def _adjacency(M):
    return {int(u): {int(v) for v in vs if int(v) != int(u)} for u, vs in M.items()}


def _components(nodes, adj):
    seen, comps = set(), []
    for s in nodes:
        if s in seen:
            continue
        stack, comp = [s], []
        seen.add(s)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj.get(u, ()):  # noqa: SIM118
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comps.append(sorted(comp))
    return comps


def decide(M: Mapping, n: int | None = None) -> dict:
    """The whole procedure. Pure function of the measured matrix."""
    adj = _adjacency(M)
    nodes = set(adj) | {v for vs in adj.values() for v in vs}
    # mutual pairs: u and v moved each other (the signature of a closed loop)
    mutual = {u: set() for u in nodes}
    for u in nodes:
        for v in adj.get(u, ()):  # noqa: SIM118
            if u in adj.get(v, ()):  # noqa: SIM118
                mutual[u].add(v)
    comps = [c for c in _components(sorted(nodes), mutual) if len(c) > 1]
    blocks = []
    for c in comps:
        pairs = sum(1 for u in c for v in c if u < v and v in mutual[u])
        blocks.append({"nodes": c, "size": len(c), "n_pairs": pairs,
                       "binomial": len(c) * (len(c) - 1) // 2})
    witness = _witness(adj)
    return {"has_cycle": bool(witness), "witness": witness, "blocks": blocks,
            "mutual_adjacency": {str(u): sorted(mutual[u]) for u in nodes if mutual[u]},
            "n_nodes": len(nodes)}


def _witness(adj):
    colour, stack = {}, []

    def visit(u):
        colour[u] = 1
        stack.append(u)
        for v in sorted(adj.get(u, ())):  # noqa: SIM118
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

    for u in sorted(set(adj) | {v for vs in adj.values() for v in vs}):
        if colour.get(u, 0) == 0:
            found = visit(u)
            if found:
                return found
    return []


def cycle_size(block: dict) -> float | None:
    """Invert C(k,2) = pairs. Returns None when the block is not a complete pair set."""
    k, m = block["size"], block["n_pairs"]
    if m != k * (k - 1) // 2:
        return None
    return (1.0 + (1.0 + 8.0 * m) ** 0.5) / 2.0


def order_of(deltas: Mapping, source, members) -> list:
    """Rank the members by |Delta(source -> .)| descending: the cyclic order E21 measured."""
    row = deltas[source]
    return sorted([v for v in members if v != source], key=lambda v: -row[v])
