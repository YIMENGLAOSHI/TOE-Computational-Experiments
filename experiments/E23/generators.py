"""E23's family: cycles of *different* lengths chained in series, plus the acyclic twin.

E22's readout could fall back on a modal block size because all cycles had the same length. Here the
lengths differ, so the only readout left is per segment -- which is exactly the claim under test.
Nothing about the cycle structure is visible to the decider: only M is passed.
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0
LENGTH_SETS = ((3, 4, 5), (4, 5, 6), (3, 4, 5, 6))
PER_CELL = 4
BASE = {"SEG": 73000, "CHAIN": 83000}


def segments_chain(lengths, seed, closed=True):
    """Node 0 pure source -> segment 1 -> segment 2 -> ... Each segment is a cycle of its own length.

    closed=False breaks every segment's wrap edge: same node count, same chaining, acyclic.
    """
    rng = random.Random(seed)
    n = 1 + sum(lengths)
    par = {v: [] for v in range(n)}
    seg_nodes, start = [], 1
    for k in lengths:
        seg = list(range(start, start + k))
        for j, v in enumerate(seg):
            if closed:
                par[seg[(j + 1) % k]].append((v, round(rng.uniform(0.5, 1.0), 3)))
            elif j + 1 < k:
                par[seg[j + 1]].append((v, round(rng.uniform(0.5, 1.0), 3)))
        seg_nodes.append(seg)
        start += k
    par[seg_nodes[0][0]].append((0, round(rng.uniform(0.5, 1.0), 3)))   # source -> first segment
    for a, b in zip(seg_nodes, seg_nodes[1:]):
        par[b[0]].append((a[-1], round(rng.uniform(0.5, 1.0), 3)))       # one forward edge per hop
    par[0] = []                                                          # pure source: no in-edges
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    meta = {"lengths": list(lengths), "segments": seg_nodes, "closed": closed, "n": n}
    return (par, w, lam, {0: SRC_VALUE}), n, meta


def cases(kind="SEG"):
    for lengths in LENGTH_SETS:
        n_guess = 1 + sum(lengths)
        for i in range(PER_CELL):
            seed = BASE[kind] + 100 * n_guess + i
            net, n, meta = segments_chain(lengths, seed, closed=(kind == "SEG"))
            yield "%s-%d-%d" % (kind, n, i), (net, n), meta
