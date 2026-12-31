"""E24's 2x2: the E23 segment family, plus two knobs that can each be switched on alone.

  fanout f in {0,1}   every cycle node also drives one dead-end leaf (its own)
  lam scale d in {1, 0.5}   multiply every lambda, which pushes the fixed point toward the ceiling

The point is to let the data say which mechanism makes the mutual pairs go incomplete, instead of
me picking one after the fact.
"""
from __future__ import annotations

import random

SRC_VALUE = 4.0
LENGTHS = (4, 5, 6)
CELLS = ((0, 1.0), (1, 1.0), (0, 0.5), (1, 0.5))
PER_CELL = 4
BASE_SEED = 94000


def segments_chain(seed, fanout=0, lam_scale=1.0, closed=True):
    """Source -> segment 1 -> 2 -> 3, each segment a cycle of its own length, then f leaves per node.

    closed=False removes every segment's wrap edge (and keeps the leaves): the acyclic twin.
    Nodes: 0 = source, 1..15 = cycle nodes, 16.. = leaves (only when fanout = 1).
    """
    rng = random.Random(seed)
    k_total = sum(LENGTHS)
    n_cycle = k_total
    n = 1 + n_cycle + (n_cycle if fanout else 0)
    par = {v: [] for v in range(n)}
    segs, start = [], 1
    for k in LENGTHS:
        segs.append(list(range(start, start + k)))
        start += k
    for seg in segs:
        k = len(seg)
        for j, v in enumerate(seg):
            if closed:
                par[seg[(j + 1) % k]].append((v, round(rng.uniform(0.5, 1.0), 3)))
            elif j + 1 < k:
                par[seg[j + 1]].append((v, round(rng.uniform(0.5, 1.0), 3)))
    par[segs[0][0]].append((0, round(rng.uniform(0.5, 1.0), 3)))
    for a, b in zip(segs, segs[1:]):
        par[b[0]].append((a[-1], round(rng.uniform(0.5, 1.0), 3)))
    leaves = {}
    if fanout:
        for idx, v in enumerate(range(1, n_cycle + 1)):
            leaf = 1 + n_cycle + idx
            par[leaf].append((v, round(rng.uniform(0.5, 1.0), 3)))
            leaves[v] = leaf
    par[0] = []
    w = {v: 10.0 ** rng.uniform(-1.2, 1.2) for v in range(n)}
    lam = {v: lam_scale * 10.0 ** rng.uniform(-1.3, -0.3) for v in range(n)}
    meta = {"lengths": list(LENGTHS), "segments": segs, "closed": closed,
            "fanout": fanout, "lam_scale": lam_scale, "n": n, "leaves": leaves}
    return (par, w, lam, {0: SRC_VALUE}), n, meta


def cells():
    for ci, (f, d) in enumerate(CELLS):
        for i in range(PER_CELL):
            yield ("(%d,%.1f)-%d" % (f, d, i)), (f, d, BASE_SEED + 1000 * ci + i)


def case(tag):
    """Rebuild one case from its tag: '(f,d)-i'."""
    head, i = tag.split("-")
    f, d = head.strip("()").split(",")
    ci = CELLS.index((int(f), float(d)))
    seed = BASE_SEED + 1000 * ci + int(i)
    net, n, meta = segments_chain(seed, fanout=int(f), lam_scale=float(d), closed=True)
    return (net, n), meta


def twin(tag):
    """The acyclic twin of a case: same seed, wrap edges removed."""
    head, i = tag.split("-")
    f, d = head.strip("()").split(",")
    ci = CELLS.index((int(f), float(d)))
    seed = BASE_SEED + 1000 * ci + int(i)
    net, n, meta = segments_chain(seed, fanout=int(f), lam_scale=float(d), closed=False)
    return (net, n), meta
