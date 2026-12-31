"""E16 - the discriminant as a callable, with its failure bands measured on purpose.

Three pure functions, no state, no free parameters, no fitting. They take what a third party already
has - the model parameters, the edge table, the pinned sources, and the measured readings - and give
back a structural label. That is the whole point: the claim in E15 becomes something another group can
run against their own model without believing this repository.

    from experiments.E16.discriminant import dominance, merge_rule, cycle_from_readings
"""
from __future__ import annotations

MARGIN = 0.05          # two candidate coefficients closer than this cannot be told apart by a reading


def rel(a, b):
    """|a-b| / |b|: the denominator is the reference value, always."""
    return abs(float(a) - float(b)) / abs(float(b))


def dominance(b_own, b_up, reading, margin=MARGIN):
    """Which coefficient does this node's tail show: its own b, or the slowest upstream one?

    Returns 'ambiguous' when the two predictions sit closer than `margin` - i.e. when the reading
    cannot separate them no matter how precisely it is measured.
    """
    d_own = rel(reading, b_own)
    d_up = rel(reading, b_up)
    if rel(b_own, b_up) <= margin:
        return "ambiguous"
    return "own" if d_own < d_up else "slaved"


def merge_rule(b_sum, b_min, b_max, reading, margin=MARGIN):
    """For an in-degree >= 2 node: additive, selective (min/max), or not decidable."""
    cand = {"additive": rel(reading, b_sum), "selective-min": rel(reading, b_min),
            "selective-max": rel(reading, b_max)}
    order = sorted(cand.items(), key=lambda kv: kv[1])
    best, second = order[0], order[1]
    if abs(second[1] - best[1]) <= margin:
        return "undecidable"
    return best[0]


def cycle_from_readings(entries, tol=0.05, bspread=0.20):
    """A loop shows up as readings that collapse while the local coefficients do not.

    `entries` is [(node, b_v, reading)]. True iff some cluster of >= 3 nodes has readings within
    `tol` of each other while its b_v span exceeds `bspread`. Nothing else is used.
    """
    pts = sorted(((float(r), float(b)) for _, b, r in entries), key=lambda p: p[0])
    for i in range(len(pts)):
        j = i
        while j + 1 < len(pts) and (pts[j + 1][0] / pts[i][0] - 1.0 if pts[i][0] > 0 else 9e9) < tol:
            j += 1
        if j - i + 1 >= 3:
            bs = [pts[k][1] for k in range(i, j + 1)]
            if max(bs) / min(bs) - 1.0 > bspread:
                return True
    return False
