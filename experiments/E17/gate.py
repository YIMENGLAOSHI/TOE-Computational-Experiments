"""E17 - whose coefficient is the collapsed reading: somebody's b, or the loop's root kappa?

The E16b judge (`cycle_from_readings`) failed on DAGs (false positives 0.875) because a slow common
ancestor collapses a whole neighbourhood of readings while the local b's stay apart.  This module adds
exactly one question to that signature - *can any node claim the collapsed value?* - and nothing else.

    from experiments.E17.gate import collapse_clusters, gate_from_readings

Contract (deliberately narrow, see PREREGISTRATION.md 4.5): the gate is fed `(node, b_v, reading)`
triples and nothing else.  No edge table, no cycle set, no truth label.  Structural test:
`tests/test_e17_gate.py`.
"""
from __future__ import annotations

TOL = 0.05             # readings within this relative band collapse into one cluster
BSPREAD = 0.20         # ... and the local b's must be spread wider than this to be worth a look
BMATCH = 0.03          # 3x the E16b F6 window-drift median (1.0%): below this the claim is "it is b_v"


def _rel(a, b):
    return abs(float(a) - float(b)) / abs(float(b))


def collapse_clusters(entries, tol=TOL):
    """Chained grouping on the readings: [(node, b, reading)] -> clusters of >= 3 nodes.

    Identical grouping rule to E16's `cycle_from_readings`, so that the two signatures differ by one
    condition and not by two.  The representative value of a cluster is the median of its readings.
    """
    pts = sorted(((float(r), float(b), v) for v, b, r in entries), key=lambda p: p[0])
    out, i = [], 0
    while i < len(pts):
        j = i
        while j + 1 < len(pts) and (pts[j + 1][0] / pts[i][0] - 1.0 if pts[i][0] > 0 else 9e9) < tol:
            j += 1
        if j - i + 1 >= 3:
            reads = [pts[k][0] for k in range(i, j + 1)]
            bs = [pts[k][1] for k in range(i, j + 1)]
            nodes = [pts[k][2] for k in range(i, j + 1)]
            reads_sorted = sorted(reads)
            med = reads_sorted[len(reads_sorted) // 2]
            out.append({"nodes": nodes, "n": len(nodes), "median_read": med,
                        "read_min": min(reads), "read_max": max(reads),
                        "b_min": min(bs), "b_max": max(bs),
                        "b_spread": (max(bs) / min(bs) - 1.0) if min(bs) > 0 else float("inf")})
        i = j + 1
    return out


def claim_distance(reading, entries):
    """rho: how far is `reading` from the closest b_v anywhere in the graph, relative to b_v."""
    return min(_rel(reading, b) for _, b, _ in entries)


def gate_from_readings(entries, tol=TOL, bspread=BSPREAD, bmatch=BMATCH):
    """A cycle is claimed iff a collapsed cluster exists whose b's are spread AND no node owns it."""
    cl = [c for c in collapse_clusters(entries, tol) if c["b_spread"] > bspread]
    for c in cl:
        c["rho"] = claim_distance(c["median_read"], entries)
        c["claimed_by"] = min(entries, key=lambda e: _rel(c["median_read"], e[1]))[0]
    hit = [c for c in cl if c["rho"] > bmatch]
    return {"fired": bool(hit),
            "n_collapsed": len(cl),
            "clusters": cl,
            "worst": (min(hit, key=lambda c: c["rho"]) if hit else None)}
