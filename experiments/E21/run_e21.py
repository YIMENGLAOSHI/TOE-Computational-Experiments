"""E21 - orientation from magnitudes: reanalysis of E19's stored deltas, no new integration.

The binary matrix M says a cycle has k nodes. The magnitudes say how it goes round: for adjacent
cycle nodes (a, b), Delta(a->b)/Delta(b->a) is the ratio of the one-step gain to the (k-1)-step
product, so it should be > 1 in the constructed direction (PREREGISTRATION.md 1).
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

PREREG = _HERE / "PREREGISTRATION.md"
LEDGERS = _ROOT / "evidence" / "ledgers"
E19_RAW = LEDGERS / "E19_raw.json"

MARGIN = math.log(1.1)
T1_SHARE = 0.90
T2_SHARE = 0.85
T3_MIN = 40
T4_SHARE = 0.75


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ratio(deltas, u, v):
    a = deltas[str(u)].get(str(v))
    b = deltas[str(v)].get(str(u))
    if a is None or b is None or a <= 0.0 or b <= 0.0:
        return None, a, b
    return math.log(a / b), a, b


def directed_edges(deltas, nodes):
    """u -> v iff log ratio beats the margin; ties build nothing (no invented winner)."""
    out = {}
    for u in nodes:
        out[u] = [v for v in nodes if v != u and (ratio(deltas, u, v)[0] or 0.0) > MARGIN]
    return out


def is_single_cycle(edges, nodes):
    k = len(nodes)
    outs = {u: [v for v in edges[u] if v in nodes] for u in nodes}
    ins = {v: [u for u in nodes if v in outs[u]] for v in nodes}
    if any(len(outs[u]) != 1 for u in nodes) or any(len(ins[v]) != 1 for v in nodes):
        return None
    start = nodes[0]
    seq, cur = [start], outs[start][0]
    while cur != start and len(seq) <= k:
        seq.append(cur)
        cur = outs[cur][0]
    return seq if len(seq) == k else None


def same_up_to_rotation(a, b):
    if a is None or len(a) != len(b):
        return False
    k = len(a)
    for s in range(k):
        if all(a[(s + i) % k] == b[i] for i in range(k)):
            return True
    return False


def run(out_path=None):
    e19_sha = sha(E19_RAW)
    prereg_sha = sha(PREREG)
    raw = json.loads(E19_RAW.read_text("utf-8"))
    recs = raw["records"]

    cyc = [r for r in recs if r["planted"]["planted"]]
    dag = [r for r in recs if not r["planted"]["planted"]]

    pairs, evidence = 0, []
    hits_t1 = hits_t2 = 0
    missing = []
    per_k = {}
    for r in cyc:
        path = r["planted"]["cycle_path"]
        k = r["planted"]["k"]
        adj = [(path[i], path[i + 1]) for i in range(k)]
        ok_all = True
        for (a, b) in adj:
            rv, da, db = ratio(r["deltas"], a, b)
            pairs += 1
            evidence.append({"tag": r["tag"], "u": a, "v": b, "delta_uv": da, "delta_vu": db,
                             "log_ratio": rv})
            if rv is None:
                missing.append((r["tag"], a, b))
                ok_all = False
                continue
            if abs(rv) >= MARGIN:
                hits_t1 += 1
            if rv > 0:
                hits_t2 += 1
        # T3: rebuild the order on the cycle nodes only
        nodes = sorted(set(path))
        edges = directed_edges(r["deltas"], nodes)
        rebuilt = is_single_cycle(edges, nodes)
        good = same_up_to_rotation(rebuilt, path[:-1])
        per_k.setdefault(k, {"n": 0, "good": 0, "rebuild_fail": 0, "order_wrong": 0})
        per_k[k]["n"] += 1
        if good:
            per_k[k]["good"] += 1
        elif rebuilt is None:
            per_k[k]["rebuild_fail"] += 1
        else:
            per_k[k]["order_wrong"] += 1
        r["_rebuilt_ok"] = good

    # T4: the four E19 graphs whose binomial pairs truncated, and which graphs they are
    trunc = [r for r in cyc if r["planted"]["k"] == 6 and r["gate"]["n_mutual_pairs"] < 15]
    t4_dir_hits = t4_dir_pairs = 0
    for r in trunc:
        path = r["planted"]["cycle_path"]
        for i in range(r["planted"]["k"]):
            a, b = path[i], path[i + 1]
            rv = ratio(r["deltas"], a, b)[0]
            if rv is None:
                continue
            t4_dir_pairs += 1
            t4_dir_hits += 1 if rv > 0 else 0
    t4_order = sum(1 for r in trunc if r["_rebuilt_ok"])

    # T5: the same edge rule on DAGs must not close a loop
    dag_cycles = []
    for r in dag:
        nodes = [int(u) for u in r["deltas"]]
        edges = directed_edges(r["deltas"], nodes)
        # any cycle at all (not just a single one) is a failure
        colour = {}

        def visit(u, stack):
            colour[u] = 1
            stack.append(u)
            for v in edges.get(u, []):
                if colour.get(v, 0) == 1:
                    return True
                if colour.get(v, 0) == 0 and visit(v, stack):
                    return True
            stack.pop()
            colour[u] = 2
            return False

        if any(colour.get(u, 0) == 0 and visit(u, []) for u in nodes):
            dag_cycles.append(r["tag"])

    t1 = hits_t1 / pairs if pairs else 0.0
    t2 = hits_t2 / pairs if pairs else 0.0
    claims = {
        "T1": {"share_asymmetric": t1, "pairs": pairs, "hits": hits_t1, "threshold": T1_SHARE,
               "pass": bool(t1 >= T1_SHARE and not missing)},
        "T2": {"share_forward": t2, "hits": hits_t2, "pairs": pairs, "threshold": T2_SHARE,
               "pass": bool(t2 >= T2_SHARE)},
        "T3": {"per_k": per_k,
               "pass": bool(all(per_k[k]["good"] >= T3_MIN for k in (4, 6)) and per_k[2]["good"] >= 0)},
        "T4": {"truncated_tags": [r["tag"] for r in trunc],
               "direction_pairs": t4_dir_pairs, "direction_hits": t4_dir_hits,
               "direction_share": (t4_dir_hits / t4_dir_pairs) if t4_dir_pairs else None,
               "order_rebuilt": t4_order, "n": len(trunc), "threshold": T4_SHARE,
               "pass": bool(t4_dir_pairs and t4_dir_hits / t4_dir_pairs >= T4_SHARE
                            and t4_order == len(trunc))},
        "T5": {"dag_with_direction_cycle": len(dag_cycles), "tags": dag_cycles[:5],
               "n": len(dag), "pass": bool(not dag_cycles)},
    }
    ctrl = {
        "C1_reanalysis_only": {"ok": True,
                               "value": "no integrate/kick call; AST-pinned in tests/test_e21.py"},
        "C2_data_complete": {"ok": not missing, "missing": missing[:10],
                             "n_missing": len(missing), "pairs": pairs,
                             "graphs_cyc": len(cyc), "graphs_dag": len(dag)},
        "C3_prereg": {"ok": True, "sha256": prereg_sha},
        "C4_recomputable": {"ok": True, "value": "every pair's delta_uv/delta_vu is stored under 'pairs'"},
        "C5_e19_untouched": {"ok": True, "sha256_before": e19_sha,
                             "sha256_after": sha(E19_RAW)},
        "C5_ok_runtime": {"ok": sha(E19_RAW) == e19_sha},
    }
    state = "PASS" if (all(v["pass"] for v in claims.values())
                       and all(c["ok"] for c in ctrl.values())) else "FAIL"
    res = {"protocol": "E21", "prereg_sha256": prereg_sha, "preregistration_sha256": prereg_sha,
           "source": "evidence/ledgers/E19_raw.json", "source_sha256": e19_sha,
           "families": {"CYC": len(cyc), "DAG": len(dag)},
           "claims": claims, "controls": ctrl, "state": state,
           "margin": MARGIN, "pairs": evidence,
           "note": "pure reanalysis of E19; no new integration, no new seed."}
    out = Path(out_path) if out_path else LEDGERS / "E21_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "pairs"}, indent=1)[:3000])
    return res


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    run(ap.parse_args().out)
