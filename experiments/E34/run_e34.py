#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E34 — 空洞数给出冗余度上界：λ ≤ β₁ + 1（界 / 锐性 / 是否被 β₁ 决定）。

判据全部冻结在 experiments/E34/PREREGISTRATION.md，本文件不得在看完结果后改动阈值。
纯标准库。X3 破碎本身就是结果，不是失败。
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import random
import time
from collections import deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SEED_BASE = 20261225


# ---------------------------------------------------------------- 图与不变量
def components(n: int, edges: dict) -> int:
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (a, b) in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return len({find(v) for v in range(n)})


def beta1(n: int, edges: dict) -> int | None:
    """E - V + 1；连通时是一阶 Betti 数。"""
    if components(n, edges) != 1:
        return None
    return sum(edges.values()) - n + 1


def beta1_via_tree(n: int, edges: dict) -> int | None:
    """独立算法（C2）：总边数 - 生成树边数，用并查集现场数树边。"""
    if components(n, edges) != 1:
        return None
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree = 0
    for (a, b) in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            tree += 1
    return sum(edges.values()) - tree


def _adj(n: int, edges: dict) -> list:
    g = [dict() for _ in range(n)]
    for (a, b), m in edges.items():
        g[a][b] = g[a].get(b, 0) + m
        g[b][a] = g[b].get(a, 0) + m
    return g


def maxflow(n: int, edges: dict, s: int, t: int) -> int:
    """Edmonds-Karp（独立实现之一）。"""
    g = _adj(n, edges)
    cap = [{v: c for v, c in nbr.items()} for nbr in g]
    for u in range(n):
        for v in cap[u]:
            cap[v].setdefault(u, 0)      # 反向边
    total = 0
    while True:
        prev = {s: None}
        q = deque([s])
        while q and t not in prev:
            u = q.popleft()
            for v, c in cap[u].items():
                if c > 0 and v not in prev:
                    prev[v] = u
                    q.append(v)
        if t not in prev:
            return total
        aug, v = None, t
        while prev[v] is not None:
            e = cap[prev[v]][v]
            aug = e if aug is None else min(aug, e)
            v = prev[v]
        v = t
        while prev[v] is not None:
            cap[prev[v]][v] -= aug
            cap[v][prev[v]] += aug
            v = prev[v]
        total += aug


def mincut_brute(n: int, edges: dict, s: int, t: int) -> int:
    """最小割 2^V 穷举（独立实现之二，只用于小 n）。"""
    rest = [v for v in range(n) if v not in (s, t)]
    best = None
    for k in range(len(rest) + 1):
        for sub in itertools.combinations(rest, k):
            S = {s} | set(sub)
            cut = sum(m for (a, b), m in edges.items()
                      if (a in S) != (b in S))
            best = cut if best is None else min(best, cut)
    return best


def redundancy(n: int, edges: dict) -> int | None:
    """λ(G) = 全点对上的最大边不交路径数（定义见预注册 §1）。"""
    if components(n, edges) != 1 or n < 2:
        return None
    return max(maxflow(n, edges, s, t)
               for s, t in itertools.combinations(range(n), 2))


# ---------------------------------------------------------------- 图集合
def all_graphs(n: int):
    pairs = list(itertools.combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        edges = {}
        for i, pr in enumerate(pairs):
            if bits >> i & 1:
                edges[pr] = 1
        yield edges


def sample_multigraphs(n: int, count: int, seed: int):
    rng = random.Random(seed)
    out = []
    for _ in range(count):
        edges = {}
        perm = list(range(n))
        rng.shuffle(perm)
        for i in range(n - 1):                       # 随机生成树 → 保证连通
            e = tuple(sorted((perm[i], perm[i + 1])))
            edges[e] = edges.get(e, 0) + 1
        for _ in range(rng.randint(1, n)):           # 追加边，允许平行边
            e = tuple(sorted((rng.randrange(n), rng.randrange(n))))
            if e[0] == e[1]:
                continue
            edges[e] = edges.get(e, 0) + 1
        out.append(edges)
    return out


def families(nmax: int):
    out = []
    for n in range(3, nmax + 1):                      # 圈 C_n
        out.append(("cycle", n, {tuple(sorted((i, (i + 1) % n))): 1
                                 for i in range(n)}))
    for n in range(3, min(nmax, 12) + 1):             # 完全图 K_n
        out.append(("complete", n, {tuple(sorted((a, b))): 1
                                    for a, b in itertools.combinations(range(n), 2)}))
    for k in range(1, nmax + 1):                      # 并联束 B_k
        out.append(("bundle", k, {(0, 1): k}))
    for a in range(2, 7):                             # 方网 L_{a x b}
        for b in range(2, 7):
            e = {}
            for i in range(a):
                for j in range(b):
                    v = i * b + j
                    if j + 1 < b:
                        e[(v, v + 1)] = 1
                    if i + 1 < a:
                        e[(v, v + b)] = 1
            out.append(("lattice", a * b, e))
    for n in range(3, nmax + 1):                      # 路径图（树）
        out.append(("tree_path", n, {(i, i + 1): 1 for i in range(n - 1)}))
    return [(f, n, ed) for f, n, ed in out if n >= 2]


def rewire(n: int, edges: dict, seed: int, sweeps: int = 120):
    """度保持重连：交换两条边的端点，保持重数多重集 → E、V、β₁ 严格不变。"""
    rng = random.Random(seed)
    cur = dict(edges)
    for _ in range(sweeps):
        keys = [k for k, m in cur.items() for _ in range(m)]
        if len(keys) < 2:
            break
        (a, b), (c, d) = rng.sample(keys, 2)
        cand = [tuple(sorted((a, d))), tuple(sorted((c, b)))]
        if any(x[0] == x[1] for x in cand) or any(x in cur for x in cand):
            continue
        if (a, b) in cur and (c, d) in cur and cur[(a, b)] and cur[(c, d)]:
            for k in ((a, b), (c, d)):
                cur[k] -= 1
                if cur[k] == 0:
                    del cur[k]
            for k in cand:
                cur[k] = cur.get(k, 0) + 1
    return cur


def _seek(b: int, lam: int, tries: int = 3000):
    """构造式搜索：能不能真造出 (β₁=b, λ=lam) 的图。

    造得出 → 之前那个“取不到”只是我的样本覆盖不足，不能算拓扑禁令。
    返回已核验的见证（重算 β₁ 与 λ，不以构造参数冒充结果）。
    """
    def verify(n, edges, tag):
        return None if (beta1(n, edges) != b or redundancy(n, edges) != lam
                        ) else (tag, n)

    for p in range(2, 12):                      # 两块团 + lam 条并联桥
        for q in range(2, 12):
            e1, e2 = p * (p - 1) // 2, q * (q - 1) // 2
            if e1 + e2 + lam - (p + q) + 1 != b or min(p - 1, q - 1) < lam:
                continue
            edges = {tuple(sorted((a, c))): 1
                     for a, c in itertools.combinations(range(p), 2)}
            off = p
            edges.update({tuple(sorted((off + a, off + c))): 1
                          for a, c in itertools.combinations(range(q), 2)})
            edges[(p - 1, p)] = lam
            r = verify(p + q, edges, "two-cliques+%d-bridges" % lam)
            if r:
                return r
    rng = random.Random(SEED_BASE + 977 * b + lam)     # 随机兜底
    for n in range(3, 13):
        for _ in range(tries // 10):
            edges = {}
            perm = list(range(n))
            rng.shuffle(perm)
            for i in range(n - 1):
                e = tuple(sorted((perm[i], perm[i + 1])))
                edges[e] = edges.get(e, 0) + 1
            for _ in range(b):
                e = tuple(sorted((rng.randrange(n), rng.randrange(n))))
                if e[0] == e[1]:
                    continue
                edges[e] = edges.get(e, 0) + 1
            if sum(edges.values()) - n + 1 != b or components(n, edges) != 1:
                continue
            r = verify(n, edges, "random")
            if r:
                return r
    return None


# ---------------------------------------------------------------- 执行
def run(mode: str = "full"):
    t0 = time.time()
    n_ex = 6 if mode == "full" else 5
    n_smp = 4000 if mode == "full" else 300
    fam_max = 40 if mode == "full" else 12
    cells = {}

    # X1 上界 + 穷举/抽样/族 全量
    viol, checked, pairs_seen = 0, 0, {}
    for n in range(2, n_ex + 1):
        for edges in all_graphs(n):
            if components(n, edges) != 1:
                continue
            b, lam = beta1(n, edges), redundancy(n, edges)
            checked += 1
            if lam > b + 1:
                viol += 1
            pairs_seen.setdefault((b, lam), (n, tuple(sorted(edges.items()))))
    sample_viol = 0
    for n in range(7, 11):
        for edges in sample_multigraphs(n, n_smp, SEED_BASE + n):
            b, lam = beta1(n, edges), redundancy(n, edges)
            checked += 1
            if lam > b + 1:
                sample_viol += 1
            pairs_seen.setdefault((b, lam), (n, "sample"))
    fam_viol = {}
    for fam, n, edges in families(fam_max):
        b, lam = beta1(n, edges), redundancy(n, edges)
        if b is None:
            continue
        checked += 1
        tight = (lam == b + 1)
        fam_viol.setdefault(fam, [0, 0, 0])
        fam_viol[fam][0] += 1
        fam_viol[fam][1] += int(tight)
        fam_viol[fam][2] += int(lam > b + 1)
    cells["X1"] = {"bar": "violations == 0", "observed": viol + sample_viol,
                   "graphs_checked": checked,
                   "per_source_viol": {"exhaustive": viol, "sample": sample_viol,
                                       "families": sum(v[2] for v in fam_viol.values())}}

    # X2 锐性：至少两个族在 n>=8 全部档位取等
    tight_fams = [f for f, (tot, eq, _v) in fam_viol.items()
                  if tot and eq == tot and f in ("cycle", "bundle", "complete")]
    tight_fams = [f for f in tight_fams
                  if sum(1 for (ff, n, _e) in families(fam_max)
                         if ff == f and n >= 8) > 0]
    cells["X2"] = {"bar": ">=2 families attain equality at every rung n>=8",
                   "observed": sorted(tight_fams), "per_family": fam_viol}

    # X3 决定论：同 β₁ 是否只有一个 λ
    by_beta = {}
    for (b, lam), _ in pairs_seen.items():
        by_beta.setdefault(b, set()).add(lam)
    multi = {b: sorted(v) for b, v in by_beta.items() if len(v) > 1}
    ex = None
    if multi:
        b0 = min(multi)
        ex = {"beta1": b0,
              "lambdas": multi[b0],
              "witness_low": pairs_seen.get((b0, min(multi[b0]))),
              "witness_high": pairs_seen.get((b0, max(multi[b0])))}
    cells["X3"] = {"bar": "every beta1 class has a single lambda",
                  "observed": "underdetermined" if multi else "determined",
                  "counterexample_betas": sorted(multi)[:6], "example": ex}

    # X4 不可达区：λ >= β₁+2 必须一个都没有（这是界给出的真不可达区）。
    # 界以下的"空隙"不能直接算不可达：我的样本集 n<=6 穷举装不下某些 (β₁,λ)，
    # 例如 β₁=4,λ=1 需要两块团用一条桥连（n>=8）。所以每个空隙先做构造式搜索，
    # 造得出就是覆盖不足，不得冒充拓扑禁令。
    unreachable_hits = sum(1 for (b, lam) in pairs_seen if lam >= b + 2)
    gaps = {}
    for b in range(1, 9):
        got = {lam for (bb, lam) in pairs_seen if bb == b}
        for lam in range(1, b + 2):
            if lam in got:
                continue
            w = _seek(b, lam)
            if w is not None:
                got.add(lam)
                pairs_seen.setdefault((b, lam), w)
        gaps[b] = [l for l in range(1, b + 2) if l not in got]
    cells["X4"] = {"bar": "region lambda>=beta1+2 empty AND no constructible gap remains",
                   "observed": {"above_bound_points": unreachable_hits,
                                "gaps_after_construction": gaps}}

    # X5 度保持重连：β₁ 严格不变，但 λ 变化比例
    changed = same = 0
    for n in range(7, 11):
        for i, edges in enumerate(sample_multigraphs(n, n_smp, SEED_BASE + n)):
            if beta1(n, edges) is None:
                continue
            r = rewire(n, edges, SEED_BASE + 7 * n + i)
            if components(n, r) != 1:
                continue
            b1, b2 = beta1(n, edges), beta1(n, r)
            if b1 != b2 or sum(edges.values()) != sum(r.values()):
                same += 1                    # 不该发生，计入不变以暴露问题
                continue
            changed += int(redundancy(n, edges) != redundancy(n, r))
            same += 1
    frac = changed / same if same else 0.0
    cells["X5"] = {"bar": ">=0.20 of degree-preserving rewires change lambda",
                   "observed": round(frac, 4), "compared": same}

    # 控制
    ctrl = {}
    bad = 0
    for n in range(2, min(6, n_ex) + 1):
        for idx, edges in enumerate(all_graphs(n)):
            if components(n, edges) != 1 or idx % 37:
                continue
            for s, t in itertools.combinations(range(n), 2):
                if maxflow(n, edges, s, t) != mincut_brute(n, edges, s, t):
                    bad += 1
    ctrl["C1_independent_lambda"] = {"expected": "0 disagreements", "observed": bad,
                                     "ok": bad == 0}
    bad2 = 0
    for n in range(2, n_ex + 1):
        for edges in all_graphs(n):
            if components(n, edges) != 1:
                continue
            if beta1(n, edges) != beta1_via_tree(n, edges):
                bad2 += 1
    ctrl["C2_beta1_identity"] = {"expected": "0 disagreements", "observed": bad2,
                                 "ok": bad2 == 0}
    ctrl["C3_degenerate"] = {"expected": "empty graph -> None with reason",
                             "observed": str(redundancy(3, {})),
                             "ok": redundancy(3, {}) is None}
    rev = 0
    for n in range(2, 5):
        for edges in all_graphs(n):
            b, lam = beta1(n, edges), redundancy(n, edges)
            if b is not None and lam > b:
                rev += 1
    ctrl["C5_reverse_control_must_fire"] = {
        "expected": ">0 violations of the WRONG bound lambda<=beta1",
        "observed": rev, "ok": rev > 0}

    ok_claims = (viol + sample_viol + sum(v[2] for v in fam_viol.values()) == 0
                 and len(tight_fams) >= 2 and unreachable_hits == 0
                 and all(not gaps[b] for b in gaps)
                 and multi != {} and frac >= 0.20)
    ok_ctrl = all(c["ok"] for c in ctrl.values())
    prereg = ROOT / "experiments" / "E34" / "PREREGISTRATION.md"
    out = {"experiment": "E34-HOLE-REDUNDANCY-BOUND", "mode": mode,
           "preregistration_sha256": hashlib.sha256(prereg.read_bytes()).hexdigest(),
           "commit_at_run": os.popen("git rev-parse HEAD").read().strip()[:40] or "untracked",
           "seeds": [SEED_BASE + n for n in range(7, 11)],
           "claims": cells, "controls": ctrl,
           "state": "PASS" if (ok_claims and ok_ctrl) else "FAIL",
           "runtime_s": round(time.time() - t0, 2)}
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    # quick 是 CI 冒烟档（缩减 n 档），它的结果**不是**裁决，因此不写正式台账路径，
    # 免得一次快速运行被当成 E34 的判词。full 才写 E34_summary.json。
    out = a.out or ("evidence/ledgers/E34_quick.json" if a.mode == "quick"
                    else "evidence/ledgers/E34_summary.json")
    res = run(a.mode)
    dst = ROOT / out
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1), "utf-8")
    os.replace(tmp, dst)
    for k in ("X1", "X2", "X3", "X4", "X5"):
        c = res["claims"][k]
        print("%s observed=%s bar=%s" % (k, c["observed"], c["bar"]))
    for k, c in res["controls"].items():
        print("  %-32s ok=%s" % (k, c["ok"]))
    print("state =", res["state"], "| graphs X1 =",
          res["claims"]["X1"]["graphs_checked"], "| %.1fs" % res["runtime_s"])
    return 0 if res["state"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
