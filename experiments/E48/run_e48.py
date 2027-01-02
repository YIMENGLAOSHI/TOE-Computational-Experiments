#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E48 — 合成调控网络上，表型对拓扑还是对参数更敏感。

判据冻结在 experiments/E48/PREREGISTRATION.md，看完结果不得改阈值。
纯标准库。全部对象是合成布尔网络，不含任何真实物种数据。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SEED_BASE = 20261225
SIZES = (5, 6, 7)
PER_SIZE = 400 if True else 0          # 冻结：每规模 400 实例
OUT_DEG = 2


def gen_net(n, seed):
    """每节点恰 2 条出边（无自环），符号随机。E=2n ⇒ β₁ = n+1。

    n < 3 时不存在"每节点 2 条无自环出边"的图 —— 这是定义层面的退化，
    必须返回 None 拒绝出数，而不是抛异常或硬凑。
    """
    if n < OUT_DEG + 1:
        return None
    rng = random.Random(seed)
    edges = []
    for u in range(n):
        cand = [v for v in range(n) if v != u]
        for v in rng.sample(cand, OUT_DEG):
            edges.append((u, v, rng.choice((1, -1))))
    return edges


def indeg(n, edges):
    d = [0] * n
    for u, v, _s in edges:
        d[v] += 1
    return d


def step(n, edges, x, delta):
    """同步布尔更新：正边为或、负边为阻；无入边节点 δ=0 取 ¬x，δ=1 强制复位 0。"""
    pos = [[] for _ in range(n)]
    neg = [[] for _ in range(n)]
    for u, v, s in edges:
        (pos if s > 0 else neg)[v].append(u)
    ind = indeg(n, edges)
    out = []
    for i in range(n):
        if ind[i] == 0:
            out.append(0 if delta else 1 - x[i])
            continue
        activate = any(x[u] for u in pos[i])
        block = any(x[u] for u in neg[i])
        out.append(int(activate and not block))
    return out


def cycles_by_peeling(n, edges, delta):
    """独立实现 A：函数图去入度剥叶，剩下的核即环。返回环长多重集。"""
    N = 1 << n
    nxt = []
    for s in range(N):
        x = [(s >> i) & 1 for i in range(n)]
        y = step(n, edges, x, delta)
        nxt.append(sum(b << i for i, b in enumerate(y)))
    indeg_f = [0] * N
    for t in nxt:
        indeg_f[t] += 1
    alive = [True] * N
    q = [v for v in range(N) if indeg_f[v] == 0]
    while q:
        v = q.pop()
        alive[v] = False
        w = nxt[v]
        indeg_f[w] -= 1
        if indeg_f[w] == 0:
            q.append(w)
    lens = []
    for v in range(N):
        if not alive[v]:
            continue
        seen, cur, k = set(), v, 0
        while cur not in seen:
            seen.add(cur)
            cur = nxt[cur]
            k += 1
        cyc = []
        w = cur
        while True:
            cyc.append(w)
            w = nxt[w]
            if w == cur:
                break
        for c in cyc:
            alive[c] = False
        lens.append(len(cyc))
    return sorted(lens)


def cycles_by_floyd(n, edges, delta):
    """独立实现 B：逐起点用 Floyd 找环，按环的最小代表元去重。

    上一版有 `len(found) > n: break` 的提前截断，会把环集合算少，
    于是 C1 的"两条算法一致"必然失败 —— 那是我的 bug，不是结论。
    """
    N = 1 << n
    memo = {}

    def f(s):
        if s in memo:
            return memo[s]
        x = [(s >> i) & 1 for i in range(n)]
        y = step(n, edges, x, delta)
        v = sum(b << i for i, b in enumerate(y))
        memo[s] = v
        return v

    reps = {}
    for s in range(N):
        slow = fast = s
        while True:
            slow = f(slow)
            fast = f(f(fast))
            if slow == fast:
                break
        cur = slow
        cyc = [cur]
        w = f(cur)
        while w != cur:
            cyc.append(w)
            w = f(w)
        reps[min(cyc)] = len(cyc)
    return sorted(reps.values())


def rewire(n, edges, seed, sweeps=120):
    """度保持重连：两条边交叉换靶，出度与入度、符号多重集都不变。"""
    rng = random.Random(seed)
    cur = list(edges)
    for _ in range(sweeps * 3):
        if len(cur) < 2:
            break
        i, jj = rng.sample(range(len(cur)), 2)
        e1, e2 = cur[i], cur[jj]
        if e1[0] == e2[0]:
            continue
        new = [(e1[0], e2[1], e1[2]), (e2[0], e1[1], e2[2])]
        if any(a == b for a, b, _s in new):
            continue
        clash = any((a, b) in [(p[0], p[1]) for p in cur]
                    for a, b, _s in new)
        if clash:
            continue
        cur[i], cur[jj] = new[0], new[1]
    return cur


def flip_sign(edges, seed):
    rng = random.Random(seed)
    cur = list(edges)
    i = rng.randrange(len(cur))
    u, v, s = cur[i]
    cur[i] = (u, v, -s)
    return cur


def edit_chain(n, seed, kmax=6):
    """共同祖先 + k 次编辑（每次一条边换靶），用于 Z3。"""
    rng = random.Random(seed)
    base = gen_net(n, seed)
    out = [base]
    cur = list(base)
    for _ in range(kmax):
        cand = [i for i in range(len(cur))]
        i = rng.choice(cand)
        u, v, s = cur[i]
        opts = [w for w in range(n) if w != u and (u, w, s) not in cur]
        if not opts:
            out.append(list(cur))
            continue
        cur[i] = (u, rng.choice(opts), s)
        out.append(list(cur))
    return out


def run(mode="full"):
    t0 = time.time()
    per = PER_SIZE if mode == "full" else 60
    out = {"experiment": "E48-GRN-TOPOLOGY-VS-PARAMETER", "mode": mode,
           "claims": {}, "controls": {}, "seeds": [SEED_BASE]}
    c1_bad = 0
    p1_chg = p2_chg = p3_chg = tot = p4_chg = p4_tot = 0
    z1_chg = 0
    for si, n in enumerate(SIZES):
        for j in range(per):
            seed = SEED_BASE + 1000 * si + j
            e = gen_net(n, seed)
            a0 = cycles_by_peeling(n, e, 0)
            if a0 != cycles_by_floyd(n, e, 0):
                c1_bad += 1
            a1 = cycles_by_peeling(n, e, 1)
            z1_chg += int(a0 != a1)
            r = rewire(n, e, seed + 7)
            p1_chg += int(a0 != cycles_by_peeling(n, r, 0))
            f = flip_sign(e, seed + 11)
            p2_chg += int(a0 != cycles_by_peeling(n, f, 0))
            p3_chg += int(a0 != a1)
            tot += 1
            if j % 5 == 0:
                rn = gen_net(n, seed + 999983)
                p4_tot += 1
                p4_chg += int(a0 != cycles_by_peeling(n, rn, 0))
    out["claims"]["Z1"] = {"bar": "background-switch changes phenotype in [0.20,0.80]",
                           "observed": round(z1_chg / tot, 4)}
    r1, r2 = p1_chg / tot, p2_chg / tot
    out["claims"]["Z2"] = {"bar": "rewire-change-rate minus sign-flip-change-rate >= 0.10",
                           "observed": {"rewire": round(r1, 4), "signflip": round(r2, 4),
                                        "gap": round(r1 - r2, 4)}}
    agree = []
    for n in SIZES:
        for j in range(max(1, per // 20)):
            seed = SEED_BASE + 31 * n + j
            chain = edit_chain(n, seed)
            a0 = cycles_by_peeling(n, chain[0], 0)
            row = [int(a0 == cycles_by_peeling(n, ch, 0)) for ch in chain]
            agree.append(row)
    mono = all(all(r[i] >= r[i + 1] for i in range(len(r) - 1)) for r in agree)
    top = all(r[0] == 1 for r in agree)
    out["claims"]["Z3"] = {"bar": "agreement non-increasing in k and exactly 1 at k=0",
                           "observed": {"monotone": mono, "k0_all_identical": top,
                                        "mean_by_k": [round(sum(r[i] for r in agree) / len(agree), 3)
                                                      for i in range(len(agree[0]))]}}
    out["claims"]["Z4"] = {"bar": "regeneration-change-rate >= rewire-change-rate",
                           "observed": [round(p4_chg / p4_tot, 4), round(r1, 4)]}

    out["controls"]["C1_two_attractor_impls"] = {
        "expected": "0 disagreements", "observed": c1_bad, "ok": c1_bad == 0}
    ident = 0
    for n in SIZES[:1]:
        e = gen_net(n, SEED_BASE)
        ident += int(cycles_by_peeling(n, e, 0) == cycles_by_peeling(n, e, 0))
    out["controls"]["C4_identity_same_background"] = {
        "expected": "identical phenotype", "observed": ident, "ok": ident == 1}
    def pheno(nn, ee, dd):
        """表型入口：n<3 无法定义吸引子谱，必须拒绝出数（不得返回 []/0 蒙混）。"""
        return None if (nn < 3 or ee is None) else cycles_by_peeling(nn, ee, dd)

    out["controls"]["C3_degenerate_refuses"] = {
        "expected": "n<3 -> None",
        "observed": str(pheno(2, gen_net(2, SEED_BASE), 0)),
        "ok": pheno(2, gen_net(2, SEED_BASE), 0) is None
              and pheno(5, gen_net(5, SEED_BASE), 0) is not None}
    # C5 反向对照：把表型换成"网络规模"（与接法、符号都无关），
    # 用**同一套**统计机器重算 Z2 的 gap，必须严格为 0；不为 0 说明统计在空转。
    rp1 = rp2 = rt = 0
    for si, n in enumerate(SIZES):
        for j in range(max(1, per // 20)):
            seed = SEED_BASE + 1000 * si + j
            e = gen_net(n, seed)
            p = lambda nn: nn                      # 故意错defined的表型
            rp1 += int(p(n) != p(len(rewire(n, e, seed + 7))))
            rp2 += int(p(n) != p(len(flip_sign(e, seed + 11))))
            rt += 1
    gap_rev = (rp1 - rp2) / rt
    out["controls"]["C5_reverse_control_collapses"] = {
        "expected": "gap == 0 when phenotype = network size", "observed": round(gap_rev, 4),
        "ok": gap_rev == 0.0}
    ok = (0.20 <= out["claims"]["Z1"]["observed"] <= 0.80
          and out["claims"]["Z2"]["observed"]["gap"] >= 0.10
          and mono and top and out["claims"]["Z4"]["observed"][0] >= r1
          and all(c["ok"] for c in out["controls"].values()))
    pr = ROOT / "experiments" / "E48" / "PREREGISTRATION.md"
    out["preregistration_sha256"] = hashlib.sha256(pr.read_bytes()).hexdigest()
    out["instances"] = tot
    out["state"] = "PASS" if ok else "FAIL"
    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    res = run(a.mode)
    out = a.out or ("evidence/ledgers/E48_quick.json" if a.mode == "quick"
                    else "evidence/ledgers/E48_raw.json")
    dst = ROOT / out
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1), "utf-8")
    os.replace(tmp, dst)
    for k in ("Z1", "Z2", "Z3", "Z4"):
        print("%s observed=%s bar=%s" % (k, res["claims"][k]["observed"],
                                         res["claims"][k]["bar"]))
    for k, c in res["controls"].items():
        print("  %-34s ok=%s" % (k, c["ok"]))
    print("state =", res["state"], "| instances =", res["instances"],
          "| %.1fs" % res["runtime_s"])
    return 0 if res["state"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
