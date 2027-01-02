#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E49c — 合并段擦除的**收敛探针**（不是裁决）。

E49/E49b 的教训是：协议可以是对的，而积分器在不连续力上悄悄压低功。
本脚本只做一件事 —— 量出 `dt` 与 `eps` 对 ⟨W⟩ 的影响，并跑 C3/C9 两道门。
两道门任一不过，**不允许**产生 state 字段（写成 state = "NO-VERDICT"）。

势：V(x; a) = 0.5k( sqrt(x²+eps²) - a )²   —— x=0 处力被 eps 光滑化
积分：加性噪声 Heun（预测–校正，噪声只计一份）
功账：W = Σ ∂V/∂a · Δa ；对账 W' = ΔE - Q，Q = Σ ∂V/∂x · Δx
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SEED_BASE = 20261225
K = 1.0
T = 1.0
A0 = 3.0
LN2 = math.log(2.0)


def s_of(x, eps):
    return np.sqrt(x * x + eps * eps)


def dVdx(x, a, eps):
    return K * (x / s_of(x, eps)) * (s_of(x, eps) - a)


def dVda(x, a, eps):
    return -K * (s_of(x, eps) - a)


def Vpot(x, a, eps):
    return 0.5 * K * (s_of(x, eps) - a) ** 2


def a_of_s(s):
    return A0 * 0.5 * (1.0 + math.cos(math.pi * min(max(s, 0.0), 1.0)))


def delta_F_quad(eps, arm):
    """独立于轨迹的自由能差。

    已知臂修正：初态是**该盆内**的平衡（半轴积分），但末态 a=0 是
    跨越两侧的单阱，必须用**全轴**积分 —— 上一版两端都用半轴，
    等于把"把粒子约束在半轴"这件事本身的 ln2 误记成擦除的代价。
    随机臂两端都用全轴。
    """
    full = np.linspace(-8.0, 8.0, 800001)
    half = np.linspace(0.0, 8.0, 400001)

    def logZ(xs, a):
        V = Vpot(xs, a, eps)
        return math.log(float(np.trapezoid(np.exp(-(V - V.min()) / T), xs))) - V.min() / T

    if arm == "random":
        return -T * (logZ(full, 0.0) - logZ(full, A0))
    return -T * (logZ(full, 0.0) - logZ(half, A0))


def merge(tau, n, seed, arm, dt, eps):
    if tau / dt < 4 or n < 100:
        return None
    rng = np.random.default_rng(seed)
    steps = int(round(tau / dt))
    a = np.array([a_of_s(i / steps) for i in range(steps + 1)])
    lab = (np.where(rng.random(n) < 0.5, -1.0, 1.0) if arm == "random"
           else np.ones(n))
    x = lab * A0 + rng.normal(0.0, math.sqrt(T / K), n)
    x0 = x.copy()
    W = np.zeros(n)          # 积分式估计（Sekimoto 中点）
    Wx = np.zeros(n)         # 逐路径精确的有限增量拆分：V(x',a') - V(x',a)
    Q = np.zeros(n)
    sq = math.sqrt(2.0 * T * dt)
    for i in range(steps):
        xi = sq * rng.normal(size=n)                 # 噪声只有一份
        f0 = -dVdx(x, a[i], eps)
        xp = x + f0 * dt + xi                        # 预测
        f1 = -dVdx(xp, a[i + 1], eps)
        xn = x + 0.5 * (f0 + f1) * dt + xi           # 校正
        am = 0.5 * (a[i] + a[i + 1])
        W += dVda(x, am, eps) * (a[i + 1] - a[i])
        Wx += Vpot(xn, a[i + 1], eps) - Vpot(xn, a[i], eps)
        Q += 0.5 * (dVdx(x, a[i], eps) + dVdx(xn, a[i + 1], eps)) * (xn - x)
        x = xn
    dE = Vpot(x, a[-1], eps) - Vpot(x0, a[0], eps)
    w = float(np.mean(W))
    wx = float(np.mean(Wx))
    return {"W": w, "W_exact": wx, "W_bal": float(np.mean(dE - Q)),
            "bal_gap": float(np.max(np.abs((dE - Q) - Wx)) / max(abs(wx), 1e-12)),
            "se": float(np.std(Wx) / math.sqrt(n)), "se_int": float(np.std(W) / math.sqrt(n)),
            "dt": dt, "eps": eps, "tau": tau, "arm": arm}


def probe(dt_list, eps_list, tau=25.0, n=800):
    rows = []
    for eps in eps_list:
        for dt in dt_list:
            m = merge(tau, n, SEED_BASE, "random", dt, eps)
            m2 = merge(tau, n, SEED_BASE + 1, "known", dt, eps)
            rows.append({"eps": eps, "dt": dt, "W": m["W_exact"], "Wk": m2["W_exact"],
                         "se": m["se"], "sek": m2["se"],
                         "rel": abs(m["W"] - m["W_exact"]) / max(abs(m["W_exact"]), 1e-12),
                         "bal": m["bal_gap"]})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dt", default="2e-3,2e-4,2e-5")
    ap.add_argument("--eps", default="1e-3,1e-2")
    ap.add_argument("--tau", type=float, default=25.0)
    ap.add_argument("--n", type=int, default=800)
    ap.add_argument("--out", default="evidence/ledgers/E49c_probe.json")
    a = ap.parse_args()
    t0 = time.time()
    dts = [float(x) for x in a.dt.split(",")]
    epss = [float(x) for x in a.eps.split(",")]
    rows = probe(dts, epss, a.tau, a.n)
    print("eps      dt        <W>_random  <W>_known   int/exact  pathwise   SE")
    for r in rows:
        print("%-8.0e %-9.0e %10.4f %11.4f %10.5f %10.2e %8.4f"
              % (r["eps"], r["dt"], r["W"], r["Wk"], r["rel"], r["bal"], r["se"]))

    by_eps = {}
    for r in rows:
        by_eps.setdefault(r["eps"], []).append(r)
    conv, c3det = {}, {}
    for eps, lst in by_eps.items():
        lst.sort(key=lambda t: -t["dt"])
        coarse, fine = lst[0], lst[-1]
        conv[eps] = (abs(coarse["W"] - fine["W"]), math.hypot(coarse["se"], fine["se"]))
        c3det[eps] = (coarse["rel"], fine["rel"])
    worst_drift = max(d for d, _t in conv.values())
    worst_fine = max(v[1] for v in c3det.values())
    # C3（第三次修订，去掉我自己刚加错的项）：
    # 精确拆分把热**定义**为 ΔE − W_exact，所以拿它去比梯形近似的 Q 衡量的
    # 不是恒等式而是热的近似误差 —— 那个 worst_bal < 1e-9 的条件是我这轮新造的假门限，
    # 已删除。C3 只保留有内容的一条：**积分式功必须随 dt 收敛到逐路径精确值**。
    worst_bal = max(r["bal"] for r in rows)      # 仅作信息记录，不参与判据
    c3 = worst_fine < 0.01 and all(f < c for c, f in c3det.values())
    c9 = all(d <= t for d, t in conv.values())
    out = {"protocol": "E49c-CONVERGENCE-PROBE", "purpose": "instrument gates only",
           "tau": a.tau, "n": a.n, "dts": dts, "epss": epss,
           "rows": [{"eps": r["eps"], "dt": r["dt"], "W_random": round(r["W"], 5),
                     "W_known": round(r["Wk"], 5), "se_random": round(r["se"], 5),
                     "se_known": round(r["sek"], 5),
                     "integral_vs_exact_rel": round(r["rel"], 6),
                     "pathwise_identity_rel": round(r["bal"], 3)} for r in rows],
           "deltaF_quad_random": {str(e): round(delta_F_quad(e, "random"), 5) for e in epss},
           "deltaF_quad_known": {str(e): round(delta_F_quad(e, "known"), 5) for e in epss},
           "controls": {"C3_work_definition": {
                            "worst_pathwise_identity_rel": round(worst_bal, 3),
                            "integral_vs_exact_by_eps": {
                                str(k): [round(v[0], 5), round(v[1], 5)]
                                for k, v in c3det.items()},
                            "worst_at_fine_dt": round(worst_fine, 6), "pass": c3},
                        "C9_dt_convergence": {
                            "drift_and_measured_SE_threshold": {
                                str(k): [round(v[0], 5), round(v[1], 5)]
                                for k, v in conv.items()},
                            "worst_drift": round(worst_drift, 5), "pass": c9}},
           "state": "PASS" if (c3 and c9) else "NO-VERDICT",
           "runtime_s": round(time.time() - t0, 1)}
    pr = ROOT / "experiments" / "E49b" / "PREREGISTRATION.md"
    out["governing_prereg_sha256"] = hashlib.sha256(pr.read_bytes()).hexdigest()
    dst = ROOT / a.out
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, ensure_ascii=False, indent=1), "utf-8")
    os.replace(tmp, dst)
    print("\nC3 功定义：逐路径恒等式 worst rel = %.2e ；积分式 vs 精确值(粗,细) = %s -> %s"
          % (worst_bal, {str(k): [round(c, 5), round(f, 5)] for k, (c, f) in c3det.items()},
             "过" if c3 else "不过"))
    for k, (d, t) in conv.items():
        print("C9 eps=%.0e：dt 漂移 %.5f ≤ 合成实测SE %.5f ? %s"
              % (k, d, t, "过" if d <= t else "不过"))
    print("独立求积 ΔF_random =", out["deltaF_quad_random"])
    print("独立求积 ΔF_known  =", out["deltaF_quad_known"])
    print("state =", out["state"], "| %.1fs" % out["runtime_s"])
    return 0 if (c3 and c9) else 1


if __name__ == "__main__":
    raise SystemExit(main())
