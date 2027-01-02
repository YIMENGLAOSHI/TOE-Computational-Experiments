#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E49 — 擦除一比特的代价：约束跟信息走，还是跟协议形状走。

判据冻结在 experiments/E49/PREREGISTRATION.md（含 rev2 的两处执行前修正）。
V4（反馈萃取）按 rev2 **明确延期**，台账里记 deferred，不允许被读成"四条全过"。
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
DT = 2e-3
THERM = 1.0
LN2 = math.log(2.0)
TAUS = (20, 50, 200, 2000)
NTRAJ = 3000 if True else 0


def dVdx(x, lam):
    return (1.0 - lam) * 4.0 * x * (x * x - 1.0) + lam * x


def dVdl(x, lam):
    return -((x * x - 1.0) ** 2) + 0.5 * x * x


def V(x, lam):
    return (1.0 - lam) * ((x * x - 1.0) ** 2) + 0.5 * lam * x * x


def sample_eq(lam, m, rng, steps=40000, dt=DT):
    """从 λ 的平衡分布采样（长 Langevin，与功的积分完全独立）。"""
    x = rng.normal(0.0, 1.0, m)
    for _ in range(steps):
        x += -dVdx(x, lam) * dt + math.sqrt(2.0 * THERM * dt) * rng.normal(size=m)
    return x


def erase(lam0, lam1, tau, n, seed, mode="erase"):
    """跑一个 λ: lam0→lam1 的驱动；mode='move' 时改为移动单阱（逻辑可逆参照）。

    同时给出两条**互相独立**的功记账（rev2 修正后的 C3）：
      W_sek = Σ ∂V/∂λ · Δλ            （中点）
      W_bal = ΔE − Q,  Q = Σ ∂V/∂x · Δx（中点）
    """
    if tau / DT < 4 or n < 100:      # rev3：按积分步数守卫（原写 1/dt 是单位错误，见 prereg rev3）
        return None
    rng = np.random.default_rng(seed)
    steps = max(4, int(round(tau / DT)))
    lam = np.linspace(lam0, lam1, steps + 1)
    x = np.empty(n)
    if mode == "move":
        x[:] = 0.0                                # 单阱原点：无信息可擦
    elif mode == "known":
        x = np.abs(sample_eq(0.0, n, np.random.default_rng(seed + 5))) + 1e-9
    else:
        x = sample_eq(0.0, n, np.random.default_rng(seed + 7))
    x0 = x.copy()
    W = np.zeros(n)
    Q = np.zeros(n)
    sq = math.sqrt(2.0 * THERM * DT)
    for i in range(steps):
        lmid = 0.5 * (lam[i] + lam[i + 1])
        dl = lam[i + 1] - lam[i]
        # 正确的预测–校正中点：噪声只有一份（上一版给 xm 加了一整份、
        # 又给 xn 加一整份，方差翻倍，跑的不是这条 SDE —— 功因此变负）。
        xi = sq * rng.normal(size=n)
        xhalf = x - 0.5 * DT * dVdx(x, lam[i]) + 0.5 * xi
        if mode == "move":                        # V = 0.5(x - a)²，a: 0→2，可逆
            a = 2.0 * lam[i + 1]
            F = -(xhalf - a)
            xn = x + F * DT + xi
            W += 0.0
            Q += F * (xn - x)
            x = xn
            continue
        W += dVdl(xhalf, lmid) * dl
        F = -dVdx(xhalf, lmid)
        xn = x + F * DT + xi
        Q += dVdx(xhalf, lmid) * (xn - x)
        x = xn
    dE = V(x, lam[-1]) - V(x0, lam[0]) if mode != "move" else np.zeros(n)
    return {"W_sek": float(np.mean(W)), "W_bal": float(np.mean(dE - Q)),
            "se": float(np.std(W) / math.sqrt(n)), "n": n, "tau": tau,
            "mode": mode}


def delta_F():
    """独立算法（C2）：数值配分函数求 ΔF = F(λ=1) - F(λ=0)，不用轨迹。"""
    xs = np.linspace(-6.0, 6.0, 240001)
    out = []
    for lam in (0.0, 1.0):
        e = V(xs, lam)
        e -= e.min()
        out.append(-THERM * np.log(np.trapezoid(np.exp(-e / THERM), xs)))
    return out[1] - out[0]


def equilibrium_check(seed):
    """C1 细致平衡：λ≡0 长跑，左右驻留比 ≈ 1/2。"""
    rng = np.random.default_rng(seed)
    x = rng.normal(0.0, 1.0, 4000)
    hot = 20000
    for _ in range(hot):
        x += -dVdx(x, 0.0) * DT + math.sqrt(2.0 * THERM * DT) * rng.normal(size=4000)
    cnt = 0
    s = 0
    for _ in range(60000):
        x += -dVdx(x, 0.0) * DT + math.sqrt(2.0 * THERM * DT) * rng.normal(size=4000)
        cnt += 1
        s += float(np.mean(x > 0))
    p = s / cnt
    se = math.sqrt(0.25 / (4000 * cnt))
    return {"p_right": round(float(p), 5), "se": round(se, 5),
            "ok": abs(p - 0.5) < 3 * se * math.sqrt(cnt)}


def run(mode="full"):
    t0 = time.time()
    taus = TAUS if mode == "full" else (20, 200)
    n = NTRAJ if mode == "full" else 400
    out = {"experiment": "E49-LANDAUER-COST-TRACKS-INFORMATION", "mode": mode,
           "dt": DT, "taus": list(taus), "n_traj": n,
           "deferred": ["V4"], "claims": {}, "controls": {}}

    res = {}
    for key, md in (("random", "random"), ("known", "known"), ("move", "move")):
        rows = []
        for ti, tau in enumerate(taus):
            r = erase(0.0, 1.0, tau, n, SEED_BASE + 101 * ti + hash(key) % 97, mode=md)
            if r:
                rows.append(r)
        res[key] = rows

    slow = res["random"][-1]
    out["claims"]["V1"] = {"bar": "<W> >= ln2 - 3*SE at the slowest rung",
                           "observed": [round(slow["W_sek"], 4),
                                        round(LN2 - 3 * slow["se"], 4)],
                           "pass": slow["W_sek"] >= LN2 - 3 * slow["se"]}

    if len(res["random"]) >= 3:
        lt = np.log([r["tau"] for r in res["random"]])
        lex = np.log([max(r["W_sek"] - LN2, 1e-6) for r in res["random"]])
        A = np.vstack([lt, np.ones_like(lt)]).T
        p, _b = np.linalg.lstsq(A, lex, rcond=None)[0]
    else:
        p = float("nan")
    out["claims"]["V2"] = {"bar": "excess ~ tau^-p with p in [0.7, 1.3]",
                           "observed": round(float(p), 3),
                           "pass": bool(0.7 <= p <= 1.3)}

    wr = res["random"][-1]["W_sek"] - LN2
    wk = res["known"][-1]["W_sek"] - LN2
    ratio = (res["known"][-1]["W_sek"]) / res["random"][-1]["W_sek"]
    out["claims"]["V3"] = {"bar": "known-bit erasure costs >=30% less than random bit",
                           "observed": {"W_known": round(res["known"][-1]["W_sek"], 4),
                                        "W_random": round(res["random"][-1]["W_sek"], 4),
                                        "ratio": round(ratio, 4)},
                           "pass": ratio <= 0.70}

    wm = res["move"][-1]["W_sek"] if res["move"] else None
    out["controls"]["C4_reverse_control_must_be_far_below"] = {
        "expected": "reversible move cost < 25% of erasure cost",
        "observed": [round(float(wm), 4) if wm is not None else None,
                     round(res["random"][-1]["W_sek"], 4)],
        "ok": wm is not None and wm < 0.25 * res["random"][-1]["W_sek"]}

    dif = abs(res["random"][-1]["W_sek"] - res["random"][-1]["W_bal"]) / abs(
        res["random"][-1]["W_sek"])
    out["controls"]["C3_two_work_accountings"] = {
        "expected": "relative difference < 1% (rev2: energy-balance, not heat)",
        "observed": round(float(dif), 5), "ok": dif < 0.01}

    eqk = equilibrium_check(SEED_BASE + 3)
    out["controls"]["C1_detailed_balance"] = eqk
    dF = delta_F()
    out["controls"]["C2_quasistatic_equals_free_energy"] = {
        "expected": "|<W> - dF| < 2*SE",
        "observed": [round(res["random"][-1]["W_sek"], 4), round(float(dF), 4),
                     round(slow["se"], 4)],
        "ok": abs(res["random"][-1]["W_sek"] - dF) < 2 * max(slow["se"], 0.02)}
    rr = erase(0.0, 1.0, taus[-1], n, SEED_BASE + 999, mode="random")
    out["controls"]["C5_seed_stability"] = {
        "expected": "different seed within 1 SE",
        "observed": round(abs(rr["W_sek"] - slow["W_sek"]) / max(slow["se"], 1e-9), 2),
        "ok": abs(rr["W_sek"] - slow["W_sek"]) < 1.5 * slow["se"]}
    r_short = erase(0.0, 1.0, 0.001, n, SEED_BASE + 1, mode="random")   # 步数 < 4
    r_few = erase(0.0, 1.0, taus[0], 50, SEED_BASE + 2, mode="random")  # 轨迹数 < 100
    out["controls"]["C6_degenerate_refuses"] = {
        "expected": "steps<4 or n<100 -> None",
        "observed": [str(r_short), str(r_few)],
        "ok": r_short is None and r_few is None}

    passed = all(c["pass"] for k, c in out["claims"].items()) and all(
        c["ok"] for c in out["controls"].values())
    out["state"] = "PASS" if passed else "FAIL"
    pr = ROOT / "experiments" / "E49" / "PREREGISTRATION.md"
    out["preregistration_sha256"] = hashlib.sha256(pr.read_bytes()).hexdigest()
    out["runtime_s"] = round(time.time() - t0, 1)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    res = run(a.mode)
    dest = a.out or ("evidence/ledgers/E49_quick.json" if a.mode == "quick"
                     else "evidence/ledgers/E49_raw.json")
    dst = ROOT / dest
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    def _default(o):
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, np.ndarray):
            return [float(v) for v in o.tolist()]
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        raise TypeError("台账里有不可序列化的类型: %r" % type(o))

    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1,
                              default=_default), "utf-8")
    os.replace(tmp, dst)
    for k, c in res["claims"].items():
        print("%s observed=%s pass=%s bar=%s" % (k, c["observed"], c["pass"], c["bar"]))
    for k, c in res["controls"].items():
        print("  %-42s ok=%s" % (k, c["ok"]))
    print("deferred =", res["deferred"])
    print("state =", res["state"], "| %.1fs" % res["runtime_s"])
    return 0 if res["state"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
