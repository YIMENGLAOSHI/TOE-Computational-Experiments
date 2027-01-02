#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E49b — 合并段擦除：随机比特花 T ln2，已知比特不花钱。

判据冻结在 experiments/E49b/PREREGISTRATION.md（rev2 把范围收窄为只算合并段）。
势 V(x;a) = 0.5k(|x| - a)^2，k = T = 1：a: a0 -> 0 把两个标签并成一个状态。
关键是 a 改变时**阱底曲率恒为 k**，所以 ΔF 只可能来自"少了一个阱"，不掺刚度变化。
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
THERM = 1.0
DT = 2e-3
A0 = 3.0
LN2 = math.log(2.0)
TAUS = (20, 50, 200, 2000)
NTRAJ = 3000


def a_of_s(s):
    return A0 * 0.5 * (1.0 + math.cos(math.pi * min(max(s, 0.0), 1.0)))


def dVdx(x, a):
    return K * np.sign(x) * (np.abs(x) - a)      # x=0 处力不连续：取所在点符号


def dVda(x, a):
    return -K * (np.abs(x) - a)                  # 不含 sign：对 a 求导


def dF_free(a):
    """独立算法（不用轨迹）：数值配分函数给 F(a) = -T ln Z(a)。"""
    xs = np.linspace(-8.0, 8.0, 400001)
    V = 0.5 * K * (np.abs(xs) - a) ** 2
    return -THERM * math.log(float(np.trapezoid(np.exp(-V / THERM), xs)))


def dF_one_sided(a):
    """已知臂：粒子只占 x>0 那一侧的阱，用同一套求积但限制在半轴。"""
    xs = np.linspace(0.0, 8.0, 200001)
    V = 0.5 * K * (np.abs(xs) - a) ** 2
    return -THERM * math.log(float(np.trapezoid(np.exp(-V / THERM), xs)))


def merge(tau, n, seed, arm, dt=None):
    dt = DT if dt is None else dt
    if tau / dt < 4 or n < 100:
        return None
    rng = np.random.default_rng(seed)
    steps = int(round(tau / dt))
    a = np.array([a_of_s(i / steps) for i in range(steps + 1)])
    lab = (np.where(rng.random(n) < 0.5, -1.0, 1.0) if arm == "random"
           else np.ones(n))
    x = lab * a[0] + rng.normal(0.0, math.sqrt(THERM / K), n)
    x0 = x.copy()
    W = np.zeros(n)
    Q = np.zeros(n)
    sq = math.sqrt(2.0 * THERM * dt)
    for i in range(steps):
        xi = sq * rng.normal(size=n)
        am = 0.5 * (a[i] + a[i + 1])
        da = a[i + 1] - a[i]
        xh = x - 0.5 * dt * dVdx(x, a[i]) + 0.5 * xi     # 预测中点，噪声只一份
        W += dVda(xh, am) * da
        xn = xh - dt * dVdx(xh, am) + 0.5 * xi           # 校正
        Q += dVdx(xh, am) * (xn - x)
        x = xn
    if arm == "random":
        f0 = dF_free(a[0])
        f1 = dF_free(a[-1])
    else:
        f0 = dF_one_sided(a[0])
        f1 = dF_one_sided(a[-1])
    dE = 0.5 * K * (np.abs(x) - a[-1]) ** 2 - 0.5 * K * (np.abs(x0) - a[0]) ** 2
    return {"W": float(np.mean(W)), "se": float(np.std(W) / math.sqrt(n)),
            "W_bal": float(np.mean(dE - Q)), "tau": tau, "arm": arm,
            "dF_quad": float(f1 - f0)}


def run(mode="full"):
    t0 = time.time()
    taus = TAUS if mode == "full" else (20, 200)
    n = NTRAJ if mode == "full" else 400
    out = {"experiment": "E49b-MERGE-SEGMENT-ERASURE", "mode": mode,
           "a0": A0, "k": K, "T": THERM, "dt": DT, "taus": list(taus),
           "n_traj": n, "claims": {}, "controls": {}}
    R = {arm: [merge(tt, n, SEED_BASE + 71 * ti + (0 if arm == "random" else 1), arm)
               for ti, tt in enumerate(taus)] for arm in ("random", "known")}
    rs, ks = R["random"][-1], R["known"][-1]

    out["claims"]["U1"] = {"bar": "<W>_random >= T ln2 - 3 SE (slowest rung)",
                           "observed": [round(rs["W"], 4), round(LN2 - 3 * rs["se"], 4)],
                           "pass": rs["W"] >= LN2 - 3 * rs["se"]}
    out["claims"]["U2"] = {"bar": "|<W>_known| <= 3 SE + 0.05",
                           "observed": [round(ks["W"], 4), round(3 * ks["se"] + 0.05, 4)],
                           "pass": abs(ks["W"]) <= 3 * ks["se"] + 0.05}
    gap = rs["W"] - ks["W"]
    out["claims"]["U3"] = {"bar": "gap between arms >= T ln2 - 0.15",
                           "observed": round(gap, 4), "pass": gap >= LN2 - 0.15}
    if len(R["random"]) >= 3:
        lt = np.log([r["tau"] for r in R["random"]])
        le = np.log([max(r["W"] - LN2, 1e-9) for r in R["random"]])
        p = float(np.linalg.lstsq(np.vstack([lt, np.ones_like(lt)]).T, le,
                                  rcond=None)[0][0])
    else:
        p = float("nan")
    out["claims"]["U4"] = {"bar": "excess ~ tau^-p, p in [0.7, 1.3]",
                           "observed": round(p, 3), "pass": bool(0.7 <= p <= 1.3)}

    out["controls"]["C1_segment_endpoints"] = {
        "expected": "a(0)=a0 and a(1)=0, monotone",
        "observed": [a_of_s(0.0), a_of_s(1.0)],
        "ok": abs(a_of_s(0.0) - A0) < 1e-12 and abs(a_of_s(1.0)) < 1e-12}
    dif = abs(rs["W"] - rs["W_bal"]) / max(abs(rs["W"]), 1e-12)
    out["controls"]["C3_two_accountings"] = {
        "expected": "relative difference < 1%", "observed": round(float(dif), 5),
        "ok": dif < 0.01}
    out["controls"]["C5_independent_dF"] = {
        "expected": "quad dF_random ~ ln2 within 5%",
        "observed": [round(rs["dF_quad"], 4), round(LN2, 4)],
        "ok": abs(rs["dF_quad"] - LN2) < 0.05 * LN2}
    # C4 反向对照：两臂若是同一个混合（都 50/50），差值必须塌到噪声水平。
    # 塌不下去就说明 U3 的差来自采样实现，而不是信息。
    mix1 = merge(taus[-1], n, SEED_BASE + 991, "random")
    mix2 = merge(taus[-1], n, SEED_BASE + 992, "random")
    out["controls"]["C4_reverse_gap_collapses"] = {
        "expected": "same-mixture gap ~ 0", "observed": round(abs(mix1["W"] - mix2["W"]), 4),
        "ok": abs(mix1["W"] - mix2["W"]) < 0.05}
    half = merge(taus[-1], n, SEED_BASE, "random")            # C9：dt
    conv = merge(taus[-1], n, SEED_BASE, "random", dt=DT / 2.0)   # 同种子，dt 减半
    out["controls"]["C9_dt_convergence"] = {
        "expected": "|W(dt) - W(dt/2)| < 1 SE",
        "observed": [round(half["W"], 4), round(conv["W"], 4), round(half["se"], 4)],
        "ok": abs(half["W"] - conv["W"]) < 1.0 * max(half["se"], conv["se"])}
    out["controls"]["C7_degenerate_refuses"] = {
        "expected": "steps<4 or n<100 -> None",
        "observed": [str(merge(0.001, n, SEED_BASE, "random")),
                     str(merge(taus[0], 50, SEED_BASE, "random"))],
        "ok": merge(0.001, n, SEED_BASE, "random") is None
              and merge(taus[0], 50, SEED_BASE, "random") is None}

    out["state"] = ("PASS" if all(c["pass"] for c in out["claims"].values())
                    and all(c["ok"] for c in out["controls"].values()) else "FAIL")
    pr = ROOT / "experiments" / "E49b" / "PREREGISTRATION.md"
    out["preregistration_sha256"] = hashlib.sha256(pr.read_bytes()).hexdigest()
    out["runtime_s"] = round(time.time() - t0, 1)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    res = run(a.mode)
    dest = a.out or ("evidence/ledgers/E49b_quick.json" if a.mode == "quick"
                     else "evidence/ledgers/E49b_raw.json")
    dst = ROOT / dest
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1), "utf-8")
    os.replace(tmp, dst)
    for k, c in res["claims"].items():
        print("%s observed=%s pass=%s | %s" % (k, c["observed"], c["pass"], c["bar"]))
    for k, c in res["controls"].items():
        print("  %-32s ok=%s" % (k, c["ok"]))
    print("state =", res["state"], "| %.1fs" % res["runtime_s"])
    return 0 if res["state"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
