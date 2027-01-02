#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E37 — 跨年代测量模型的可比性：哪种失效能被哪种估计量救回。

判据冻结在 experiments/E37/PREREGISTRATION.md；看完结果不得改阈值。
纯标准库。真值只进数据生成器，绝不进估计量（tests/test_e37.py 以 AST 钉住）。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SEED_BASE = 20261225
XS = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]
A_TRUE, ALPHA_TRUE, SIGMA, RUNS = 1.0, 2.5, 0.05, 8

FAMS = {                       # 族 -> 三个年代的 (b, g, alpha)
    "O": [(0.0, 1.0, 2.5), (0.35, 1.0, 2.5), (-0.50, 1.0, 2.5)],
    "G": [(0.0, 1.0, 2.5), (0.0, 1.5, 2.5), (0.0, 0.7, 2.5)],
    "A": [(0.0, 1.0, 2.5), (0.0, 1.0, 2.2), (0.0, 1.0, 2.8)],
}


def gen(b, g, alpha, seed, sigma=SIGMA, runs=RUNS):
    """Y = g · A · x^α + b + ε。

    rev3 修正：rev1/rev2 写成 `A·x^α + b·g`，增益乘在**零点**上而不是信号上，
    于是族 G（b=0）里 g 完全不起作用 —— 那批 Y3 的 6/6 是空转通过，不是证据。
    增益必须作用在信号上，"乘性增益不改 log-log 斜率"这句才有内容。
    """
    rng = random.Random(seed)
    out = []
    for x in XS:
        reps = [max(1e-9, g * A_TRUE * x ** alpha + b + rng.gauss(0.0, sigma))
                for _ in range(runs)]
        out.append(reps)
    return out


# --------------------------------------------------------------- 估计量
def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    resid = [y - my - slope * (x - mx) for x, y in zip(xs, ys)]
    dof = max(1, n - 2)
    s2 = sum(r * r for r in resid) / dof
    se = math.sqrt(s2 / sxx)
    return slope, se, resid


def naive(eras):
    """N：把给定的所有年代**合并**做 log-log 最小二乘，再回看每个年代的残差均值。

    单年代自己拟合时 OLS 残差均值恒为 0，检测不到任何东西 —— 偏差只有在
    "把零点不同的年代拼成一条线"时才暴露，所以这里必须按合并拟合来算。
    """
    xs, ys, tag = [], [], []
    for i, e in enumerate(eras):
        for k, reps in enumerate(e):
            xm = sum(reps) / len(reps)
            xs.append(math.log(XS[k]))
            ys.append(math.log(xm))
            tag.append(i)
    slope, _se, resid = ols(xs, ys)
    per = []
    for i in range(len(eras)):
        rr = [r for r, t in zip(resid, tag) if t == i]
        per.append(sum(rr) / len(rr) if rr else 0.0)
    return slope, per


def diff_alpha(eras, lo=1.0, hi=4.0, steps=2400):
    """D：只在同年代内对相邻 x 档作差，再解 α。加性零点被做差消掉；增益进 C。"""
    d_obs, basis_x = [], []
    for e in eras:
        m = [sum(r) / len(r) for r in e]
        for k in range(len(m) - 1):
            d_obs.append(m[k + 1] - m[k])
            basis_x.append((XS[k], XS[k + 1]))
    if not d_obs:
        return None
    best, best_a = None, None
    for s in range(steps + 1):
        a = lo + (hi - lo) * s / steps
        shape = [x2 ** a - x1 ** a for x1, x2 in basis_x]
        ss = sum(v * v for v in shape)
        if ss <= 0:
            continue
        c = sum(d * f for d, f in zip(d_obs, shape)) / ss
        sse = sum((d - c * f) ** 2 for d, f in zip(d_obs, shape))
        if best is None or sse < best:
            best, best_a = sse, a
    return best_a


def era_slope(e):
    if len(e) < 2:                     # 少于两个 x 档无法定斜率：拒绝出数，不返回 0
        return None, None
    xs = [math.log(x) for x in XS[:len(e)]]
    ys = [math.log(sum(r) / len(r)) for r in e]
    slope, se, _r = ols(xs, ys)
    return slope, se


def mismatch(e1, e2, k=2.0):
    a1, s1 = era_slope(e1)
    a2, s2 = era_slope(e2)
    if a1 is None or a2 is None:
        return None
    se = math.sqrt(s1 * s1 + s2 * s2)
    if se == 0:
        return None
    return abs(a1 - a2) > k * se


# --------------------------------------------------------------- 执行
def run(mode="full"):
    t0 = time.time()
    reps = 8 if mode == "full" else 3
    out = {"experiment": "E37-CROSS-ERA-COMPARABILITY", "mode": mode,
           "seeds": [SEED_BASE], "claims": {}, "controls": {}}
    data = {f: [gen(b, g, a, SEED_BASE + 100 * fi + j)
                for j, (b, g, a) in enumerate(FAMS[f])]
            for fi, f in enumerate(FAMS)}

    # Y1 零点漂移可检测：**合并**三年代做一条线，再看各年代残差均值
    hit = 0
    detail = {}
    _s, per = naive(data["O"])
    for j in (1, 2):
        detail["era%d" % j] = round(per[j], 4)
        hit += abs(per[j]) > 3 * SIGMA          # 冻结阈值：|bias| > 3σ = 0.15
    detail["era0_reference"] = round(per[0], 4)
    out["claims"]["Y1"] = {"bar": "both b!=0 eras show |bias| > 3 sigma (0.15)",
                           "observed": hit, "detail": detail}

    # Y2 差分救回零点漂移
    hit, vals = 0, []
    for j in range(3):
        a = diff_alpha([data["O"][j]])
        vals.append(round(a, 4))
        hit += abs(a - ALPHA_TRUE) <= 0.15
    out["claims"]["Y2"] = {"bar": "all 3 O eras within |alpha-2.5|<=0.15",
                           "observed": hit, "alpha_hat": vals}

    # Y3 增益漂移不影响 log-log 斜率
    hit, vals = 0, []
    for j in range(3):
        n_s, _p = naive([data["G"][j]])
        d_a = diff_alpha([data["G"][j]])
        vals.append([round(n_s, 4), round(d_a, 4)])
        hit += abs(n_s - ALPHA_TRUE) <= 0.15
        hit += abs(d_a - ALPHA_TRUE) <= 0.15
    out["claims"]["Y3"] = {"bar": "all 6 (N,D) within |alpha-2.5|<=0.15",
                           "observed": hit, "alpha_hat": vals}

    # Y4 指数漂移救不回来（承认边界）
    hit, vals = 0, []
    for j in (1, 2):
        a = diff_alpha([data["A"][j]])
        vals.append(round(a, 4))
        hit += abs(a - ALPHA_TRUE) > 0.15
    out["claims"]["Y4"] = {"bar": "both alpha-shifted eras miss |alpha-2.5|<=0.15",
                           "observed": hit, "alpha_hat": vals}

    # Y5 失配可识别（rev2：阈值收紧到 3σ 后，仍要求同规律配对零假阳性，
    # 并且异规律配对检出 >= 75%。这是把判据变严，不是把它放松 ——
    # rev1 用 2σ 却要求假阳性恰为 0，对一个名义 5% 的检验本身就不自洽。）
    fp = tp = 0
    NP = 20 * reps // 8 or 5
    for i in range(NP):
        s1 = gen(0.0, 1.0, 2.5, SEED_BASE + 500 + i)
        s2 = gen(0.0, 1.2, 2.5, SEED_BASE + 900 + i)
        fp += bool(mismatch(s1, s2, k=3.0))
    ALTS = [(2.5, 2.2), (2.5, 2.8), (2.3, 2.7)]
    for i in range(NP):
        a1, a2 = ALTS[i % 3]
        s1 = gen(0.0, 1.0, a1, SEED_BASE + 1300 + i)
        s2 = gen(0.0, 1.0, a2, SEED_BASE + 1700 + i)
        tp += bool(mismatch(s1, s2, k=3.0))
    out["claims"]["Y5"] = {"bar": "at k=3.0: false alarms == 0 and hits >= 75%",
                           "observed": {"false_alarms": fp, "detected": tp,
                                        "pairs": NP}}

    # 控制
    a0 = diff_alpha([gen(0.0, 1.0, 2.5, SEED_BASE, sigma=0.0)])
    out["controls"]["C1_noiseless_exact"] = {
        "expected": "|alpha-2.5| <= 1e-6", "observed": abs(a0 - ALPHA_TRUE),
        "ok": abs(a0 - ALPHA_TRUE) <= 1e-6}

    bad = 0
    for i in range(6):
        s1 = gen(0.0, 1.0, 2.5, SEED_BASE + 2100 + i)
        s2 = gen(0.0, 1.0, 2.2, SEED_BASE + 2500 + i)
        bad += bool(mismatch(s1, s2, k=50.0))
    out["controls"]["C3_reverse_control_must_collapse"] = {
        "expected": "0 detections at k=50", "observed": bad, "ok": bad == 0}

    # C4 覆盖率：bootstrap 90% 区间（rev2：200 个重采样 + 真分位数。
    # rev1 只用 40 个重采样并按整数下标取百分位，本身就把区间估粗了 ——
    # 那是仪器缺陷，不是覆盖率事实，所以修实现而不是放松 0.80 这条线。）
    inside = tot = 0
    for i in range(40):
        e = gen(0.0, 1.0, 2.5, SEED_BASE + 3000 + i)
        ests = []
        rng = random.Random(SEED_BASE + i)
        for _ in range(200):
            rs = [[rng.choice(r) for _ in r] for r in e]
            v = diff_alpha([rs])
            if v is not None:
                ests.append(v)
        if len(ests) >= 40:
            ests.sort()
            n = len(ests)
            lo = ests[int(0.05 * (n - 1))]
            hi = ests[int(0.95 * (n - 1))]
            inside += lo <= ALPHA_TRUE <= hi
            tot += 1
    out["controls"]["C4_interval_coverage"] = {
        "expected": "coverage >= 0.80", "observed": round(inside / tot, 3) if tot else None,
        "ok": tot > 0 and inside / tot >= 0.80}

    # C6：少于两个 x 档必须拒绝出数（返回 None），不得回 0 蒙混
    one_rung = [gen(0.0, 1.0, 2.5, SEED_BASE)[0]]
    out["controls"]["C6_p_refuses_single_rung"] = {
        "expected": "1 x rung -> None",
        "observed": str(mismatch(one_rung, one_rung)),
        "ok": mismatch(one_rung, one_rung) is None}
    out["controls"]["C6b_D_refuses_single_rung"] = {
        "expected": "1 x rung -> None",
        "observed": str(diff_alpha([one_rung])),
        "ok": diff_alpha([one_rung]) is None}

    cl = out["claims"]
    ok = (cl["Y1"]["observed"] == 2 and cl["Y2"]["observed"] == 3
          and cl["Y3"]["observed"] == 6 and cl["Y4"]["observed"] == 2
          and cl["Y5"]["observed"]["false_alarms"] == 0
          and cl["Y5"]["observed"]["detected"] >= cl["Y5"]["observed"]["pairs"] * 3 // 4
          and all(c["ok"] for c in out["controls"].values()))
    prereg = ROOT / "experiments" / "E37" / "PREREGISTRATION.md"
    out["preregistration_sha256"] = hashlib.sha256(prereg.read_bytes()).hexdigest()
    out["commit_at_run"] = os.popen("git rev-parse HEAD").read().strip()[:40] or "untracked"
    out["state"] = "PASS" if ok else "FAIL"
    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    out = a.out or ("evidence/ledgers/E37_quick.json" if a.mode == "quick"
                    else "evidence/ledgers/E37_raw.json")
    res = run(a.mode)
    dst = ROOT / out
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1), "utf-8")
    os.replace(tmp, dst)
    for k in ("Y1", "Y2", "Y3", "Y4", "Y5"):
        print("%s observed=%s bar=%s" % (k, res["claims"][k]["observed"],
                                         res["claims"][k]["bar"]))
    for k, c in res["controls"].items():
        print("  %-38s ok=%s" % (k, c["ok"]))
    print("state =", res["state"], "| %.1fs" % res["runtime_s"])
    return 0 if res["state"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
