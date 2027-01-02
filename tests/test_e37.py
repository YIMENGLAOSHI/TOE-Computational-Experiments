#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E37 守卫：差分消零点、增益不动斜率、判据不吃标签、反向对照必须触发。

不重跑整套年代矩阵（贵）；这里钉的是**工具性质**：实现被改坏时必须红。
"""
import ast
import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E37 import run_e37 as e37                                    # noqa: E402


class TestCoreMechanics(unittest.TestCase):
    def test_differencing_kills_additive_offset_exactly(self):
        """无噪声时，同一组数据加不加零点，差分估计的 α 必须逐字相同。"""
        clean = e37.gen(0.0, 1.0, 2.5, e37.SEED_BASE, sigma=0.0)
        shift = e37.gen(0.35, 1.0, 2.5, e37.SEED_BASE, sigma=0.0)
        self.assertEqual(e37.diff_alpha([clean]), e37.diff_alpha([shift]))
        self.assertAlmostEqual(e37.diff_alpha([clean]), 2.5, places=4)

    def test_pooled_naive_fit_is_biased_by_offset(self):
        """合并拟合必须暴露零点漂移（单年代自拟合永远暴露不了，那是 rev1 踩过的坑）。"""
        eras = [e37.gen(0.0, 1.0, 2.5, e37.SEED_BASE, sigma=0.0),
                e37.gen(0.35, 1.0, 2.5, e37.SEED_BASE, sigma=0.0)]
        _s, per = e37.naive(eras)
        self.assertGreater(abs(per[1] - per[0]), 1e-6,
                           "零点不同却残差均值相同：N 的分组残差算错了")

    def test_single_era_residual_mean_is_vacuous(self):
        """反向确认：单年代拟合的残差均值恒为 0 —— 这正是 rev1 的 Y1 空转原因。"""
        _s, per = e37.naive([e37.gen(0.35, 1.0, 2.5, e37.SEED_BASE)])
        self.assertAlmostEqual(per[0], 0.0, places=12)

    def test_gain_moves_level_by_exactly_log_g(self):
        """增益的精确效应：log-log 下平移 log(g)、不动斜率。

        精确版只在**无噪声极限**下断言：有噪声时低 x 档信号仅 0.15 而 σ=0.05，
        log 空间噪声约 1/3，截距不确定度就有 ~0.1，拿小数两位去卡它是把物理写错
        （我第一版就是这么错的）。所以：无噪声验等式，有噪声只验冻结容差 0.15。
        """
        import math
        b0 = e37.gen(0.0, 1.0, 2.5, e37.SEED_BASE + 5, sigma=0.0)
        g0 = e37.gen(0.0, 1.5, 2.5, e37.SEED_BASE + 5, sigma=0.0)
        self.assertNotEqual(b0, g0, "增益没进信号：rev1 的空转 bug 复发")

        def intercept(slope, series):
            xs = [math.log(x) for x in e37.XS]
            ys = [math.log(sum(r) / len(r)) for r in series]
            return sum(ys) / len(ys) - slope * (sum(xs) / len(xs))

        sb, _ = e37.era_slope(b0)
        sg, _ = e37.era_slope(g0)
        self.assertAlmostEqual(intercept(sg, g0) - intercept(sb, b0),
                               math.log(1.5), places=9)
        self.assertAlmostEqual(sg, sb, places=9)
        # 有噪声：斜率仍须落在冻结容差内
        bn = e37.gen(0.0, 1.5, 2.5, e37.SEED_BASE + 5)
        self.assertLessEqual(abs(e37.era_slope(bn)[0] - 2.5), 0.15)

    def test_exponent_shift_is_not_rescued(self):
        """Y4 的单元版：换了指数，差分也救不回来（这正是我们要的边界）。"""
        a = e37.diff_alpha([e37.gen(0.0, 1.0, 2.2, e37.SEED_BASE, sigma=0.0)])
        self.assertGreater(abs(a - 2.5), 0.15)


class TestFrozenDesign(unittest.TestCase):
    def test_estimator_code_never_sees_the_labels(self):
        """D/P 的实现里不得出现真值名：alpha_true / b_e / A_TRUE 等只能属于生成器。"""
        tree = ast.parse((ROOT / "experiments" / "E37" / "run_e37.py")
                         .read_text("utf-8"))
        banned = {"A_TRUE", "ALPHA_TRUE", "SIGMA", "FAMS"}
        for fn in ("diff_alpha", "era_slope", "mismatch", "ols"):
            node = next((n for n in ast.walk(tree)
                         if isinstance(n, ast.FunctionDef) and n.name == fn), None)
            self.assertIsNotNone(node, "找不到估计量函数 " + fn)
            used = {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
            self.assertFalse(used & banned,
                             "%s 引用了真值常量 %s" % (fn, used & banned))

    def test_preregistration_frozen_and_present(self):
        f = ROOT / "experiments" / "E37" / "PREREGISTRATION.md"
        self.assertGreater(len(f.read_bytes()), 1500, "预注册被截断？")

    def test_seeds_are_explicit(self):
        src = (ROOT / "experiments" / "E37" / "run_e37.py").read_text("utf-8")
        self.assertIn("SEED_BASE", src)
        self.assertNotIn("random.seed()", src)


class TestDegenerateAndReverse(unittest.TestCase):
    def test_single_rung_refuses_instead_of_returning_zero(self):
        one = [e37.gen(0.0, 1.0, 2.5, e37.SEED_BASE)[0]]
        self.assertIsNone(e37.diff_alpha([one]))
        self.assertIsNone(e37.mismatch(one, one))

    def test_reverse_control_must_fire(self):
        """把阈值放宽到 50σ，异规律配对也必须全部判不出——否则检测器在空转。"""
        hit = 0
        for i in range(6):
            s1 = e37.gen(0.0, 1.0, 2.5, e37.SEED_BASE + 2100 + i)
            s2 = e37.gen(0.0, 1.0, 2.2, e37.SEED_BASE + 2500 + i)
            hit += bool(e37.mismatch(s1, s2, k=50.0))
        self.assertEqual(hit, 0, "空转检测器：放宽到 50σ 仍然说有失配")


class TestDeterminism(unittest.TestCase):
    def test_quick_mode_reproducible_and_writes_no_verdict(self):
        import re as _re

        def norm(s):
            return _re.sub(r"\| [\d.]+s\s*$", "", s.strip())

        a = subprocess.run([sys.executable, "-m", "experiments.E37.run_e37",
                            "--mode", "quick"], cwd=ROOT, capture_output=True,
                           text=True, timeout=1800)
        b = subprocess.run([sys.executable, "-m", "experiments.E37.run_e37",
                            "--mode", "quick"], cwd=ROOT, capture_output=True,
                           text=True, timeout=1800)
        self.assertEqual(norm(a.stdout), norm(b.stdout), "quick 两次结果不同")
        doc = json.loads((ROOT / "evidence" / "ledgers" / "E37_quick.json")
                         .read_text("utf-8"))
        doc.pop("runtime_s", None)
        self.assertEqual(doc["mode"], "quick")
        self.assertTrue((ROOT / "evidence" / "ledgers" / "E37_raw.json").exists(),
                        "full 档台账缺失：裁决无凭据")


if __name__ == "__main__":
    unittest.main(verbosity=2)
