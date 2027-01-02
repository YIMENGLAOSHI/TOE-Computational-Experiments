#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E48 守卫：两条吸引子算法必须一致、扰动保持度序列、退化输入拒绝、反向对照必须塌。

Z3 在 full 档碎了（一致率随编辑数非单调），这条**结果是发现**，不是断言目标；
这里钉的是工具性质：如果哪天实现被改坏，本文件必须红。
"""
import ast
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E48 import run_e48 as e48                                    # noqa: E402


def _degs(n, edges):
    out = [0] * n
    ind = [0] * n
    for u, v, _s in edges:
        out[u] += 1
        ind[v] += 1
    return sorted(ind), sorted(out), len(edges)


class TestInstruments(unittest.TestCase):
    def test_two_attractor_implementations_agree(self):
        """C1 的单元版：剥叶 vs Floyd 必须给出同一环长多重集。"""
        for n in (5, 6):
            for j in range(8):
                e = e48.gen_net(n, e48.SEED_BASE + j)
                self.assertEqual(e48.cycles_by_peeling(n, e, 0),
                                 e48.cycles_by_floyd(n, e, 0),
                                 "n=%d 实例 %d 两条算法分歧" % (n, j))

    def test_rewire_preserves_degree_sequence_and_sign_multiset(self):
        """P1 的前提：度保持重连不许改度序列、边数与符号多重集。"""
        for j in range(10):
            n = 6
            e = e48.gen_net(n, e48.SEED_BASE + 40 + j)
            r = e48.rewire(n, e, e48.SEED_BASE + j)
            self.assertEqual(_degs(n, e), _degs(n, r))
            self.assertEqual(sorted(s for _u, _v, s in e),
                             sorted(s for _u, _v, s in r))

    def test_flip_sign_preserves_graph_structure(self):
        e = e48.gen_net(5, e48.SEED_BASE + 7)
        f = e48.flip_sign(e, e48.SEED_BASE + 3)
        self.assertEqual([(u, v) for u, v, _s in e],
                         [(u, v) for u, v, _s in f])

    def test_degenerate_inputs_refuse(self):
        self.assertIsNone(e48.gen_net(2, e48.SEED_BASE))
        self.assertIsNone(e48.gen_net(1, e48.SEED_BASE))
        self.assertIsNotNone(e48.gen_net(3, e48.SEED_BASE))

    def test_phenotype_is_deterministic(self):
        n = 5
        e = e48.gen_net(n, e48.SEED_BASE + 9)
        self.assertEqual(e48.cycles_by_peeling(n, e, 0),
                         e48.cycles_by_peeling(n, e, 0))

    def test_identity_control_same_background(self):
        """C4：不改任何东西，表型必须逐字相同。"""
        n = 6
        e = e48.gen_net(n, e48.SEED_BASE + 11)
        self.assertEqual(e48.cycles_by_peeling(n, e, 1),
                         e48.cycles_by_peeling(n, e, 1))


class TestFrozenDesign(unittest.TestCase):
    def test_phenotype_code_never_reads_labels(self):
        tree = ast.parse((ROOT / "experiments" / "E48" / "run_e48.py")
                         .read_text("utf-8"))
        banned = {"seed", "SEED_BASE", "PER_SIZE"}
        for fn in ("step", "cycles_by_peeling", "cycles_by_floyd", "indeg"):
            node = next((x for x in ast.walk(tree)
                         if isinstance(x, ast.FunctionDef) and x.name == fn), None)
            self.assertIsNotNone(node, "找不到 " + fn)
            used = {x.id for x in ast.walk(node) if isinstance(x, ast.Name)}
            self.assertFalse(used & banned,
                             "%s 引用了实例标签 %s" % (fn, used & banned))

    def test_preregistration_frozen_and_marked(self):
        f = ROOT / "experiments" / "E48" / "PREREGISTRATION.md"
        t = f.read_text("utf-8")
        self.assertGreater(len(t), 1500, "预注册被截断？")
        self.assertIn("not-executed", t,
                      "预注册仍标 not-executed，但 E48 已执行 —— 状态行必须更新")


class TestReverseControl(unittest.TestCase):
    def test_phenotype_as_size_must_show_zero_gap(self):
        """表型换成边数（与接法、符号都无关）：重连与翻转都必须恒不改它。

        第一版我写成 `n != len(rewire(...))` —— 边数恒为 2n，那条断言从一开始就在
        拿规模和一个常量比，是测试自己的算错，不是仪器的错。
        """
        for j in range(10):
            n = 6
            e = e48.gen_net(n, e48.SEED_BASE + 60 + j)
            self.assertEqual(len(e), len(e48.rewire(n, e, j)),
                             "度保持重连改变了边数：P1 的前提不成立")
            self.assertEqual(len(e), len(e48.flip_sign(e, j)),
                             "符号翻转改变了边数：P2 的前提不成立")


if __name__ == "__main__":
    unittest.main(verbosity=2)
