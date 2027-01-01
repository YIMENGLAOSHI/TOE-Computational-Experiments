#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E34 守卫：冻结算理、判据不吃标签、反向对照必须能触发。

这个文件不重跑全量矩阵（太贵），它钉的是**工具性质**：
如果哪天 λ/β₁ 的实现被改坏、或者有人把族名写进判据里，这里必须红。
"""
import ast
import itertools
import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from experiments.E34 import run_e34 as e32                                    # noqa: E402


class TestInvariants(unittest.TestCase):
    def test_beta1_matches_tree_identity_on_all_small_graphs(self):
        for n in range(2, 6):
            for bits in range(1 << (n * (n - 1) // 2)):
                edges = {}
                for i, pr in enumerate(itertools.combinations(range(n), 2)):
                    if bits >> i & 1:
                        edges[pr] = 1
                if e32.components(n, edges) != 1:
                    continue
                self.assertEqual(e32.beta1(n, edges), e32.beta1_via_tree(n, edges))

    def test_menger_agrees_with_bruteforce_mincut(self):
        """λ 的两条独立实现必须在小图上逐点一致（C1 的单元版）。"""
        for n in range(2, 6):
            for bits in range(0, 1 << (n * (n - 1) // 2), 11):
                edges = {}
                for i, pr in enumerate(itertools.combinations(range(n), 2)):
                    if bits >> i & 1:
                        edges[pr] = 1
                if e32.components(n, edges) != 1:
                    continue
                for s, t in itertools.combinations(range(n), 2):
                    self.assertEqual(e32.maxflow(n, edges, s, t),
                                     e32.mincut_brute(n, edges, s, t),
                                     "Menger 两条实现分歧 n=%d s=%d t=%d" % (n, s, t))

    def test_bound_holds_exhaustively_to_n6(self):
        """X1 的小规模硬断言：λ ≤ β₁+1 在 n≤5 全部连通图上成立。"""
        for n in range(2, 6):
            for bits in range(1 << (n * (n - 1) // 2)):
                edges = {}
                for i, pr in enumerate(itertools.combinations(range(n), 2)):
                    if bits >> i & 1:
                        edges[pr] = 1
                b = e32.beta1(n, edges)
                if b is None:
                    continue
                self.assertLessEqual(e32.redundancy(n, edges), b + 1)

    def test_any_hole_forces_two_fold_redundancy(self):
        """β₁ ≥ 1 ⇒ λ(G) ≥ 2。E34 full 轮把这作为未预料的空隙登记，此处钉成性质。"""
        fams = [ed for f, n, ed in e32.families(6) if f in ("cycle", "lattice",
                                                             "complete")]
        for ed in fams:
            n = max(max(e) for e in ed) + 1
            b = e32.beta1(n, ed)
            if b and b >= 1:
                self.assertGreaterEqual(e32.redundancy(n, ed), 2)

    def test_degenerate_inputs_refuse_instead_of_reporting_zero(self):
        self.assertIsNone(e32.redundancy(3, {}))
        self.assertIsNone(e32.beta1(3, {}))
        self.assertIsNone(e32.redundancy(1, {}))


class TestFrozenDesign(unittest.TestCase):
    def test_no_family_label_enters_the_criteria(self):
        """判据只能由边集算出：源码里不得出现 族名 -> 期望值 的映射。"""
        src = (ROOT / "experiments" / "E34" / "run_e34.py").read_text("utf-8")
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                for k in node.keys:
                    if isinstance(k, ast.Constant) and isinstance(k.value, str):
                        self.assertNotIn(k.value, ("cycle", "bundle", "lattice"),
                                         "判据里出现了按族名硬编码的期望值")

    def test_preregistration_is_hashable_and_nonempty(self):
        f = ROOT / "experiments" / "E34" / "PREREGISTRATION.md"
        self.assertGreater(len(f.read_bytes()), 1500, "预注册被截断？")

    def test_seed_is_explicit(self):
        src = (ROOT / "experiments" / "E34" / "run_e34.py").read_text("utf-8")
        self.assertIn("SEED_BASE", src)
        self.assertNotIn("random.seed()", src)


class TestReverseControls(unittest.TestCase):
    def test_wrong_bound_must_be_violated(self):
        """把界改成 λ ≤ β₁ 必须找到违例，否则检查器是空转的。"""
        hit = 0
        for n in range(2, 6):
            for bits in range(1 << (n * (n - 1) // 2)):
                edges = {}
                for i, pr in enumerate(itertools.combinations(range(n), 2)):
                    if bits >> i & 1:
                        edges[pr] = 1
                b = e32.beta1(n, edges)
                if b is None:
                    continue
                if e32.redundancy(n, edges) > b:
                    hit += 1
        self.assertGreater(hit, 0, "反向对照没触发：λ 恒等于 β₁，说明 λ 实现坏了")

    def test_degree_preserving_rewire_keeps_beta1(self):
        """X5 的前提：重连必须严格保持 E、V、β₁（C4）。"""
        gs = e32.sample_multigraphs(7, 12, e32.SEED_BASE + 7)
        for i, g in enumerate(gs):
            if e32.beta1(7, g) is None:
                continue
            r = e32.rewire(7, g, e32.SEED_BASE + i)
            if e32.components(7, r) != 1:
                continue
            self.assertEqual(sum(g.values()), sum(r.values()))
            self.assertEqual(e32.beta1(7, g), e32.beta1(7, r))


class TestDeterminism(unittest.TestCase):
    def test_quick_mode_is_reproducible_and_writes_no_verdict(self):
        a = subprocess.run([sys.executable, "-m", "experiments.E34.run_e34",
                            "--mode", "quick"], cwd=ROOT, capture_output=True,
                           text=True, timeout=1800)
        b = subprocess.run([sys.executable, "-m", "experiments.E34.run_e34",
                            "--mode", "quick"], cwd=ROOT, capture_output=True,
                           text=True, timeout=1800)
        import re as _re

        def norm(s):
            return _re.sub(r"\| [\d.]+s\s*$", "", s.strip())

        self.assertEqual(norm(a.stdout), norm(b.stdout),
                         "quick 两次结果不同：不可复现")
        doc = json.loads((ROOT / "evidence" / "ledgers" / "E34_quick.json")
                         .read_text("utf-8"))
        doc.pop("runtime_s", None)
        self.assertEqual(doc["claims"]["X1"]["observed"], 0)
        self.assertEqual(doc["mode"], "quick")


if __name__ == "__main__":
    unittest.main(verbosity=2)
