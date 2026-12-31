#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""tests/test_pin_immutability.py — T1 的回归锁。

黄金值（真实上游 commit 与文件 blob）由 GitHub API 解析得到，记录于此：
若有人把 pin 改回分支/日期，或改了 SHA 却没说明理由，本测试直接失败。
"""
from __future__ import annotations

import copy
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from toe_cx import adapters  # noqa: E402

# 2026-12-30 经 GitHub API 按 main 分支在该日的最后提交解析所得
GOLDEN = {
    "CDSI": "ddfb9e3d6be7c9b3122c2273c686948c7cdc72af",
    "hoptether": "5868a67528f09efeff30448448ddef5e200becc3",
    "cavewire": "a2af21ec3a9fc1f506c451f22c0455d9f92ed4d9",
    "garden-simulator": "ecb3d8617f7636a27e2d5de3fcf9d78f5e433fd3",
}
BADCASES = ["main@2026-12-25", "main", "master", "latest", "HEAD", "2026-12-25"]


class TestPinImmutability(unittest.TestCase):
    def test_all_pins_are_40_hex(self):
        for name, entry in adapters.PINNED.items():
            c = entry["commit"]
            self.assertEqual(len(c), 40, "%s pin 长度不是 40：%r" % (name, c))
            self.assertEqual(c, c.lower())
            int(c, 16)  # 必须是十六进制

    def test_no_mutable_references(self):
        for name, entry in adapters.PINNED.items():
            for bad in ("main@", "master@", "latest", "HEAD"):
                self.assertNotIn(bad, entry["commit"])

    def test_pinned_matches_module_constants(self):
        mods = {"CDSI": adapters.cdsi, "hoptether": adapters.hoptether,
                "cavewire": adapters.cavewire, "garden-simulator": adapters.garden_simulator}
        for name, mod in mods.items():
            self.assertEqual(adapters.PINNED[name]["commit"], mod.UPSTREAM_COMMIT,
                             "%s: PINNED 与适配器常量漂移" % name)
            self.assertEqual(adapters.PINNED[name]["repo"], mod.UPSTREAM_REPO)

    def test_every_declared_file_has_blob(self):
        for name, entry in adapters.PINNED.items():
            self.assertTrue(entry["files"], "%s 无文件级哈希" % name)
            for f, h in entry["files"].items():
                self.assertEqual(len(h), 40, "%s/%s blob 长度异常" % (name, f))

    def test_provenance_carries_commit(self):
        for fn in ("cdsi_provenance", "hoptether_provenance", "cavewire_provenance"):
            prov = getattr(adapters, fn)()
            self.assertEqual(len(prov.get("commit_sha", "")), 40,
                             "%s 回执缺 commit_sha" % fn)
            self.assertTrue(prov.get("file_blob_sha1"), "%s 回执缺文件 blob" % fn)
            self.assertEqual(prov.get("pin_kind"), "immutable_commit")

    def test_badcase_pins_rejected_by_checker(self):
        import ci.check_pins as cp
        # 必须深拷贝：PINNED 的值是嵌套 dict，浅拷贝会让下面的赋值直接改掉原对象，
        # finally 里的还原就成了空操作（本测试曾因此污染后续用例）。
        orig = copy.deepcopy(adapters.PINNED)
        try:
            for bad in BADCASES:
                adapters.PINNED["CDSI"]["commit"] = bad
                self.assertTrue(cp.check(), "可变引用未被拦下：%r" % bad)
        finally:
            adapters.PINNED.clear()
            adapters.PINNED.update(copy.deepcopy(orig))

    def test_golden_commit_prefixes(self):
        for name, full in GOLDEN.items():
            self.assertEqual(adapters.PINNED[name]["commit"], full,
                             "%s pin 由 %s 变为 %s ——若确为有意更新，"
                             "请同步本黄金值并在 PR 说明理由与新 commit 日期"
                             % (name, full, adapters.PINNED[name]["commit"]))


if __name__ == "__main__":
    unittest.main()
