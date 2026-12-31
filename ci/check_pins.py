#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ci/check_pins.py — 上游引用必须是不可变 commit SHA（T1 的守门人）。

拦什么：
  P1  pin 不是 40 位十六进制 commit SHA（`main@2026-12-25`、分支名、日期一律不合格）
  P2  声明的上游文件缺 blob 哈希，或哈希不是 40 位十六进制
  P3  `adapters.PINNED` 与各适配器模块常量不一致（两处手写必然漂移）
  P4  provenance() 未把 commit 身份带进回执——那样实验记录仍然无法追溯

不做什么：不在 CI 里访问网络去校验 SHA 是否真存在（那会让门禁依赖上游可达）。
存在性由 tests 里的固定黄金值断言，改动必须显式更新并说明理由。
"""
from __future__ import annotations

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from toe_cx import adapters                                    # noqa: E402
from toe_cx.adapters import cavewire, cdsi, garden_simulator, hoptether  # noqa: E402

HEX40 = re.compile(r"^[0-9a-f]{40}$")
BAD_TOKENS = ("main@", "master@", "latest", "HEAD")
MODULES = {"CDSI": cdsi, "hoptether": hoptether, "cavewire": cavewire,
           "garden-simulator": garden_simulator}


def check():
    problems = []

    for name, mod in MODULES.items():
        pin = getattr(mod, "UPSTREAM_PIN", None)
        commit = getattr(mod, "UPSTREAM_COMMIT", None)
        if not commit or not HEX40.match(commit):
            problems.append("P1 %s: UPSTREAM_COMMIT 不是 40 位十六进制 SHA：%r" % (name, commit))
        if pin != commit:
            problems.append("P1 %s: UPSTREAM_PIN 与 UPSTREAM_COMMIT 不一致（%r vs %r）"
                            % (name, pin, commit))
        for tok in BAD_TOKENS:
            if isinstance(pin, str) and tok in pin:
                problems.append("P1 %s: pin 含可变引用 %r" % (name, tok))
        blobs = getattr(mod, "UPSTREAM_FILE_BLOBS", None)
        if not blobs:
            problems.append("P2 %s: 无 UPSTREAM_FILE_BLOBS，文件级来源不可核对" % name)
        else:
            for f, h in blobs.items():
                if not HEX40.match(str(h)):
                    problems.append("P2 %s: %s 的 blob 哈希不合法：%r" % (name, f, h))

    for name, entry in adapters.PINNED.items():
        mod = MODULES.get(name)
        if mod is None:
            problems.append("P3 %s: PINNED 有条目但没有对应适配器模块" % name)
            continue
        if entry.get("commit") != mod.UPSTREAM_COMMIT:
            problems.append("P3 %s: PINNED.commit 与模块常量漂移（%r vs %r）"
                            % (name, entry.get("commit"), mod.UPSTREAM_COMMIT))
        if entry.get("repo") != mod.UPSTREAM_REPO:
            problems.append("P3 %s: PINNED.repo 与模块常量漂移" % name)
        if entry.get("files") != dict(getattr(mod, "UPSTREAM_FILE_BLOBS", {})):
            problems.append("P3 %s: PINNED.files 与模块常量漂移" % name)

    for fn in ("cdsi_provenance", "hoptether_provenance", "cavewire_provenance"):
        f = getattr(adapters, fn, None)
        if f is None:
            continue
        prov = f()
        if not HEX40.match(str(prov.get("commit_sha", ""))):
            problems.append("P4 %s: provenance() 未携带合法 commit_sha" % fn)
        if not prov.get("file_blob_sha1"):
            problems.append("P4 %s: provenance() 未携带文件 blob 哈希" % fn)

    gp = getattr(adapters, "garden_simulator_provenance", None)
    if gp is not None:
        prov = gp()
        if not HEX40.match(str(prov.get("commit_sha", ""))):
            problems.append("P4 garden_simulator_provenance: 未携带合法 commit_sha")
    return problems


if __name__ == "__main__":
    bad = check()
    if bad:
        print("PIN 检查未通过：%d 项" % len(bad))
        for b in bad:
            print("  -", b)
        raise SystemExit(1)
    print("PIN 检查通过：%d 个上游引用全部为不可变 commit SHA，且 PINNED 与适配器常量无漂移"
          % len(MODULES))
