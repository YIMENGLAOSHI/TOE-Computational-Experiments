# 回执生成溯源（PROVENANCE）

记录时间：2026-12-26T15:44:47+08:00
当时 HEAD（本文档随之提交，最终 hash 见 git log）：`298957e` 起，含本文件的提交为其后代。

回执文件名前缀 = 该批契约的稳定哈希前 8 位（`Contract.sha256(stable=True)`，
刻意排除 `identity.ran_at_utc` / `frozen_at_utc` 两个墙钟字段，否则每次重发都会换身份）。

| 实验 | 回执数 | 裁决分布 | 契约前缀 | 预注册哈希(16) | index problems |
|---|---|---|---|---|---|
| E01 | 40 | `{'FAIL': 40}` | `4587f302` | `561f449f1d077c4e` | 0 |
| E02 | 20 | `{'PASS': 20}` | `2bb508ba` | `aa7470fcd6f75628` | 0 |
| E03 | 44 | `{'FAIL': 44}` | `7f9fba2c` | `4b0bba7d82b254e0` | 0 |

## 这些回执是在哪一版判定代码下产生的

- **E01 / E02 / E03 的裁决逻辑**取自同一工作树；此后新增的提交只涉及测试断言、
  `.gitignore` 与 `--mode rewrite` 的缺缓存报错，**没有改动任何判据、阈值或图族构造**。
- 因此这批回执不需要因墙钟/文件树抖动重发：重发只会制造新的 superseded 噪声，
  不会改变任何 verdict。若将来改动判定逻辑，`--mode rewrite` 会自动把旧代移入
  `evidence/receipts/superseded/`（append-only，同实验范围内，不牵连兄弟实验）。
- `ci/check_no_drift.py` 在 CI 里复算 E01 两格并与缓存逐位比对，正是为了把'共享模型
  层被改动'与'只是重新盖章'区分开——本次运行结果：无漂移（v_eff 逐位相同）。

## 复核命令

```bash
python ci/verify_receipts.py --dir evidence/receipts      # 104 份全部通过
python -m toe_cx.gatekeeper --dir evidence/receipts       # 五维闸门 GREEN
python ci/make_receipt_index.py --experiment E03 --out-md /tmp/x.md  # 索引 0 problems
```
