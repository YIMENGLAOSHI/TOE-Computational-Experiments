# E10a 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`f57dc6488fe7fa14a30c73bda9176210f37bb59ba802444ecd53ad240e4ea77d`
- 预注册 SHA-256（同批）：`94c6ed26279e22fbba0cbfd249541f0228de25b9ca5dbe848c735cb49e57610a`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E10a-supr-reconciliation` | lattice_open_d2 | - | 1 | **PASS** | - | `d776b2b0a75d` |

## 裁决理由（逐格）

- `E10a-supr-reconciliation` → PASS / supported · 等级上限 E4_local_numeric
  - same quantity at two resolutions: 1.190183 < 1.220126 bracket the continuous reading, whose own m-residual is 0.0040 of the ladder's wander across rungs, and the ladder is exactly reproducible within a rung pair - so sup_R must be quoted with (estimator, band, m), never as a bare 4-decimal value. time quantisation has no purchase here at all: the arrivals already sit on the integrator grid, so the
  - S1=True S2=True S3=True

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E10a \
       --out-md reports/E10a_receipts.md \
       --out-json evidence/ledgers/E10a_receipt_index.json
```

