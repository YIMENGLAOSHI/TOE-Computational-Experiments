# E10b 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`ba30867d47d837b69eb4a65d51bf7425a9afecef920726665c43d64c858fc886`
- 预注册 SHA-256（同批）：`87fb7ca054090e6ffd3db8286aeb5796db09edef9ab65d8cd8bd3b9e2e49c3b3`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E10b-rung-dwell` | lattice_open_d2 | - | 1 | **FAIL** | - | `2497ca6eb683` |

## 裁决理由（逐格）

- `E10b-rung-dwell` → FAIL / rejected · 等级上限 E4_local_numeric
  - the dwell is not rounding of these arrivals (failed: S1,S2,S3); it comes from the ladder's own front fit, and E03f's stability may not be read as quantisation dwell
  - floor FAIL round FAIL max_dev 0.038956

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E10b \
       --out-md reports/E10b_receipts.md \
       --out-json evidence/ledgers/E10b_receipt_index.json
```

