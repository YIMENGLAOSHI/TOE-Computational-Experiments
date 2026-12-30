# E13c 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`657673172338a2932bfbd038e8eff32e7c96c68cd6412f5e79775ba88ccb9029`
- 预注册 SHA-256（同批）：`c3f3b85ba4bbe19a7246c76066311659e265063c37dfd8548b04d396717e0555`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13c-ceiling-admission` | lattice_open_d2 | - | 1 | **FAIL** | - | `5a385213ed8b` |

## 裁决理由（逐格）

- `E13c-ceiling-admission` → FAIL / rejected · 等级上限 E4_local_numeric
  - the ceiling does not hold on admitted shells: worst |gap| = 4.327e-05 at ['C2+']
  - C1_ceiling=FAIL S1_zero=PASS S2_grid=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13c \
       --out-md reports/E13c_receipts.md \
       --out-json evidence/ledgers/E13c_receipt_index.json
```

