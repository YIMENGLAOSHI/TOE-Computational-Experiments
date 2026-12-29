# E09d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'INCONCLUSIVE': 1}`
- 契约 SHA-256（同批）：`8b96a50e7712901d8b17ef9eec9d4532477723f2f4eb932449d470af6c4b968a`
- 预注册 SHA-256（同批）：`b646ab1fdbe90ec18d9de06cd753d87c040af115b0252ae1dda2032f2aaf7875`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09d-resolution-comparison` | lattice_open_d2 | T=25 | 1 | **INCONCLUSIVE** | - | `b393feaa6765` |

## 裁决理由（逐格）

- `E09d-resolution-comparison` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - at delta_t=0.00390625 the gap itself IS resolved (g=0.011514 +/- 0.005336), but dividing by that small g inflates the fraction: delta_f=1.184103 > 0.25, so f in [-1.739266,0.628939] is compatible with both 'L explains all' and 'L explains nothing'. Decidable only at delta_t <= 0.001034472 (m >= 967)
  - substep f=[-1.739266,0.628939] delta_f=1.184103
  - extremal (E09c) f=[None,None] delta_f=None

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09d \
       --out-md reports/E09d_receipts.md \
       --out-json evidence/ledgers/E09d_receipt_index.json
```

