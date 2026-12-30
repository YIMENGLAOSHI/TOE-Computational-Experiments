# E13 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`de7707b4bdbdf45996eb7aef9a74184cd058e927138881a27773e36e32ad3a7b`
- 预注册 SHA-256（同批）：`4355d0cc4f0272941cf2473e072ccba953d1387739e6a9a326aa7f7709a59f55`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13-front-ceiling` | lattice_open_d2 | - | 1 | **FAIL** | - | `383a827a0c35` |

## 裁决理由（逐格）

- `E13-front-ceiling` → FAIL / rejected · 等级上限 E4_local_numeric
  - the ceiling is not 1 - lam/(w*S): worst |gap| = 9.907e-01 at ['C1-', 'C2+', 'C2-', 'C3-'], so the saturation value is not booked arithmetic and the analytic object for section 5 has to be sought elsewhere
  - C1_ceiling=FAIL S1_grid=FAIL S2_transfer=FAIL

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13 \
       --out-md reports/E13_receipts.md \
       --out-json evidence/ledgers/E13_receipt_index.json
```

