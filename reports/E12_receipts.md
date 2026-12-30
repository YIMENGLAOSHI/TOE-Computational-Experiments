# E12 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`ac5c54153ea01d6eb5a6e6162189d592094f71e5f3cd10e5e2d3219916bf0b90`
- 预注册 SHA-256（同批）：`e62a800f79002badc72aec78ffb4fb87bdf8644cc293add899be0b17652497e1`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E12-per-hop-delay` | lattice_open_d2 | - | 1 | **PASS** | - | `9e64d5c5a640` |

## 裁决理由（逐格）

- `E12-per-hop-delay` → PASS / supported · 等级上限 E4_local_numeric
  - the cone is exact (Delta(1) = 1+1/m bitwise), the per-hop delay climbs monotonically toward a plateau (worst drop 1.0 quanta, none above one), the plateau speed sits below every band speed, and the plateau is grid-independent after removing the 1/m booking delay (worst 1.0 quanta) - so v_pm as quoted is a window average, not a front speed [at the bar: S1, S3 - the claim is only as tight as one gri
  - C1=PASS S1=PASS S2=PASS S3=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E12 \
       --out-md reports/E12_receipts.md \
       --out-json evidence/ledgers/E12_receipt_index.json
```

