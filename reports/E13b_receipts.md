# E13b 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'INCONCLUSIVE': 1}`
- 契约 SHA-256（同批）：`483afd84805058889c7b58db1d2661b2b2445cb6cde4ee67bc22c871378faa78`
- 预注册 SHA-256（同批）：`7814eca88c0ad73173090a5fce489471b1de91c6856dc87a6245a0410453bec6`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13b-ceiling-admission` | lattice_open_d2 | - | 1 | **INCONCLUSIVE** | - | `ad262905a407` |

## 裁决理由（逐格）

- `E13b-ceiling-admission` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - the admission rule judged 8 shells (C1 sides {'+': 2, '-': 0}) and every judged shell matches the closed form, but the counts are not enough to claim anything: fewer than 3 admitted on C1 sides ['+', '-']
  - C1_ceiling=INCONCLUSIVE S1_zero=INCONCLUSIVE S2_grid=INCONCLUSIVE

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13b \
       --out-md reports/E13b_receipts.md \
       --out-json evidence/ledgers/E13b_receipt_index.json
```

