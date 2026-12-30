# E14b 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`9af441d7cce571631de3aec7fa3b02ac0b03ca0a0aa27970bcb1c71236c5c66b`
- 预注册 SHA-256（同批）：`ae1a25820ba3073837c26990db3e52b071ba7ee4ca5dc99f750efd8b05111e83`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E14b-local-rate` | lattice_open_d1_extent1 | - | 1 | **PASS** | - | `726b12962f24` |

## 裁决理由（逐格）

- `E14b-local-rate` → PASS / supported · 等级上限 E4_local_numeric
  - a driven node's tail is its own relaxation coefficient b_d = w*x*_{d-1} + lambda, not the coupled root: worst |rate-b|/b 0.0719 against a 10% bar, and every judged layer reads at least 1.15 x kappa (min 1.194), so E13f/E13g's 2% bar on kappa could not be passed by construction
  - the mechanism is structural, not numerical: the source is pinned, so each node settles after its parent has settled, and the local decay coefficient w*x*_{d-1} + lambda governs the tail while the homogeneous root kappa (which needs every node to carry the same delta) is never excited. b/kappa = 1.29 (C_lo) and 1.63 (C_hi) - the 2% bar was aimed at a mode this apparatus cannot produce. E14 also sho
  - H1=PASS H2=PASS H3=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E14b \
       --out-md reports/E14b_receipts.md \
       --out-json evidence/ledgers/E14b_receipt_index.json
```

