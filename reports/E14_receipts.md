# E14 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`d0ece18b71f110c4263a4ca852f26c7a404824872cf0c50ed0a5f2084824646a`
- 预注册 SHA-256（同批）：`6496519e611287efe5afb7e5cb96c7c1cbb607d877cca44aad86794a2dd6a7a0`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E14-chain-gradient-control` | lattice_open_d1_extent1 | - | 1 | **FAIL** | - | `5697a9571c9a` |

## 裁决理由（逐格）

- `E14-chain-gradient-control` → FAIL / rejected · 等级上限 E4_local_numeric
  - an instrument control failed (the_deep_end_sits_on_the_asymptote) - readings void
  - the frozen window prediction is refuted, and by its own numbers the refutation is not about the window: C_hi reads 6.383 at layer 12 against a local coefficient w*S = 6.345 (0.6% off) and a coupled root 3.901 (64% off), and C_lo's deep layers read 0.835-0.838 against 0.901 (7% off) and 0.700 (19% off). A driven node's tail is its LOCAL relaxation coefficient b_d = w*x*_{d-1} + lam, not the homogen
  - P1=FAIL P2=FAIL P3=FAIL

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E14 \
       --out-md reports/E14_receipts.md \
       --out-json evidence/ledgers/E14_receipt_index.json
```

