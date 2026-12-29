# E10c 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`7debe283953705beacf21d8a9561567651a6c5d15e2c9d50c36f3b31774a14cb`
- 预注册 SHA-256（同批）：`e1b2940ee4a155c4ae3a2c6ba7f014ddef666c3c215a519d3ee190864d137837`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E10c-staircase-reconstruction` | lattice_open_d2 | - | 1 | **PASS** | - | `b7f24a6191cf` |

## 裁决理由（逐格）

- `E10c-staircase-reconstruction` → PASS / supported · 等级上限 E4_local_numeric
  - the ladder's reading is reproduced by the deterministic staircase OLS: rho=1.220126/1.220126 vs committed 1.220126/1.220126, dwell 0.0e+00, max deviation 0.0 (bar 0.029943) - so the wander is the staircase against the fixed 25-point grid
  - S1=True S2=True S3=True dev={256: 0.0, 512: 0.0}

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E10c \
       --out-md reports/E10c_receipts.md \
       --out-json evidence/ledgers/E10c_receipt_index.json
```

