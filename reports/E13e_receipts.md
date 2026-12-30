# E13e 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`896590a189892e7ecd4869f78f58213f621bb2370ad0689709af20a6ee519c1c`
- 预注册 SHA-256（同批）：`0ccecb8255e78a3abd8c1ea7599e5ad4aa97cf734a7cba8ebdcb669a2d8a03ee`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13e-ceiling-arrived` | lattice_open_d2 | - | 1 | **PASS** | - | `993d787f839d` |

## 裁决理由（逐格）

- `E13e-ceiling-arrived` → PASS / supported · 等级上限 E4_local_numeric
  - on shells the front has arrived at (arrival bucket <= T-4 by the repo's own epsilon_onset=1e-06) and d >= 2, the ceiling equals 1 - lam/(w*S) on 53 judged shells across nine cells, including two never run (rho=0.05, rho=0.90), worst |gap| = 2.01e-07; the same holds at every K in [2, 3, 4, 5, 6], so the answer is a property of the ceiling and not of the margin; the rho=0 minus side is still exactly
  - the two restrictions that make it conditional - d >= 2 and arrived - exclude exactly the shells that failed E13c and E13d, which is the price of the conditional claim and is disclosed in PREREG 0 rather than argued away
  - C1_arrived_ceiling=PASS S1_zero=PASS S2_grid=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13e \
       --out-md reports/E13e_receipts.md \
       --out-json evidence/ledgers/E13e_receipt_index.json
```

