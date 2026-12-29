# E10e 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`c0ab5c9a0c424903712ea1d4aeaf63482fff053507576afdec66107e54ab79a1`
- 预注册 SHA-256（同批）：`2784079a243c43d1db495f6d310731291e83028bce66b98420d58dad14af67bc`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E10e-speed-cancellation` | lattice_open_d2 | - | 1 | **FAIL** | - | `d7ed1e469aa4` |

## 裁决理由（逐格）

- `E10e-speed-cancellation` → FAIL / rejected · 等级上限 E4_local_numeric
  - not cancellation: the two relative changes differ by 1.62e-04 (20% of the larger), so something else keeps the ratio still
  - S1=PASS S2=FAIL S3=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E10e \
       --out-md reports/E10e_receipts.md \
       --out-json evidence/ledgers/E10e_receipt_index.json
```

