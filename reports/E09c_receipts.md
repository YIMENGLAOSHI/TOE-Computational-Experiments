# E09c 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'INCONCLUSIVE': 1}`
- 契约 SHA-256（同批）：`a11da83e298ac52ee9828f5525edbe6f923e0060f7e25e47f51b5a4b7afa1240`
- 预注册 SHA-256（同批）：`0f579fd93a1cdf659fcfed35e658eeb6e4e6128ff558ab0e413c956b4a629f03`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09c-power-audit` | lattice_open_d2 | T=25 | 1 | **INCONCLUSIVE** | - | `c0e29473c411` |

## 裁决理由（逐格）

- `E09c-power-audit` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - undecidable with this instrument: the gap g = 0.011514 +- 0.112461 is not resolved (half-width 9.8x its own size), so no fraction f exists - the test neither supports nor refutes L. To decide it at all needs delta_t <= 0.001034, i.e. a fit window >= 967 buckets (T ~ 2148 layers)
  - f=[None,None]

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09c \
       --out-md reports/E09c_receipts.md \
       --out-json evidence/ledgers/E09c_receipt_index.json
```

