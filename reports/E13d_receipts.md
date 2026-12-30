# E13d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`eb2fe1b676ae864a04d390f43c40e6169fa89f25a7127310d25a89bfe78eeb8c`
- 预注册 SHA-256（同批）：`a61232adf2addbd4d4e4fca9ef8dc06b4a5c058db12711b126d5034bcbb9422b`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13d-ceiling-domain` | lattice_open_d2 | - | 1 | **FAIL** | - | `4461f597bbe8` |

## 裁决理由（逐格）

- `E13d-ceiling-domain` → FAIL / rejected · 等级上限 E4_local_numeric
  - the ceiling does not hold on the domain as frozen: worst |gap| = 9.914e-01 at ['C4-'] - C4- d=11 reads 4.662e-07 (9.9e-01 off)
  - that shell reads far below x*, which is a hole in the admission rule and not a ceiling that moved: a shell whose entire value is smaller than the settle bar cannot move by more than the bar, so stationarity holds vacuously and the front's unarrived tip is admitted. The FAIL stands as recorded; defining the domain by the front's arrival is left to a new protocol, not to a post-run edit of this one
  - C1_domain_ceiling=FAIL S1_zero=PASS S2_grid=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13d \
       --out-md reports/E13d_receipts.md \
       --out-json evidence/ledgers/E13d_receipt_index.json
```

