# E04 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**5** · 裁决分布：`{'PASS': 5}`
- 契约 SHA-256（同批）：`70f81d05e513bd37602d372478f58d3dc886546e8a2dc3f62fa0cc1332719c29`
- 预注册 SHA-256（同批）：`02b593a1645274182a4b6433d4d0f4ce1d1a92e3375a2de7896f9597b11b8e06`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E04-drop-E32` | drop_bars | - | 30 | **PASS** | - | `02debf7e6e24` |
| `E04-grid-E16` | clamped_grid | - | 1 | **PASS** | - | `d9f18b26bf38` |
| `E04-grid-E32` | clamped_grid | - | 1 | **PASS** | - | `fa36d541c500` |
| `E04-grid-E64` | clamped_grid | - | 1 | **PASS** | - | `8846e22d8edc` |
| `E04-rewire-E32` | rewire_bars | - | 30 | **PASS** | - | `becce3a71e73` |

## 裁决理由（逐格）

- `E04-drop-E32` → PASS / supported · 等级上限 E4_local_numeric
  - drop: n_peak 2 -> 1.0; fundamental shift -0.103657
  - the net converges to the continuum membrane spectrum from below (sin x < x, every mode, every rung) at the measured second order, keeps the square (m,n)/(n,m) degeneracy to machine precision, and cutting 10% of the bars lifts that degeneracy in 97% of seeds while softening the fundamental - so the detector responds to isotropy breaking itself
- `E04-grid-E16` → PASS / supported · 等级上限 E4_local_numeric
  - the net converges to the continuum membrane spectrum from below (sin x < x, every mode, every rung) at the measured second order, keeps the square (m,n)/(n,m) degeneracy to machine precision, and cutting 10% of the bars lifts that degeneracy in 97% of seeds while softening the fundamental - so the detector responds to isotropy breaking itself
- `E04-grid-E32` → PASS / supported · 等级上限 E4_local_numeric
  - the net converges to the continuum membrane spectrum from below (sin x < x, every mode, every rung) at the measured second order, keeps the square (m,n)/(n,m) degeneracy to machine precision, and cutting 10% of the bars lifts that degeneracy in 97% of seeds while softening the fundamental - so the detector responds to isotropy breaking itself
- `E04-grid-E64` → PASS / supported · 等级上限 E4_local_numeric
  - the net converges to the continuum membrane spectrum from below (sin x < x, every mode, every rung) at the measured second order, keeps the square (m,n)/(n,m) degeneracy to machine precision, and cutting 10% of the bars lifts that degeneracy in 97% of seeds while softening the fundamental - so the detector responds to isotropy breaking itself
- `E04-rewire-E32` → PASS / supported · 等级上限 E4_local_numeric
  - rewire: n_peak 2 -> 0.0; fundamental shift -0.999999
  - the net converges to the continuum membrane spectrum from below (sin x < x, every mode, every rung) at the measured second order, keeps the square (m,n)/(n,m) degeneracy to machine precision, and cutting 10% of the bars lifts that degeneracy in 97% of seeds while softening the fundamental - so the detector responds to isotropy breaking itself

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E04 \
       --out-md reports/E04_receipts.md \
       --out-json evidence/ledgers/E04_receipt_index.json
```

