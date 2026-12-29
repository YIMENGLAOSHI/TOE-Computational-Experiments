# E09g 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**3** · 裁决分布：`{'PASS': 3}`
- 契约 SHA-256（同批）：`b9ad0bfbf320b42cfa285e246b06dc15606e43f4ad0c7d716a9005d831ab32cb`
- 预注册 SHA-256（同批）：`b258a50b713f97faf16a3cb9509cabdd6ac7c61daf90520f6850bb3edfaa4e8b`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09g-theta-0p25` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `f6047f03d9c7` |
| `E09g-theta-0p5` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `429a18943e2c` |
| `E09g-theta-0p75` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `9969dc0b0863` |

## 裁决理由（逐格）

- `E09g-theta-0p25` → PASS / supported · 等级上限 E4_local_numeric
  - across theta=[0.25, 0.5, 0.75] the gap keeps its sign and stays within 1.4551x (bar 2.0x): A is stable under this threshold family, so the L discussion may keep speaking of A at theta=0.5 - now with cross-theta evidence rather than by default
  - g={0.25: 0.009248, 0.5: 0.011514, 0.75: 0.013457} ratio=1.4551 signs_agree=True G1=True G3=True
- `E09g-theta-0p5` → PASS / supported · 等级上限 E4_local_numeric
  - across theta=[0.25, 0.5, 0.75] the gap keeps its sign and stays within 1.4551x (bar 2.0x): A is stable under this threshold family, so the L discussion may keep speaking of A at theta=0.5 - now with cross-theta evidence rather than by default
  - g={0.25: 0.009248, 0.5: 0.011514, 0.75: 0.013457} ratio=1.4551 signs_agree=True G1=True G3=True
- `E09g-theta-0p75` → PASS / supported · 等级上限 E4_local_numeric
  - across theta=[0.25, 0.5, 0.75] the gap keeps its sign and stays within 1.4551x (bar 2.0x): A is stable under this threshold family, so the L discussion may keep speaking of A at theta=0.5 - now with cross-theta evidence rather than by default
  - g={0.25: 0.009248, 0.5: 0.011514, 0.75: 0.013457} ratio=1.4551 signs_agree=True G1=True G3=True

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09g \
       --out-md reports/E09g_receipts.md \
       --out-json evidence/ledgers/E09g_receipt_index.json
```

