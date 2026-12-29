# E09f 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'PASS': 1}`
- 契约 SHA-256（同批）：`4f21fc9ee605e5ad35dacb45d23cdda7dd8d01676b106d6b858056e8cbf257aa`
- 预注册 SHA-256（同批）：`232786a6198e94b8023ce9148148895f742874bb760d43f6afd7cf657f835dc2`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09f-m512-calibration` | lattice_open_d2 | T=25 | 1 | **PASS** | - | `9cd583567abb` |

## 裁决理由（逐格）

- `E09f-m512-calibration` → PASS / supported · 等级上限 E4_local_numeric
  - delta_f shrank 1.184103 -> 0.486002, inside the predicted [0.35,0.7], and centres moved by 0.000381 <= g/8 = 0.001439: refinement buys error bars without moving the measured quantities, which is what E09e's price tag rests on. L itself is NOT judged here: delta_f > 0.25 means the power bar is unmet at m=512
  - guards: consistency=True drift=True calibration=True
  - delta_f: 1.184103 (m=256) -> 0.486002 (m=512), linear guess 0.592

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09f \
       --out-md reports/E09f_receipts.md \
       --out-json evidence/ledgers/E09f_receipt_index.json
```

