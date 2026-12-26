# E03c 正式回执索引

- 来源目录：`/workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments/evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**4** · 裁决分布：`{'INCONCLUSIVE': 4}`
- 契约 SHA-256（同批）：`e9cfc42dfaa2e38be22e99096e9220ab97d86d2a9fc0124da7f1b6dd1fe4267c`
- 预注册 SHA-256（同批）：`19d64ecac9f9cdb4a73e466c88295fe13f0f71ba324c577bb48378d864978e8e`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03c-T24-fr0.2_r1` | local_sign_preserving:0.2@r1 | T=24 | 12 | **INCONCLUSIVE** | violation_rate=0.0, upstream_leak=0.0 | `f01e550f869f` |
| `E03c-T24-fr0.2_r3` | local_sign_preserving:0.2@r3 | T=24 | 12 | **INCONCLUSIVE** | violation_rate=0.0, upstream_leak=0.0 | `5ed624d7ad7e` |
| `E03c-T32-fr0.2_r1` | local_sign_preserving:0.2@r1 | T=32 | 12 | **INCONCLUSIVE** | violation_rate=0.0, upstream_leak=0.0 | `421eb79c6281` |
| `E03c-T32-fr0.2_r3` | local_sign_preserving:0.2@r3 | T=32 | 12 | **INCONCLUSIVE** | violation_rate=0.0, upstream_leak=0.0 | `8b744dc10201` |

## 裁决理由（逐格）

- `E03c-T24-fr0.2_r1` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - R=0.9565 sits in the band (0.5, 1.0) or rungs disagree - no side is chosen by rounding
  - R=1.0449 call=arrangement-independent
  - A=PASS B=PASS C=INCONCLUSIVE
- `E03c-T24-fr0.2_r3` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - R=0.9565 sits in the band (0.5, 1.0) or rungs disagree - no side is chosen by rounding
  - R=None call=None
  - A=PASS B=PASS C=INCONCLUSIVE
- `E03c-T32-fr0.2_r1` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - R=0.9565 sits in the band (0.5, 1.0) or rungs disagree - no side is chosen by rounding
  - R=0.868 call=band
  - A=PASS B=PASS C=INCONCLUSIVE
- `E03c-T32-fr0.2_r3` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - R=0.9565 sits in the band (0.5, 1.0) or rungs disagree - no side is chosen by rounding
  - R=None call=None
  - A=PASS B=PASS C=INCONCLUSIVE

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03c \
       --out-md reports/E03c_receipts.md \
       --out-json evidence/ledgers/E03c_receipt_index.json
```

