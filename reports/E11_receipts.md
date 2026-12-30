# E11 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`dcc64ea16e5cc4c70a170671854197977e1b1e0fb2325a856d55271348e8865d`
- 预注册 SHA-256（同批）：`661834faac6e94d22205f5b10b8329fa52536d01ae02ff8d45addc333e956935`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E11-two-instrument-speed` | lattice_open_d2 | - | 1 | **FAIL** | - | `ac59aa8b6f47` |

## 裁决理由（逐格）

- `E11-two-instrument-speed` → FAIL / rejected · 等级上限 E4_local_numeric
  - the two instruments are not commensurable on this window: the worst relative gap is 3.23e-03 against its own quantization bar (2.86e-03 on the minus side at m=512) - the inversion cannot resolve the fitted speed on this window, so no comparison of the two instruments' drifts is licensed
  - S1=FAIL S2=FAIL S3=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E11 \
       --out-md reports/E11_receipts.md \
       --out-json evidence/ledgers/E11_receipt_index.json
```

