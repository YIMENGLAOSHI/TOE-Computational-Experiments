# E13g 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`107ae989425dc37af983ad3bea519f53710893eb06f96a64e879ad7ed64de759`
- 预注册 SHA-256（同批）：`0676cb3f7c1e6550a5481b48e517f37984a347ed423edb3b12de34f5176398ac`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13g-node-tail-rate` | lattice_open_d2 | - | 1 | **FAIL** | - | `90d0e8e0a5ef` |

## 裁决理由（逐格）

- `E13g-node-tail-rate` → FAIL / rejected · 等级上限 E4_local_numeric
  - a node's tail is not the delayed root: 61 of 64 judged nodes miss the 2% bar, and 54 of 64 fail the single-rate test at 5%; worst single-rate gap 32.39x. C1/L4-3 reads 0.954 vs root 3.927 and delay-free 6.295 (75.7% off); C1/L4-2 reads 0.922 vs root 3.927 and delay-free 6.295 (76.5% off); C1/L4+2 reads 4.982 vs root 3.927 and delay-free 6.295 (26.9% off)
  - the local rate slides as the distance shrinks, band by band: C1/L4-3: [1.0852, 0.8514, 1.4708]; C1/L4-2: [1.1645, 0.7636, 0.9766]; C1/L4+2: [5.7387, 4.3793, 2.5743]; C1/L4+3: [4.5916, 3.4862, 2.3605]. It does not decrease monotonically everywhere, see the band table. The cause is the architecture in PREREG 0.5: a node's input sum is its parents one layer back, so the slowest parent sets the tail a
  - C1_root=FAIL S1_single_rate=FAIL S2_blind_counts=PASS

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13g \
       --out-md reports/E13g_receipts.md \
       --out-json evidence/ledgers/E13g_receipt_index.json
```

