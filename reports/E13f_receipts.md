# E13f 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`419ea9b7f6383fc2c10e50cd504de70932d510f09fd3c31cd1b65fa41487d3d1`
- 预注册 SHA-256（同批）：`6b2615da3858b5cc83f63454fb99d20e2d6d36419ce052046bd55d327b4ebf6c`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E13f-ceiling-rate` | lattice_open_d2 | - | 1 | **FAIL** | - | `2fa80b27d414` |

## 裁决理由（逐格）

- `E13f-ceiling-rate` → FAIL / rejected · 等级上限 E4_local_numeric
  - the bucket-end shell maximum cannot carry a rate: on C1 its tail is a staircase (worst CV 0.50 against the frozen 0.15), so no reading here is evidence about the delayed root
  - a shell is 462 sub-nodes over 14 intra-site states on a 33x33 lattice, so the maximum of their tails changes argmax as it decays and the local log-slope jumps (0.024, 0.136, 0.462, 0.016, 0.003 over five buckets at d=3). The rate lives inside one bucket - a node crosses from below onset to 1% of x* within a single bucket - so it needs sub-step recording (E09's track_inputs pattern, default-off wit
  - C1_rate=QUARANTINED S1_blind_counts=QUARANTINED S2_second_rung=QUARANTINED

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E13f \
       --out-md reports/E13f_receipts.md \
       --out-json evidence/ledgers/E13f_receipt_index.json
```

