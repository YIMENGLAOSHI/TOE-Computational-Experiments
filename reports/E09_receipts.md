# E09 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**8** · 裁决分布：`{'FAIL': 8}`
- 契约 SHA-256（同批）：`b00bdf009fdf569f16a01111336ea12af8fc7c74f5d2231447a2ae8e4a5d9b4c`
- 预注册 SHA-256（同批）：`66eacf990010feb9190f945fbe8b4676dda8e4c3bc6f2e100fa86d4c4afd5c37`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09-node-line-d10` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `a97ecbfab4b9` |
| `E09-node-line-d3` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `5611607a817e` |
| `E09-node-line-d4` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `8902d3c1e3f9` |
| `E09-node-line-d5` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `f9080caf1773` |
| `E09-node-line-d6` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `efc6aa6ed48f` |
| `E09-node-line-d7` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `f18a47138b60` |
| `E09-node-line-d8` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `e43eb4af46b8` |
| `E09-node-line-d9` | lattice_open_d2 | T=25, rho=0.35 | 1 | **FAIL** | - | `3443f424ba3e` |

## 裁决理由（逐格）

- `E09-node-line-d10` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d3` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d4` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d5` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d6` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d7` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d8` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0
- `E09-node-line-d9` → FAIL / rejected · 等级上限 E4_local_numeric
  - per-node logistic delay fails: worst 0.941406 vs bar 0.164609 over 16 nodes - the activation deviation comes from network saturation feedback (upstream clipping), not from an isolated node delay, so E05's 1.4% needs a different account entirely
  - S2a_max=0.941406 S2b_rel=0.175144 rows=16 onset_med=0.0

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09 \
       --out-md reports/E09_receipts.md \
       --out-json evidence/ledgers/E09_receipt_index.json
```

