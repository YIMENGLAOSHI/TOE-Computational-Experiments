# E08 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**3** · 裁决分布：`{'PASS': 3}`
- 契约 SHA-256（同批）：`60121e4907dfea5e09519d996bca18dfd2df68397f68619f36da058a5c72bccf`
- 预注册 SHA-256（同批）：`f50bf57e20a046cee00611ebb3a2fba97ca880166de99074108c8f7bb6b1f24f`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E08-T25-ax0-m256` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `4bbf5a38f543` |
| `E08-T25-ax0-m512` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `dca1a917aaa3` |
| `E08-cal-T25-rho1` | lattice_open_d2 | T=25, rho=1.0 | 1 | **PASS** | - | `0aa8b82b41b7` |

## 裁决理由（逐格）

- `E08-T25-ax0-m256` → PASS / supported · 等级上限 E4_local_numeric
  - an independent sub-bucket instrument reproduces the staircase estimate (arrival-time sup_R = 1.211544 vs 1.220126, diff 0.008582 <= 0.1) and is itself stable across (256,512) (residual 0.000162 <= 0.05), so E03f's stability is not staircase lock-in; 'sup_R reflects anisotropic reachability' is now supported by two numerically independent estimators
  - G2_residual=0.000162
- `E08-T25-ax0-m512` → PASS / supported · 等级上限 E4_local_numeric
  - an independent sub-bucket instrument reproduces the staircase estimate (arrival-time sup_R = 1.211544 vs 1.220126, diff 0.008582 <= 0.1) and is itself stable across (256,512) (residual 0.000162 <= 0.05), so E03f's stability is not staircase lock-in; 'sup_R reflects anisotropic reachability' is now supported by two numerically independent estimators
  - G2_residual=0.000162
- `E08-cal-T25-rho1` → PASS / supported · 等级上限 E4_local_numeric
  - an independent sub-bucket instrument reproduces the staircase estimate (arrival-time sup_R = 1.211544 vs 1.220126, diff 0.008582 <= 0.1) and is itself stable across (256,512) (residual 0.000162 <= 0.05), so E03f's stability is not staircase lock-in; 'sup_R reflects anisotropic reachability' is now supported by two numerically independent estimators
  - G2_residual=0.000162

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E08 \
       --out-md reports/E08_receipts.md \
       --out-json evidence/ledgers/E08_receipt_index.json
```

