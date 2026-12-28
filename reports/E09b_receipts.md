# E09b 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**2** · 裁决分布：`{'INCONCLUSIVE': 2}`
- 契约 SHA-256（同批）：`f5174b246ec46e2ecd265bc774c1f4e6d1c8db93435c352284390c2427891a1d`
- 预注册 SHA-256（同批）：`4958b7a1a32bf6290bfe71093a8fb13244bcc9247d745b07201fa95cabd7b6b2`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09b-band-sign-1` | lattice_open_d2 | T=25, rho=0.35 | 1 | **INCONCLUSIVE** | - | `3d9eb0d76a36` |
| `E09b-band-sign1` | lattice_open_d2 | T=25, rho=0.35 | 1 | **INCONCLUSIVE** | - | `3c808a60a44b` |

## 裁决理由（逐格）

- `E09b-band-sign-1` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - B2 passed only because the bar (0.04) is wider than the effect being explained (0.017755): the test cannot separate L from a null that reproduces the de-saturated front, and L tracks it to 7.4e-05 - so the whole saturation shift is unaccounted for. Under-powered as posed (PREREG 8), not evidence either way
  - B1=True B2=True B3a=True B3b=True B4=True f=-0.0064
- `E09b-band-sign1` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - B2 passed only because the bar (0.04) is wider than the effect being explained (0.017755): the test cannot separate L from a null that reproduces the de-saturated front, and L tracks it to 7.4e-05 - so the whole saturation shift is unaccounted for. Under-powered as posed (PREREG 8), not evidence either way
  - B1=True B2=True B3a=True B3b=True B4=True f=-0.0064

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09b \
       --out-md reports/E09b_receipts.md \
       --out-json evidence/ledgers/E09b_receipt_index.json
```

