# E05 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**5** · 裁决分布：`{'PASS': 5}`
- 契约 SHA-256（同批）：`8177add54618012dff2a42287cfd08981f1ebb0646a591865eba9144db194929`
- 预注册 SHA-256（同批）：`d8d63e4e49055870d71b91d421c90735ef5a436328f3bc33c2b04da1c232a72f`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E05-linear-m128` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `69e1b6fcd940` |
| `E05-linear-m16` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `f1f0b6553840` |
| `E05-linear-m256` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `2464dd9326ec` |
| `E05-linear-m32` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `f0b5efa1a597` |
| `E05-linear-m64` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `bb46a6779c50` |

## 裁决理由（逐格）

- `E05-linear-m128` → PASS / supported · 等级上限 E4_local_numeric
  - the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing
  - L1=True L2=True L3=True T1=True m=128
- `E05-linear-m16` → PASS / supported · 等级上限 E4_local_numeric
  - the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing
  - L1=True L2=True L3=True T1=True m=16
- `E05-linear-m256` → PASS / supported · 等级上限 E4_local_numeric
  - the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing
  - L1=True L2=True L3=True T1=True m=256
- `E05-linear-m32` → PASS / supported · 等级上限 E4_local_numeric
  - the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing
  - L1=True L2=True L3=True T1=True m=32
- `E05-linear-m64` → PASS / supported · 等级上限 E4_local_numeric
  - the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing
  - L1=True L2=True L3=True T1=True m=64

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E05 \
       --out-md reports/E05_receipts.md \
       --out-json evidence/ledgers/E05_receipt_index.json
```

