# E05 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**5** · 裁决分布：`{'PASS': 5}`
- 契约 SHA-256（同批）：`8558bb1c4a8dd63cdd821f16535bd03547c5b5f5c8d541c36d42c5bc4f8a3ca3`
- 预注册 SHA-256（同批）：`d8d63e4e49055870d71b91d421c90735ef5a436328f3bc33c2b04da1c232a72f`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E05-linear-m128` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `de3502e3a8e6` |
| `E05-linear-m16` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `3e500536edfb` |
| `E05-linear-m256` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `1baa74db2b51` |
| `E05-linear-m32` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `52a4f1e457ce` |
| `E05-linear-m64` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `0da498ca330f` |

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

