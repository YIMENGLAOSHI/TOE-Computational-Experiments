# E03f 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**3** · 裁决分布：`{'PASS': 3}`
- 契约 SHA-256（同批）：`5fa44ecb949bd23c0752604f2a9fcc0c6c19365e84f05757290092e4260c659d`
- 预注册 SHA-256（同批）：`a449296767037933754e48ced238b3bbcd46b3118560e74fd590c63d32c32173`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03f-T12-ax0-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **PASS** | - | `ecb924397eb5` |
| `E03f-T25-ax0-rho0.35` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `e2e9edaf8b98` |
| `E03f-T25-ax1-rho0.35` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | - | `43aacf7837bb` |

## 裁决理由（逐格）

- `E03f-T12-ax0-rho1.0` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R(512) = [1.220126, 1.220126] holds at or above 1.1 with residual <= 0.05 and exact mirroring: E03e's H_same survives refinement and may be read as stable at the graded pair. Not stronger than that: m_sensitivity shows raw fields still refining between 256 and 512 while the two fitted slopes repeat, so what is demonstrated is estimator-stability at the pair, not a proof of a limit
  - F1=[0.0, 0.0] F4=0.0 bands=['C_same', 'C_same']
- `E03f-T25-ax0-rho0.35` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R(512) = [1.220126, 1.220126] holds at or above 1.1 with residual <= 0.05 and exact mirroring: E03e's H_same survives refinement and may be read as stable at the graded pair. Not stronger than that: m_sensitivity shows raw fields still refining between 256 and 512 while the two fitted slopes repeat, so what is demonstrated is estimator-stability at the pair, not a proof of a limit
  - F1=[0.0, 0.0] F4=0.0 bands=['C_same', 'C_same']
- `E03f-T25-ax1-rho0.35` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R(512) = [1.220126, 1.220126] holds at or above 1.1 with residual <= 0.05 and exact mirroring: E03e's H_same survives refinement and may be read as stable at the graded pair. Not stronger than that: m_sensitivity shows raw fields still refining between 256 and 512 while the two fitted slopes repeat, so what is demonstrated is estimator-stability at the pair, not a proof of a limit
  - F1=[0.0, 0.0] F4=0.0 bands=['C_same', 'C_same']

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03f \
       --out-md reports/E03f_receipts.md \
       --out-json evidence/ledgers/E03f_receipt_index.json
```

