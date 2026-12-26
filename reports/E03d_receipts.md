# E03d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**12** · 裁决分布：`{'INCONCLUSIVE': 12}`
- 契约 SHA-256（同批）：`5de389910dc1f281c9a726048ff9a30f07cd60571298dbcdd0aeeb81e37a63af`
- 预注册 SHA-256（同批）：`1ebc1f3ced1b5a965de7f4afd70d93f7a6caacc0764f3ab68c7af873a5f19b15`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03d-T12-axis0-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `53873f7a4b6e` |
| `E03d-T12-axis0-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `8a195945b710` |
| `E03d-T12-axis1-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `4fadc84ff45e` |
| `E03d-T12-axis1-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `5822cbe96f9d` |
| `E03d-T16-axis0-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `a796795f3f6a` |
| `E03d-T16-axis0-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `9053c9d6239b` |
| `E03d-T16-axis1-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `07897ed0a857` |
| `E03d-T16-axis1-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `272d57e6380c` |
| `E03d-T20-axis0-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `72b650892a08` |
| `E03d-T20-axis0-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `249106df16b2` |
| `E03d-T20-axis1-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **INCONCLUSIVE** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `782e62f4be75` |
| `E03d-T20-axis1-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **INCONCLUSIVE** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `3013fa7a678e` |

## 裁决理由（逐格）

- `E03d-T12-axis0-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis0-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis1-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis1-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis0-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis0-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis1-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis1-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis0-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis0-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis1-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis1-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - D1-D4 hold on the sustained fronts (axis-tracking, exact transposition, orthogonal axis = 1.000000, scale-stable), but the frozen D5 criterion is mis-specified: it demands asymmetry from cone-bound onset fronts, which rev3 itself says cannot carry it. Recorded as definition_wrong; the executed protocol is not silently re-fitted - see E03e for the corrected statement.
  - D1=True D2=True D3=True D4=True D5=False

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03d \
       --out-md reports/E03d_receipts.md \
       --out-json evidence/ledgers/E03d_receipt_index.json
```

