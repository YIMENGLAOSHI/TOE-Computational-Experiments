# E03d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**12** · 裁决分布：`{'FAIL': 12}`
- 契约 SHA-256（同批）：`e59b98e59fa982173da80de563cf8e80a45e5ab6ace6bd40d9e64a7d32d330be`
- 预注册 SHA-256（同批）：`6b03876e722d1d19884455826281c723a953bf6b9d7fd78dcfc430791508b255`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03d-T12-axis0-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `23d78172215c` |
| `E03d-T12-axis0-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `52f76c5280c8` |
| `E03d-T12-axis1-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `cdc7a4798eca` |
| `E03d-T12-axis1-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `2998d1269f7e` |
| `E03d-T16-axis0-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **FAIL** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `4a3c47a06b1e` |
| `E03d-T16-axis0-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **FAIL** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `a541a90938f1` |
| `E03d-T16-axis1-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **FAIL** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `2d3477454a16` |
| `E03d-T16-axis1-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **FAIL** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `c3d555db6e64` |
| `E03d-T20-axis0-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **FAIL** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `cfbbd18dfc9e` |
| `E03d-T20-axis0-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **FAIL** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `c845c9883180` |
| `E03d-T20-axis1-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **FAIL** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `79b75fd836eb` |
| `E03d-T20-axis1-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **FAIL** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `052ac5316506` |

## 裁决理由（逐格）

- `E03d-T12-axis0-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis0-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis1-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T12-axis1-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis0-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis0-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis1-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T16-axis1-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis0-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis0-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis1-rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False
- `E03d-T20-axis1-rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - frozen D5 not met: support (epsilon-onset) fronts do not reproduce the axis pattern (ratios={'12': {'0': 1.01132, '1': 1.01132}, '16': {'0': 1.21118, '1': 1.21118}, '20': {'0': 1.192893, '1': 1.192893}}, floor_ok=False, transposition_ok=True); D1-D4 remain true and are reported separately
  - D1=True D2=True D3=True D4=True D5=False

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03d \
       --out-md reports/E03d_receipts.md \
       --out-json evidence/ledgers/E03d_receipt_index.json
```

