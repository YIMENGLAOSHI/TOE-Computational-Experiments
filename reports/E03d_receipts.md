# E03d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**12** · 裁决分布：`{'FAIL': 12}`
- 契约 SHA-256（同批）：`81956558413fc284c0dc93f1ba08b3ca66d7f30a26cb98c1f3ca77baa4a62f21`
- 预注册 SHA-256（同批）：`530484e09ca2ba2693e64db106d4723bf54ea4733c438c67e14fa83dd07e149b`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03d-T12-axis0-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `3e0f7a531a71` |
| `E03d-T12-axis0-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `fe29ad32d9d3` |
| `E03d-T12-axis1-rho0.35` | lattice_open_d2 | T=12, rho=0.35 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `dae368aea439` |
| `E03d-T12-axis1-rho1.0` | lattice_open_d2 | T=12, rho=1.0 | 1 | **FAIL** | cone_slack=0.238095, violation_rate=0.0, upstream_leak=0.0 | `828922b7f360` |
| `E03d-T16-axis0-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **FAIL** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `ec727b87f4b9` |
| `E03d-T16-axis0-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **FAIL** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `50a5eb5bde12` |
| `E03d-T16-axis1-rho0.35` | lattice_open_d2 | T=16, rho=0.35 | 1 | **FAIL** | cone_slack=0.117949, violation_rate=0.0, upstream_leak=0.0 | `9079ac80daf8` |
| `E03d-T16-axis1-rho1.0` | lattice_open_d2 | T=16, rho=1.0 | 1 | **FAIL** | cone_slack=0.106553, violation_rate=0.0, upstream_leak=0.0 | `b00b5f5f5e81` |
| `E03d-T20-axis0-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **FAIL** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `c3a30d8d996e` |
| `E03d-T20-axis0-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **FAIL** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `9a91a4a5655d` |
| `E03d-T20-axis1-rho0.35` | lattice_open_d2 | T=20, rho=0.35 | 1 | **FAIL** | cone_slack=0.06014, violation_rate=0.0, upstream_leak=0.0 | `a7fc198abb53` |
| `E03d-T20-axis1-rho1.0` | lattice_open_d2 | T=20, rho=1.0 | 1 | **FAIL** | cone_slack=0.043357, violation_rate=0.0, upstream_leak=0.0 | `9bbf81ac6276` |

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

