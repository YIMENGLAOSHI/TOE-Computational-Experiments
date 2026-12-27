# E03e 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**14** · 裁决分布：`{'PASS': 14}`
- 契约 SHA-256（同批）：`fdb80e5379efbaf82ee74a3f75ab2203c9efbc89593ac37cd917c4a0b74807e4`
- 预注册 SHA-256（同批）：`fb2e38e946289136f966a3f1ee11f0e54231867cf61c32d23281b5645d752a03`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03e-T12-ax0-rho1.0-m128` | lattice_open_d2 | T=12, rho=1.0 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `f3709ee5e888` |
| `E03e-T12-ax0-rho1.0-m16` | lattice_open_d2 | T=12, rho=1.0 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `aa6c70b23d21` |
| `E03e-T12-ax0-rho1.0-m32` | lattice_open_d2 | T=12, rho=1.0 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `62ff4fe56f7e` |
| `E03e-T12-ax0-rho1.0-m64` | lattice_open_d2 | T=12, rho=1.0 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `cd032d782449` |
| `E03e-T25-ax0-rho0.35-m128` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `84f62d854bf5` |
| `E03e-T25-ax0-rho0.35-m16` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `0593ee538bae` |
| `E03e-T25-ax0-rho0.35-m256` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `ba49a3ee2390` |
| `E03e-T25-ax0-rho0.35-m32` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `28624d65040f` |
| `E03e-T25-ax0-rho0.35-m64` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `57364c8b7aa2` |
| `E03e-T25-ax1-rho0.35-m128` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `c3914f70faac` |
| `E03e-T25-ax1-rho0.35-m16` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `830eba5908f0` |
| `E03e-T25-ax1-rho0.35-m256` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `78b87ac573d4` |
| `E03e-T25-ax1-rho0.35-m32` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `1d7519d01957` |
| `E03e-T25-ax1-rho0.35-m64` | lattice_open_d2 | T=25, rho=0.35 | 1 | **PASS** | violation_rate=0.0, upstream_leak=0.0 | `27e204a1ac92` |

## 裁决理由（逐格）

- `E03e-T12-ax0-rho1.0-m128` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=128
- `E03e-T12-ax0-rho1.0-m16` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=16
- `E03e-T12-ax0-rho1.0-m32` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=32
- `E03e-T12-ax0-rho1.0-m64` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=64
- `E03e-T25-ax0-rho0.35-m128` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=128
- `E03e-T25-ax0-rho0.35-m16` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=16
- `E03e-T25-ax0-rho0.35-m256` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=256
- `E03e-T25-ax0-rho0.35-m32` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=32
- `E03e-T25-ax0-rho0.35-m64` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=64
- `E03e-T25-ax1-rho0.35-m128` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=128
- `E03e-T25-ax1-rho0.35-m16` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=16
- `E03e-T25-ax1-rho0.35-m256` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=256
- `E03e-T25-ax1-rho0.35-m32` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=32
- `E03e-T25-ax1-rho0.35-m64` → PASS / supported · 等级上限 E4_local_numeric
  - sup_R converges to a plateau at or above 1.10 on both axis settings ([{'axis': 0, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}, {'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'}]) and the fronts mirror within 0.05: reachability itself carries direction (H_same); theta is not the source of the anisotropy
  - E1_ok=True E2_ok=True E4_ok=True E3={'axis': 1, 'graded_pair': '128->256', 'sup_R_hi': 1.220126, 'reading': 'H_same'} A7viol=0 m=64

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03e \
       --out-md reports/E03e_receipts.md \
       --out-json evidence/ledgers/E03e_receipt_index.json
```

