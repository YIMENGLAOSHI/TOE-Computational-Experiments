# E03 正式回执索引

- 来源目录：`/workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments/evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**44** · 裁决分布：`{'FAIL': 44}`
- 契约 SHA-256（同批）：`7f9fba2c6b9d801264cfa9a52f2eeeb1a8476f71f1d35c5c0e2ff45aeff8d0b8`
- 预注册 SHA-256（同批）：`4b0bba7d82b254e0a973f92f1c29f0441a7799986d151baec0624f437bccfa48`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03-lat_open_d1_T12_rho0.35` | lat_open_d1 | T=12, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.591209, v_minus=0.410989, anisotropy=1.438503, cone_slack=0.125275, violation_rate=0.0, upstream_leak=0.0 | `9fd3f16f58b7` |
| `E03-lat_open_d1_T12_rho0.7` | lat_open_d1 | T=12, m_primary=32, rho=0.7 | 1 | **FAIL** | v_plus=0.591209, v_minus=0.558242, anisotropy=1.059055, cone_slack=0.118681, violation_rate=0.0, upstream_leak=0.0 | `5d27d2d5cdc0` |
| `E03-lat_open_d1_T12_rho1.0` | lat_open_d1 | T=12, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.591209, v_minus=0.591209, anisotropy=1.0, cone_slack=0.094505, violation_rate=0.0, upstream_leak=0.0 | `99771553de0b` |
| `E03-lat_open_d1_T16_rho0.35` | lat_open_d1 | T=16, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.639316, v_minus=0.434188, anisotropy=1.472441, cone_slack=0.123077, violation_rate=0.0, upstream_leak=0.0 | `fae6a85c8a05` |
| `E03-lat_open_d1_T16_rho0.7` | lat_open_d1 | T=16, m_primary=32, rho=0.7 | 1 | **FAIL** | v_plus=0.639316, v_minus=0.57094, anisotropy=1.11976, cone_slack=0.102564, violation_rate=0.0, upstream_leak=0.0 | `eb0bcb9cf3b3` |
| `E03-lat_open_d1_T16_rho1.0` | lat_open_d1 | T=16, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.639316, v_minus=0.639316, anisotropy=1.0, cone_slack=0.102564, violation_rate=0.0, upstream_leak=0.0 | `8fb2a446bc73` |
| `E03-lat_open_d1_T24_rho0.35` | lat_open_d1 | T=24, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.656805, v_minus=0.462722, anisotropy=1.419437, cone_slack=0.136095, violation_rate=0.0, upstream_leak=0.0 | `88246a487784` |
| `E03-lat_open_d1_T24_rho0.7` | lat_open_d1 | T=24, m_primary=32, rho=0.7 | 1 | **FAIL** | v_plus=0.656805, v_minus=0.601183, anisotropy=1.09252, cone_slack=0.12426, violation_rate=0.0, upstream_leak=0.0 | `1cc77751308f` |
| `E03-lat_open_d1_T24_rho1.0` | lat_open_d1 | T=24, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.656805, v_minus=0.656805, anisotropy=1.0, cone_slack=0.111243, violation_rate=0.0, upstream_leak=0.0 | `d109f911b833` |
| `E03-lat_open_d1_T32_rho0.35` | lat_open_d1 | T=32, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.676018, v_minus=0.473303, anisotropy=1.428298, cone_slack=0.149321, violation_rate=0.0, upstream_leak=0.0 | `c6fb81bb3d63` |
| `E03-lat_open_d1_T32_rho0.7` | lat_open_d1 | T=32, m_primary=32, rho=0.7 | 1 | **FAIL** | v_plus=0.676018, v_minus=0.588235, anisotropy=1.149231, cone_slack=0.128507, violation_rate=0.0, upstream_leak=0.0 | `8026d61c720b` |
| `E03-lat_open_d1_T32_rho1.0` | lat_open_d1 | T=32, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.676018, v_minus=0.676018, anisotropy=1.0, cone_slack=0.120362, violation_rate=0.0, upstream_leak=0.0 | `8b2e18adfd74` |
| `E03-lat_open_d1_T8_rho0.35` | lat_open_d1 | T=8, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.584615, v_minus=0.353846, anisotropy=1.652174, cone_slack=0.379487, violation_rate=0.0, upstream_leak=0.0 | `e06dd2a0304b` |
| `E03-lat_open_d1_T8_rho0.7` | lat_open_d1 | T=8, m_primary=32, rho=0.7 | 1 | **FAIL** | v_plus=0.584615, v_minus=0.538462, anisotropy=1.085714, cone_slack=0.379487, violation_rate=0.0, upstream_leak=0.0 | `4651ad52e689` |
| `E03-lat_open_d1_T8_rho1.0` | lat_open_d1 | T=8, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.584615, v_minus=0.584615, anisotropy=1.0, cone_slack=0.379487, violation_rate=0.0, upstream_leak=0.0 | `2475758fb8b5` |
| `E03-lat_open_d1_degree_preserving_T12_rho0.35` | lat_open_d1|degree_preserving | T=12, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.629588, v_minus=0.479121, anisotropy=1.314048, cone_slack=0.518681, violation_rate=0.0, upstream_leak=0.0 | `7ca12d3f8384` |
| `E03-lat_open_d1_degree_preserving_T24_rho0.35` | lat_open_d1|degree_preserving | T=24, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.0, v_minus=0.0, anisotropy=None, cone_slack=0.455621, violation_rate=0.0, upstream_leak=0.0 | `61bae66c20ce` |
| `E03-lat_open_d1_empty_T12_rho0.35` | lat_open_d1|empty | T=12, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `bddae54c6a1e` |
| `E03-lat_open_d1_empty_T16_rho0.35` | lat_open_d1|empty | T=16, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `967df85fc5f0` |
| `E03-lat_open_d1_empty_T24_rho0.35` | lat_open_d1|empty | T=24, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `650cf8d1f485` |
| `E03-lat_open_d1_empty_T32_rho0.35` | lat_open_d1|empty | T=32, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `6bf6a6e7e191` |
| `E03-lat_open_d1_empty_T8_rho0.35` | lat_open_d1|empty | T=8, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `9df9b462f76b` |
| `E03-lat_open_d1_shuffled_links_T12_rho0.35` | lat_open_d1|shuffled_links | T=12, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.276923, v_minus=1.175824, anisotropy=0.235514, cone_slack=0.520879, violation_rate=0.0, upstream_leak=0.0 | `0a3f4d9dcf5f` |
| `E03-lat_open_d1_shuffled_links_T24_rho0.35` | lat_open_d1|shuffled_links | T=24, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.078107, v_minus=0.495858, anisotropy=0.157518, cone_slack=0.455621, violation_rate=0.0, upstream_leak=0.0 | `5409ae694e0c` |
| `E03-lat_open_d2_T12_rho0.35` | lat_open_d2 | T=12, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.16044, v_minus=0.38022, anisotropy=0.421965, cone_slack=0.050549, violation_rate=0.0, upstream_leak=0.0 | `69060ffb2261` |
| `E03-lat_open_d2_T12_rho1.0` | lat_open_d2 | T=12, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.16044, v_minus=0.16044, anisotropy=1.0, cone_slack=0.050549, violation_rate=0.0, upstream_leak=0.0 | `7fe0b545442a` |
| `E03-lat_open_d2_T16_rho0.35` | lat_open_d2 | T=16, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.124786, v_minus=0.307692, anisotropy=0.405556, cone_slack=0.061538, violation_rate=0.0, upstream_leak=0.0 | `5ee06409fa2d` |
| `E03-lat_open_d2_T16_rho1.0` | lat_open_d2 | T=16, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.124786, v_minus=0.124786, anisotropy=1.0, cone_slack=0.047863, violation_rate=0.0, upstream_leak=0.0 | `a266e34e9705` |
| `E03-lat_open_d2_T24_rho0.35` | lat_open_d2 | T=24, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.053254, v_minus=0.160947, anisotropy=0.330882, cone_slack=0.08284, violation_rate=0.0, upstream_leak=0.0 | `3613db43ac91` |
| `E03-lat_open_d2_T24_rho1.0` | lat_open_d2 | T=24, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.053254, v_minus=0.053254, anisotropy=1.0, cone_slack=0.061538, violation_rate=0.0, upstream_leak=0.0 | `e4c3c86fce2d` |
| `E03-lat_open_d2_T32_rho0.35` | lat_open_d2 | T=32, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.020814, v_minus=0.104072, anisotropy=0.2, cone_slack=0.072398, violation_rate=0.0, upstream_leak=0.0 | `3d2eb4469170` |
| `E03-lat_open_d2_T32_rho1.0` | lat_open_d2 | T=32, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.020814, v_minus=0.020814, anisotropy=1.0, cone_slack=0.047059, violation_rate=0.0, upstream_leak=0.0 | `03f2c950a321` |
| `E03-lat_open_d2_T8_rho0.35` | lat_open_d2 | T=8, m_primary=32, rho=0.35 | 1 | **FAIL** | v_plus=0.084615, v_minus=0.292308, anisotropy=0.289474, cone_slack=0.376923, violation_rate=0.0, upstream_leak=0.0 | `35649154b4ac` |
| `E03-lat_open_d2_T8_rho1.0` | lat_open_d2 | T=8, m_primary=32, rho=1.0 | 1 | **FAIL** | v_plus=0.084615, v_minus=0.084615, anisotropy=1.0, cone_slack=0.376923, violation_rate=0.0, upstream_leak=0.0 | `11aae51ae7bc` |
| `E03-random_layered_T12_rho1.0` | random_layered | T=12, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=8.127473, v_minus=None, anisotropy=None, cone_slack=0.145055, violation_rate=0.0, upstream_leak=0.0 | `52d64dddf73c` |
| `E03-random_layered_T24_rho1.0` | random_layered | T=24, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=18.756805, v_minus=None, anisotropy=None, cone_slack=0.111243, violation_rate=0.0, upstream_leak=0.0 | `88fd96f80f3f` |
| `E03-sprinkling_d1_T12_rho1.0` | sprinkling_d1 | T=12, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=0.011077, v_minus=0.012809, anisotropy=0.958861, cone_slack=0.118681, violation_rate=0.0, upstream_leak=0.0 | `b50557d0bc32` |
| `E03-sprinkling_d1_T24_rho1.0` | sprinkling_d1 | T=24, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=0.001558, v_minus=0.001668, anisotropy=0.552958, cone_slack=0.16213, violation_rate=0.0, upstream_leak=0.0 | `492d78cf48fc` |
| `E03-sprinkling_d1_degree_preserving_T12_rho0.35` | sprinkling_d1|degree_preserving | T=12, m_primary=32, rho=0.35 | 30 | **FAIL** | v_plus=0.009766, v_minus=0.026742, anisotropy=0.298045, cone_slack=0.156044, violation_rate=0.0, upstream_leak=0.0 | `6d596f4416d5` |
| `E03-sprinkling_d1_degree_preserving_T24_rho0.35` | sprinkling_d1|degree_preserving | T=24, m_primary=32, rho=0.35 | 30 | **FAIL** | v_plus=0.00109, v_minus=0.004564, anisotropy=0.249777, cone_slack=0.233136, violation_rate=0.0, upstream_leak=0.0 | `d01b3c198ab2` |
| `E03-sprinkling_d1_shuffled_links_T12_rho0.35` | sprinkling_d1|shuffled_links | T=12, m_primary=32, rho=0.35 | 30 | **FAIL** | v_plus=0.007153, v_minus=0.014716, anisotropy=0.393543, cone_slack=0.36044, violation_rate=0.0, upstream_leak=0.0 | `76cc22074723` |
| `E03-sprinkling_d1_shuffled_links_T24_rho0.35` | sprinkling_d1|shuffled_links | T=24, m_primary=32, rho=0.35 | 30 | **FAIL** | v_plus=0.000588, v_minus=0.001675, anisotropy=0.297002, cone_slack=0.455621, violation_rate=0.0, upstream_leak=0.0 | `7416784836a8` |
| `E03-sprinkling_d2_T12_rho1.0` | sprinkling_d2 | T=12, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=0.001426, v_minus=0.002418, anisotropy=0.352895, cone_slack=0.573626, violation_rate=0.0, upstream_leak=0.0 | `60635938f5fd` |
| `E03-sprinkling_d2_T24_rho1.0` | sprinkling_d2 | T=24, m_primary=32, rho=1.0 | 30 | **FAIL** | v_plus=3.1e-05, v_minus=0.0, anisotropy=0.55658, cone_slack=0.681657, violation_rate=0.0, upstream_leak=0.0 | `36c5d0c9722e` |

## 裁决理由（逐格）

- `E03-lat_open_d1_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.35]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T12_rho0.7` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.7]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T12_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=1.0]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T16_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.35]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T16_rho0.7` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.7]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T16_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=1.0]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.35]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T24_rho0.7` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.7]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T24_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=1.0]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T32_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.35]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T32_rho0.7` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.7]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T32_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=1.0]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T8_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.35]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T8_rho0.7` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=0.7]=FAIL
  - C=FAIL
- `E03-lat_open_d1_T8_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1@rho=1.0]=FAIL
  - C=FAIL
- `E03-lat_open_d1_degree_preserving_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|degree_preserving@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d1_degree_preserving_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|degree_preserving@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d1_empty_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|empty@rho=0.35]=None
  - C=FAIL
- `E03-lat_open_d1_empty_T16_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|empty@rho=0.35]=None
  - C=FAIL
- `E03-lat_open_d1_empty_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|empty@rho=0.35]=None
  - C=FAIL
- `E03-lat_open_d1_empty_T32_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|empty@rho=0.35]=None
  - C=FAIL
- `E03-lat_open_d1_empty_T8_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|empty@rho=0.35]=None
  - C=FAIL
- `E03-lat_open_d1_shuffled_links_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|shuffled_links@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d1_shuffled_links_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d1|shuffled_links@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T12_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T16_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T16_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T24_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T32_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T32_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T8_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=0.35]=REPORTED
  - C=FAIL
- `E03-lat_open_d2_T8_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[lat_open_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-random_layered_T12_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[random_layered@rho=1.0]=REPORTED
  - C=FAIL
- `E03-random_layered_T24_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[random_layered@rho=1.0]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_T12_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1@rho=1.0]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_T24_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1@rho=1.0]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_degree_preserving_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1|degree_preserving@rho=0.35]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_degree_preserving_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1|degree_preserving@rho=0.35]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_shuffled_links_T12_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1|shuffled_links@rho=0.35]=REPORTED
  - C=FAIL
- `E03-sprinkling_d1_shuffled_links_T24_rho0.35` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d1|shuffled_links@rho=0.35]=REPORTED
  - C=FAIL
- `E03-sprinkling_d2_T12_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d2@rho=1.0]=REPORTED
  - C=FAIL
- `E03-sprinkling_d2_T24_rho1.0` → FAIL / rejected · 等级上限 E4_local_numeric
  - scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
  - B[sprinkling_d2@rho=1.0]=REPORTED
  - C=FAIL

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03 \
       --out-md reports/E03_receipts.md \
       --out-json evidence/ledgers/E03_receipt_index.json
```

