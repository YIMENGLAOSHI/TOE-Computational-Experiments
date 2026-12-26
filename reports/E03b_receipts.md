# E03b 正式回执索引

- 来源目录：`/workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments/evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**15** · 裁决分布：`{'INCONCLUSIVE': 15}`
- 契约 SHA-256（同批）：`4bf46d8f913341a987b7e6b747b045b55629768dd811506b500551875a8581e6`
- 预注册 SHA-256（同批）：`8bc7a30e1fd6a7c97e3385a2158f2dd9b3a1b6a33c9e427e18c47373f5706177`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E03b-lat_open_d1-T24-rho0.35` | lat_open_d1 | T=24, buckets=24, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.687968, v_minus=0.489152, anisotropy=1.406452, cone_slack=0.151085, violation_rate=0.0, upstream_leak=0.0 | `96025080bcbb` |
| `E03b-lat_open_d1-T24-rho0.7` | lat_open_d1 | T=24, buckets=24, m_primary=32, rho=0.7 | 1 | **INCONCLUSIVE** | v_plus=0.687968, v_minus=0.591716, anisotropy=1.162667, cone_slack=0.138462, violation_rate=0.0, upstream_leak=0.0 | `f6fd9439e6ff` |
| `E03b-lat_open_d1-T24-rho1.0` | lat_open_d1 | T=24, buckets=24, m_primary=32, rho=1.0 | 1 | **INCONCLUSIVE** | v_plus=0.687968, v_minus=0.687968, anisotropy=1.0, cone_slack=0.114793, violation_rate=0.0, upstream_leak=0.0 | `7e4eb27f4b81` |
| `E03b-lat_open_d1-T32-rho0.35` | lat_open_d1 | T=32, buckets=32, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.703469, v_minus=0.473002, anisotropy=1.487245, cone_slack=0.148115, violation_rate=0.0, upstream_leak=0.0 | `0f1ddcedd1f1` |
| `E03b-lat_open_d1-T32-rho0.7` | lat_open_d1 | T=32, buckets=32, m_primary=32, rho=0.7 | 1 | **INCONCLUSIVE** | v_plus=0.703469, v_minus=0.612971, anisotropy=1.147638, cone_slack=0.131222, violation_rate=0.0, upstream_leak=0.0 | `d5a79bb3ab41` |
| `E03b-lat_open_d1-T32-rho1.0` | lat_open_d1 | T=32, buckets=32, m_primary=32, rho=1.0 | 1 | **INCONCLUSIVE** | v_plus=0.703469, v_minus=0.703469, anisotropy=1.0, cone_slack=0.122775, violation_rate=0.0, upstream_leak=0.0 | `1ac68307f008` |
| `E03b-lat_open_d1-T48-rho0.35` | lat_open_d1 | T=48, buckets=48, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.691692, v_minus=0.481641, anisotropy=1.436116, cone_slack=0.155692, violation_rate=0.0, upstream_leak=0.0 | `0269fe0f68e9` |
| `E03b-lat_open_d1-T48-rho0.7` | lat_open_d1 | T=48, buckets=48, m_primary=32, rho=0.7 | 1 | **INCONCLUSIVE** | v_plus=0.691692, v_minus=0.612103, anisotropy=1.130027, cone_slack=0.146667, violation_rate=0.0, upstream_leak=0.0 | `40ce63277316` |
| `E03b-lat_open_d1-T48-rho1.0` | lat_open_d1 | T=48, buckets=48, m_primary=32, rho=1.0 | 1 | **INCONCLUSIVE** | v_plus=0.691692, v_minus=0.691692, anisotropy=1.0, cone_slack=0.138462, violation_rate=0.0, upstream_leak=0.0 | `9bd6de727ffe` |
| `E03b-lat_open_d1-T64-rho0.35` | lat_open_d1 | T=64, buckets=64, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.693085, v_minus=0.490443, anisotropy=1.413181, cone_slack=0.171406, violation_rate=0.0, upstream_leak=0.0 | `1f82d43b1df0` |
| `E03b-lat_open_d1-T64-rho1.0` | lat_open_d1 | T=64, buckets=64, m_primary=32, rho=1.0 | 1 | **INCONCLUSIVE** | v_plus=0.693085, v_minus=0.693085, anisotropy=1.0, cone_slack=0.126651, violation_rate=0.0, upstream_leak=0.0 | `835ebd9e7099` |
| `E03b-lat_open_d1_degree_preserving-T48-rho0.35` | lat_open_d1|degree_preserving | T=48, buckets=48, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.0, v_minus=0.0, anisotropy=None, cone_slack=0.881846, violation_rate=0.0, upstream_leak=0.0 | `06e13be8460a` |
| `E03b-lat_open_d1_empty-T48-rho0.35` | lat_open_d1|empty | T=48, buckets=48, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=None, v_minus=None, anisotropy=None, cone_slack=None, violation_rate=0.0, upstream_leak=0.0 | `56b274d047f9` |
| `E03b-lat_open_d1_shuffled_links-T48-rho0.35` | lat_open_d1|shuffled_links | T=48, buckets=48, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.0, v_minus=0.0, anisotropy=None, cone_slack=0.726769, violation_rate=0.0, upstream_leak=0.0 | `a34d54d648a9` |
| `E03b-lat_open_d1_sign_preserving-T48-rho0.35` | lat_open_d1|sign_preserving | T=48, buckets=48, m_primary=32, rho=0.35 | 1 | **INCONCLUSIVE** | v_plus=0.0, v_minus=0.0, anisotropy=None, cone_slack=0.639795, violation_rate=0.0, upstream_leak=0.0 | `ba3d71d21805` |

## 裁决理由（逐格）

- `E03b-lat_open_d1-T24-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.35]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T24-rho0.7` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.7]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T24-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho1.0]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T32-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.35]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T32-rho0.7` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.7]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T32-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho1.0]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T48-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.35]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T48-rho0.7` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.7]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T48-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho1.0]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T64-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho0.35]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1-T64-rho1.0` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1@rho1.0]=PASS
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1_degree_preserving-T48-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1|degree_preserving@rho0.35]=None
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1_empty-T48-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1|empty@rho0.35]=None
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1_shuffled_links-T48-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1|shuffled_links@rho0.35]=None
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}
- `E03b-lat_open_d1_sign_preserving-T48-rho0.35` → INCONCLUSIVE / inconclusive · 等级上限 E4_local_numeric
  - C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
  - B[lat_open_d1|sign_preserving@rho0.35]=None
  - C=FAIL
  - A7 slopes={'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}}

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E03b \
       --out-md reports/E03b_receipts.md \
       --out-json evidence/ledgers/E03b_receipt_index.json
```

