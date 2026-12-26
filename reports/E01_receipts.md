# E01 正式回执索引

- 来源目录：`/workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments/evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**40** · 裁决分布：`{'FAIL': 40}`
- 契约 SHA-256（同批）：`4587f302e3aa006d4549cb2f1a0a1c8b609afb6ccba0771c308fc1f2cf85f23a`
- 预注册 SHA-256（同批）：`561f449f1d077c4e19a21f0ca8953dd37e58a459136e3437c3ec735a1726cdc3`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E01-lattice_dag_d1-N1024` | lattice_dag_d1 | buckets=32, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `35cd4223d1a5` |
| `E01-lattice_dag_d1-N128` | lattice_dag_d1 | buckets=11, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `e9cb2b38b0b8` |
| `E01-lattice_dag_d1-N256` | lattice_dag_d1 | buckets=16, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `1ee0ea22ec36` |
| `E01-lattice_dag_d1-N512` | lattice_dag_d1 | buckets=23, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `ce48fb693c0f` |
| `E01-lattice_dag_d1-N64` | lattice_dag_d1 | buckets=8, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `208b3a50ccb5` |
| `E01-lattice_dag_d2-N1024` | lattice_dag_d2 | buckets=10, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `3d1f8ec3c41f` |
| `E01-lattice_dag_d2-N128` | lattice_dag_d2 | buckets=5, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `87ee27a94831` |
| `E01-lattice_dag_d2-N256` | lattice_dag_d2 | buckets=6, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `db086c629a5e` |
| `E01-lattice_dag_d2-N512` | lattice_dag_d2 | buckets=8, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `47b9da90fdad` |
| `E01-lattice_dag_d2-N64` | lattice_dag_d2 | buckets=4, m_primary=32 | 1 | **FAIL** | violation_rate=0.0 | `c882e79f3c9d` |
| `E01-random_layered-N1024` | random_layered | buckets=32.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `007161287bd9` |
| `E01-random_layered-N128` | random_layered | buckets=11.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `40759ec94364` |
| `E01-random_layered-N256` | random_layered | buckets=16.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `8de004575bb3` |
| `E01-random_layered-N512` | random_layered | buckets=23.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `df8adbe7ff93` |
| `E01-random_layered-N64` | random_layered | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `3a36137cfdf7` |
| `E01-sprinkling_d1-N1024` | sprinkling_d1 | buckets=32.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `5982bdcb2d58` |
| `E01-sprinkling_d1-N128` | sprinkling_d1 | buckets=11.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `bc77afd6a7b3` |
| `E01-sprinkling_d1-N256` | sprinkling_d1 | buckets=16.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `cfe3ac50c178` |
| `E01-sprinkling_d1-N512` | sprinkling_d1 | buckets=23.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `e31be7aa4d4b` |
| `E01-sprinkling_d1-N64` | sprinkling_d1 | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `830a076f9ccd` |
| `E01-sprinkling_d1_degree_preserving-N1024` | sprinkling_d1|degree_preserving | buckets=32.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `20139f403ba8` |
| `E01-sprinkling_d1_degree_preserving-N128` | sprinkling_d1|degree_preserving | buckets=11.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `edee839a3ca0` |
| `E01-sprinkling_d1_degree_preserving-N256` | sprinkling_d1|degree_preserving | buckets=16.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `3ccb8a7f1da2` |
| `E01-sprinkling_d1_degree_preserving-N512` | sprinkling_d1|degree_preserving | buckets=23.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `4864993166b4` |
| `E01-sprinkling_d1_degree_preserving-N64` | sprinkling_d1|degree_preserving | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `8f78497311f4` |
| `E01-sprinkling_d1_shuffled_links-N1024` | sprinkling_d1|shuffled_links | buckets=32.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `c6e7a695527f` |
| `E01-sprinkling_d1_shuffled_links-N128` | sprinkling_d1|shuffled_links | buckets=11.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `ab8d5d8d7bf2` |
| `E01-sprinkling_d1_shuffled_links-N256` | sprinkling_d1|shuffled_links | buckets=16.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `3b9510ebc4bd` |
| `E01-sprinkling_d1_shuffled_links-N512` | sprinkling_d1|shuffled_links | buckets=23.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `8a9c8eb8aa75` |
| `E01-sprinkling_d1_shuffled_links-N64` | sprinkling_d1|shuffled_links | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `e0fb885b4f9c` |
| `E01-sprinkling_d2-N1024` | sprinkling_d2 | buckets=10.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `598b01a1b986` |
| `E01-sprinkling_d2-N128` | sprinkling_d2 | buckets=5.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `cc7e0aa2d360` |
| `E01-sprinkling_d2-N256` | sprinkling_d2 | buckets=6.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `25a65a062577` |
| `E01-sprinkling_d2-N512` | sprinkling_d2 | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `5ce854e157f2` |
| `E01-sprinkling_d2-N64` | sprinkling_d2 | buckets=4.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `d2846ce08c04` |
| `E01-sprinkling_d2_degree_preserving-N1024` | sprinkling_d2|degree_preserving | buckets=10.0, m_primary=32 | 12 | **FAIL** | violation_rate=0.0 | `55f1e1e6f8a5` |
| `E01-sprinkling_d2_degree_preserving-N128` | sprinkling_d2|degree_preserving | buckets=5.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `34ea0c3fd088` |
| `E01-sprinkling_d2_degree_preserving-N256` | sprinkling_d2|degree_preserving | buckets=6.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `e8d4a06360ac` |
| `E01-sprinkling_d2_degree_preserving-N512` | sprinkling_d2|degree_preserving | buckets=8.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `72cc602af4ad` |
| `E01-sprinkling_d2_degree_preserving-N64` | sprinkling_d2|degree_preserving | buckets=4.0, m_primary=32 | 30 | **FAIL** | violation_rate=0.0 | `bf31113a6b9e` |

## 裁决理由（逐格）

- `E01-lattice_dag_d1-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d1]=FAIL
  - C[lattice_dag_d1]=NOT_REACHED
- `E01-lattice_dag_d1-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d1]=FAIL
  - C[lattice_dag_d1]=NOT_REACHED
- `E01-lattice_dag_d1-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d1]=FAIL
  - C[lattice_dag_d1]=NOT_REACHED
- `E01-lattice_dag_d1-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d1]=FAIL
  - C[lattice_dag_d1]=NOT_REACHED
- `E01-lattice_dag_d1-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d1]=FAIL
  - C[lattice_dag_d1]=NOT_REACHED
- `E01-lattice_dag_d2-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d2]=FAIL
  - C[lattice_dag_d2]=NOT_REACHED
- `E01-lattice_dag_d2-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d2]=FAIL
  - C[lattice_dag_d2]=NOT_REACHED
- `E01-lattice_dag_d2-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d2]=FAIL
  - C[lattice_dag_d2]=NOT_REACHED
- `E01-lattice_dag_d2-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d2]=FAIL
  - C[lattice_dag_d2]=NOT_REACHED
- `E01-lattice_dag_d2-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[lattice_dag_d2]=FAIL
  - C[lattice_dag_d2]=NOT_REACHED
- `E01-random_layered-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[random_layered]=FAIL
  - C[random_layered]=NOT_APPLICABLE
- `E01-random_layered-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[random_layered]=FAIL
  - C[random_layered]=NOT_APPLICABLE
- `E01-random_layered-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[random_layered]=FAIL
  - C[random_layered]=NOT_APPLICABLE
- `E01-random_layered-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[random_layered]=FAIL
  - C[random_layered]=NOT_APPLICABLE
- `E01-random_layered-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[random_layered]=FAIL
  - C[random_layered]=NOT_APPLICABLE
- `E01-sprinkling_d1-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1]=FAIL
  - C[sprinkling_d1]=NOT_REACHED
- `E01-sprinkling_d1-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1]=FAIL
  - C[sprinkling_d1]=NOT_REACHED
- `E01-sprinkling_d1-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1]=FAIL
  - C[sprinkling_d1]=NOT_REACHED
- `E01-sprinkling_d1-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1]=FAIL
  - C[sprinkling_d1]=NOT_REACHED
- `E01-sprinkling_d1-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1]=FAIL
  - C[sprinkling_d1]=NOT_REACHED
- `E01-sprinkling_d1_degree_preserving-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|degree_preserving]=None
  - C[sprinkling_d1|degree_preserving]=None
- `E01-sprinkling_d1_degree_preserving-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|degree_preserving]=None
  - C[sprinkling_d1|degree_preserving]=None
- `E01-sprinkling_d1_degree_preserving-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|degree_preserving]=None
  - C[sprinkling_d1|degree_preserving]=None
- `E01-sprinkling_d1_degree_preserving-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|degree_preserving]=None
  - C[sprinkling_d1|degree_preserving]=None
- `E01-sprinkling_d1_degree_preserving-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|degree_preserving]=None
  - C[sprinkling_d1|degree_preserving]=None
- `E01-sprinkling_d1_shuffled_links-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|shuffled_links]=None
  - C[sprinkling_d1|shuffled_links]=None
- `E01-sprinkling_d1_shuffled_links-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|shuffled_links]=None
  - C[sprinkling_d1|shuffled_links]=None
- `E01-sprinkling_d1_shuffled_links-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|shuffled_links]=None
  - C[sprinkling_d1|shuffled_links]=None
- `E01-sprinkling_d1_shuffled_links-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|shuffled_links]=None
  - C[sprinkling_d1|shuffled_links]=None
- `E01-sprinkling_d1_shuffled_links-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d1|shuffled_links]=None
  - C[sprinkling_d1|shuffled_links]=None
- `E01-sprinkling_d2-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2]=FAIL
  - C[sprinkling_d2]=NOT_REACHED
- `E01-sprinkling_d2-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2]=FAIL
  - C[sprinkling_d2]=NOT_REACHED
- `E01-sprinkling_d2-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2]=FAIL
  - C[sprinkling_d2]=NOT_REACHED
- `E01-sprinkling_d2-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2]=FAIL
  - C[sprinkling_d2]=NOT_REACHED
- `E01-sprinkling_d2-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2]=FAIL
  - C[sprinkling_d2]=NOT_REACHED
- `E01-sprinkling_d2_degree_preserving-N1024` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2|degree_preserving]=None
  - C[sprinkling_d2|degree_preserving]=None
- `E01-sprinkling_d2_degree_preserving-N128` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2|degree_preserving]=None
  - C[sprinkling_d2|degree_preserving]=None
- `E01-sprinkling_d2_degree_preserving-N256` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2|degree_preserving]=None
  - C[sprinkling_d2|degree_preserving]=None
- `E01-sprinkling_d2_degree_preserving-N512` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2|degree_preserving]=None
  - C[sprinkling_d2|degree_preserving]=None
- `E01-sprinkling_d2_degree_preserving-N64` → FAIL / rejected · 等级上限 E4_local_numeric
  - at least one family failed the frozen scale-stability criteria (see 4b: one FAIL component is a criterion-definition defect)
  - B[sprinkling_d2|degree_preserving]=None
  - C[sprinkling_d2|degree_preserving]=None

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E01 \
       --out-md reports/E01_receipts.md \
       --out-json evidence/ledgers/E01_receipt_index.json
```

