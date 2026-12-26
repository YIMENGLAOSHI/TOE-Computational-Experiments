# E02 正式回执索引

- 来源目录：`/workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments/evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**20** · 裁决分布：`{'PASS': 20}`
- 契约 SHA-256（同批）：`2bb508bacfc6faecaa8bdd58bc57d21ae9323100d6fb23be9bd5e157bb9074f7`
- 预注册 SHA-256（同批）：`aa7470fcd6f75628a37a66d77fb3b67d6f1631ba3d58ecccadb03ad437da4f16`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E02-chain_1d-N16` | chain_1d | - | 1 | **PASS** | - | `6684e2f72bf2` |
| `E02-chain_1d-N32` | chain_1d | - | 1 | **PASS** | - | `09eda2cfcdbe` |
| `E02-chain_1d-N64` | chain_1d | - | 1 | **PASS** | - | `9b6fd256536d` |
| `E02-chain_1d-N8` | chain_1d | - | 1 | **PASS** | - | `7a0160256c65` |
| `E02-chain_1d_swapped-N16` | chain_1d|swapped | - | 1 | **PASS** | - | `38a5563f4a75` |
| `E02-chain_1d_swapped-N32` | chain_1d|swapped | - | 1 | **PASS** | - | `41309d339e4d` |
| `E02-chain_1d_swapped-N8` | chain_1d|swapped | - | 1 | **PASS** | - | `951bdd1a5ca1` |
| `E02-net_2d-N17` | net_2d | - | 1 | **PASS** | - | `5563b07f81dd` |
| `E02-net_2d-N33` | net_2d | - | 1 | **PASS** | - | `289b6920766e` |
| `E02-net_2d-N9` | net_2d | - | 1 | **PASS** | - | `9ed1c6f71b06` |
| `E02-net_2d_diag_only-N17` | net_2d|diag_only | - | 1 | **PASS** | - | `df2acc38529f` |
| `E02-net_2d_diag_only-N9` | net_2d|diag_only | - | 1 | **PASS** | - | `93812df3c62c` |
| `E02-net_2d_drop20-N17` | net_2d|drop20 | - | 30 | **PASS** | - | `acc838bb5a88` |
| `E02-net_2d_drop20-N33` | net_2d|drop20 | - | 30 | **PASS** | - | `9791d5fd1e02` |
| `E02-net_2d_drop20-N9` | net_2d|drop20 | - | 30 | **PASS** | - | `7c6f3efe71da` |
| `E02-net_2d_rewire-N17` | net_2d|rewire | - | 30 | **PASS** | - | `e6819a2e8a9c` |
| `E02-net_2d_rewire-N33` | net_2d|rewire | - | 30 | **PASS** | - | `89d4b1ec3c85` |
| `E02-net_2d_rewire-N9` | net_2d|rewire | - | 30 | **PASS** | - | `af336ce05001` |
| `E02-net_2d_swapped-N17` | net_2d|swapped | - | 1 | **PASS** | - | `445d20ad2795` |
| `E02-net_2d_swapped-N9` | net_2d|swapped | - | 1 | **PASS** | - | `bd24c7736172` |

## 裁决理由（逐格）

- `E02-chain_1d-N16` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d]=PASS
- `E02-chain_1d-N32` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d]=PASS
- `E02-chain_1d-N64` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d]=PASS
- `E02-chain_1d-N8` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d]=PASS
- `E02-chain_1d_swapped-N16` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d|swapped]=None
- `E02-chain_1d_swapped-N32` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d|swapped]=None
- `E02-chain_1d_swapped-N8` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[chain_1d|swapped]=None
- `E02-net_2d-N17` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d]=PASS
- `E02-net_2d-N33` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d]=PASS
- `E02-net_2d-N9` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d]=PASS
- `E02-net_2d_diag_only-N17` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|diag_only]=None
- `E02-net_2d_diag_only-N9` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|diag_only]=None
- `E02-net_2d_drop20-N17` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|drop20]=None
- `E02-net_2d_drop20-N33` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|drop20]=None
- `E02-net_2d_drop20-N9` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|drop20]=None
- `E02-net_2d_rewire-N17` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|rewire]=None
- `E02-net_2d_rewire-N33` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|rewire]=None
- `E02-net_2d_rewire-N9` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|rewire]=None
- `E02-net_2d_swapped-N17` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|swapped]=None
- `E02-net_2d_swapped-N9` → PASS / supported · 等级上限 E4_local_numeric
  - discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
  - B[net_2d|swapped]=None

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E02 \
       --out-md reports/E02_receipts.md \
       --out-json evidence/ledgers/E02_receipt_index.json
```

