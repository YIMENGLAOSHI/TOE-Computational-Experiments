# E09e 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`7563c5d94373291dbad4982c8691a1ec91f10c8f87e39496b35a4e5b182d0774`
- 预注册 SHA-256（同批）：`655925aa2b3e6f9a66be6d750098f355f6b2b589bbbb75f28cb4ee77accb383a`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E09e-m1024-decision` | lattice_open_d2 | T=25 | 1 | **FAIL** | - | `a69709acd915` |

## 裁决理由（逐格）

- `E09e-m1024-decision` → FAIL / rejected · 等级上限 E4_local_numeric
  - at m=1024 f in [-0.309888,0.171524] excludes the decision point 0.5: per-node logistic delay explains at most 17% of the activation-ratio shift, so L is refuted in ratio space too, matching E09's rejection in absolute time
  - guards: consistency=True drift=True power=True (raw classify FAIL/L)
  - drift max 0.000753 vs budget 0.002878

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E09e \
       --out-md reports/E09e_receipts.md \
       --out-json evidence/ledgers/E09e_receipt_index.json
```

