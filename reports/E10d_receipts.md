# E10d 正式回执索引

- 来源目录：`evidence/receipts`（索引只由磁盘上的回执推导，不重跑实验）
- 回执数：**1** · 裁决分布：`{'FAIL': 1}`
- 契约 SHA-256（同批）：`ac83be7d829445fb00f4060a8a174c36046144e5a002256ae90ed8d6bdb68223`
- 预注册 SHA-256（同批）：`49244ddef56d44a8062781b091b417bb1068004523f006ae20caa8157e5bf4bd`
- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。

## 单元格索引

| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |
|---|---|---|---|---|---|---|
| `E10d-lattice-phase-closed-form` | lattice_open_d2 | - | 1 | **FAIL** | - | `b01623ebd215` |

## 裁决理由（逐格）

- `E10d-lattice-phase-closed-form` → FAIL / rejected · 等级上限 E4_local_numeric
  - closed form misses the committed reading at m=128 by 1.049e-06 - the newly measured arrivals are not the quantity the ladder sees
  - S1=PASS S2=FAIL S3=FAIL dev={'16': 7.451820129844577e-07, '32': 7.451820129844577e-07, '64': 1.4110429447100614e-07, '128': 1.0490797546225394e-06, '256': 2.1383647808015382e-07, '512': 2.1383647808015382e-07}

## 可复核性

```bash
python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema
python ci/make_receipt_index.py --experiment E10d \
       --out-md reports/E10d_receipts.md \
       --out-json evidence/ledgers/E10d_receipt_index.json
```

