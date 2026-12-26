# E02 执行报告 · 离散索网的连续极限（位移 / 能量 / 频率）

- 契约 SHA-256：`2bb508bacfc6faecaa8bdd58bc57d21ae9323100d6fb23be9bd5e157bb9074f7`
- 预注册 SHA-256：`aa7470fcd6f75628a37a66d77fb3b67d6f1631ba3d58ecccadb03ad437da4f16`（磁盘一致：True）
- 生成时间：2026-12-26T06:46:46Z
- **总裁决：PASS / claim=supported**
- 理由：discrete net converges to its membrane limit at the frozen order with null separation; ceiling stays E4_local_numeric
- 证据上限：E4_local_numeric；本实验只证明「该离散模型按 O(h^2) 收敛到其膜极限」。

## 1. A 层：完整性对照

- 反向对照 missing-1/l 触发：True (orders=[-1.0525, -1.0242])
- 零对照 无载荷恒零：True
- tension-only 与 NR 一致：True (nr_max=0.0)
- 独立装配一致：True (rel=1.4210854715201992e-16)
- **A 层状态：PASS**

## 2. B 层：收敛阶

| 族 | 状态 | p_L2 各档 | e_L2(最细) | e_freq | e_energy | 判据 |
|---|---|---|---|---|---|---|
| chain_1d | PASS | [2.0496, 2.0236, 2.0115] | 3.7438451536265553e-07 | 0.00010039578382306322 | 3.098627288855435e-05 | True/True/True/True |
| net_2d | PASS | [2.0731, 2.0557] | 3.4379892843550856e-06 | None | 0.0008417133241058115 | True/True/True/True |

## 3. C 层：零模型分离

{
 "separation_fine": {
  "net_2d|drop20": "INCONCLUSIVE",
  "net_2d|drop20_unsolvable": 0.667,
  "net_2d|rewire": 1237.79,
  "net_2d|rewire_p": 0.046
 },
 "c1_separated": true,
 "state": "PASS",
 "why": null
}

## 4. 逐格摘要

| cell | seeds | e_L2 | e_max | e_energy | e_freq | p_L2 | n_bars |
|---|---|---|---|---|---|---|---|
| chain_1d@8 | 1 | 0.000025 | 0.002016 | 0.001985 | 0.006413 | None | 8.0 |
| chain_1d@16 | 1 | 0.000006 | 0.000504 | 0.000496 | 0.001606 | None | 16.0 |
| chain_1d@32 | 1 | 0.000002 | 0.000125 | 0.000124 | 0.000402 | None | 32.0 |
| chain_1d@64 | 1 | 0.000000 | 0.000031 | 0.000031 | 0.000100 | None | 64.0 |
| chain_1d|swapped@8 | 1 | 0.088534 | 6.983871 | 6.984119 | 0.006413 | None | 8.0 |
| chain_1d|swapped@16 | 1 | 0.183630 | 14.992067 | 14.992066 | 0.001606 | None | 16.0 |
| chain_1d|swapped@32 | 1 | 0.373485 | 30.996000 | 30.996034 | 0.000402 | None | 32.0 |
| net_2d@9 | 1 | 0.000060 | 0.012198 | 0.013085 | None | None | 144.0 |
| net_2d@17 | 1 | 0.000014 | 0.003059 | 0.003369 | None | None | 544.0 |
| net_2d@33 | 1 | 0.000003 | 0.000757 | 0.000842 | None | None | 2112.0 |
| net_2d|diag_only@9 | 1 | 0.004348 | 17.859640 | 0.911690 | None | None | 144.0 |
| net_2d|diag_only@17 | 1 | 0.004313 | 74.438559 | 0.975350 | None | None | 544.0 |
| net_2d|drop20@9 | 30 | 0.001135 | 0.340637 | 0.140707 | None | None | 128.0 |
| net_2d|drop20@17 | 30 | 0.001768 | 0.415517 | 0.321862 | None | None | 460.0 |
| net_2d|drop20@33 | 30 | 0.002306 | 0.438058 | 0.486787 | None | None | 1740.0 |
| net_2d|rewire@9 | 30 | 0.004693 | 188.014351 | 0.995173 | None | None | 144.0 |
| net_2d|rewire@17 | 30 | 0.004393 | 505.426897 | 0.997717 | None | None | 544.0 |
| net_2d|rewire@33 | 30 | 0.004256 | 1211.822835 | 0.998878 | None | None | 2112.0 |
| net_2d|swapped@9 | 1 | 0.032512 | 0.873475 | 6.895324 | None | None | 144.0 |
| net_2d|swapped@17 | 1 | 0.065789 | 0.937309 | 14.946097 | None | None | 544.0 |

## 5. 诚实边界

- 参考解是同一连续方程的细网格 FD 解，不是实验；本实验不产生任何 E2/E3 证据。
- 收敛到连续极限 ≠「时空涌现」；等级为数值实现层。
- 失败与不确定条目同等入台账（append-only）。

