# E03 执行报告 · 因果传播的各向异性与有效速度

- 契约 SHA-256：`5d7b602447f31bcb9e87e8eee189f6460a75592ae762770d338ea2342d776b2b`
- 预注册 SHA-256：`4b0bba7d82b254e0a973f92f1c29f0441a7799986d151baec0624f437bccfa48`（磁盘一致：True）
- 生成时间：2026-12-26T06:47:37Z
- **总裁决：FAIL / claim=rejected**
- 理由：scale-stability failed for: lat_open_d1@rho=0.35, lat_open_d1@rho=0.7, lat_open_d1@rho=1.0
- 证据上限：E4_local_numeric（合成图 + sim_only）；'有效速度'是规则+图的性质，不是物理速度。

## 1. A 层：完整性与控制

- 锥不被越界（viol/premature=0）：True
- Hop 度量亚光（slack≥0）：True
- 上游零泄漏：True
- **标定控制 ρ=1 → A=1**：True 偏差={'8': 0.0, '12': 0.0, '16': 0.0, '24': 0.0, '32': 0.0}
- 零对照（空图）：True
- 反向对照（inplace_broken）触发：True
- 收敛 + 确定性重放：True
- **A 层状态：PASS**

## 2. B 层：跨 T 稳定性

| family | ρ | 状态 | S(v+) | S(v-) | S(A) | b1/b2/b3/b4 |
|---|---|---|---|---|---|---|
| lat_open_d1 | 0.35 | FAIL | 0.1563 | 0.3376 | 0.164 | False/False/True/True |
| lat_open_d1 | 0.7 | FAIL | 0.1563 | 0.1165 | 0.0851 | False/True/True/True |
| lat_open_d1 | 1.0 | FAIL | 0.1563 | 0.1563 | 0.0 | False/False/True/True |
| lat_open_d1|degree_preserving | 0.35 | REPORTED | None | None | None | None/None/None/None |
| lat_open_d1|shuffled_links | 0.35 | REPORTED | 2.5455 | None | None | None/None/None/None |
| lat_open_d2 | 0.35 | REPORTED | 6.7081 | None | None | None/None/None/None |
| lat_open_d2 | 1.0 | REPORTED | 6.7081 | None | None | None/None/None/None |
| random_layered | 1.0 | REPORTED | 1.3078 | None | None | None/None/None/None |
| sprinkling_d1 | 1.0 | REPORTED | 6.1107 | None | None | None/None/None/None |
| sprinkling_d1|degree_preserving | 0.35 | REPORTED | 7.957 | None | None | None/None/None/None |
| sprinkling_d1|shuffled_links | 0.35 | REPORTED | 11.1584 | None | None | None/None/None/None |
| sprinkling_d2 | 1.0 | REPORTED | 45.0846 | None | None | None/None/None/None |

## 3. C 层：可检测性与解耦

- A(ρ) 中位：{'1.0': 1.0, '0.7': 1.0925, '0.35': 1.4385}
- C1 单调：True · C2 幅度≥1.15：True · CI 不含 1：None
- C3 零模型偏差（须 ≤0.5× 主模型）：{'lat_open_d1|degree_preserving': 0.314, 'lat_open_d1|shuffled_links': 0.8035} → False
- **C 层状态：FAIL**

## 4. 逐格摘要

| cell | n | A | v+ | v- | 支撑v | slack | viol | leak | infl | conv |
|---|---|---|---|---|---|---|---|---|---|---|
| lat_open_d1@T8@rho0.35 | 168 | 1.6522 | 0.5846 | 0.3538 | 0.6359 | 0.3795 | 0 | 0 | 0.377 | 0.01871 |
| lat_open_d1@T8@rho0.7 | 168 | 1.0857 | 0.5846 | 0.5385 | 0.6359 | 0.3795 | 0 | 0 | 0.377 | 0.01912 |
| lat_open_d1@T8@rho1.0 | 168 | 1.0000 | 0.5846 | 0.5846 | 0.6359 | 0.3795 | 0 | 0 | 0.377 | 0.01948 |
| lat_open_d1@T12@rho0.35 | 372 | 1.4385 | 0.5912 | 0.4110 | 0.8418 | 0.1253 | 0 | 0 | 0.383 | 0.01871 |
| lat_open_d1@T12@rho0.7 | 372 | 1.0591 | 0.5912 | 0.5582 | 0.8418 | 0.1187 | 0 | 0 | 0.385 | 0.01912 |
| lat_open_d1@T12@rho1.0 | 372 | 1.0000 | 0.5912 | 0.5912 | 0.8418 | 0.0945 | 0 | 0 | 0.385 | 0.01948 |
| lat_open_d1@T16@rho0.35 | 656 | 1.4724 | 0.6393 | 0.4342 | 0.7709 | 0.1231 | 0 | 0 | 0.377 | 0.01871 |
| lat_open_d1@T16@rho0.7 | 656 | 1.1198 | 0.6393 | 0.5709 | 0.7709 | 0.1026 | 0 | 0 | 0.388 | 0.01912 |
| lat_open_d1@T16@rho1.0 | 656 | 1.0000 | 0.6393 | 0.6393 | 0.7709 | 0.1026 | 0 | 0 | 0.389 | 0.01948 |
| lat_open_d1@T24@rho0.35 | 1464 | 1.4194 | 0.6568 | 0.4627 | 0.7692 | 0.1361 | 0 | 0 | 0.355 | 0.01871 |
| lat_open_d1@T24@rho0.7 | 1464 | 1.0925 | 0.6568 | 0.6012 | 0.7692 | 0.1243 | 0 | 0 | 0.376 | 0.01912 |
| lat_open_d1@T24@rho1.0 | 1464 | 1.0000 | 0.6568 | 0.6568 | 0.7692 | 0.1112 | 0 | 0 | 0.383 | 0.01948 |
| lat_open_d1@T32@rho0.35 | 2592 | 1.4283 | 0.6760 | 0.4733 | 0.7367 | 0.1493 | 0 | 0 | 0.327 | 0.01871 |
| lat_open_d1@T32@rho0.7 | 2592 | 1.1492 | 0.6760 | 0.5882 | 0.7367 | 0.1285 | 0 | 0 | 0.349 | 0.01912 |
| lat_open_d1@T32@rho1.0 | 2592 | 1.0000 | 0.6760 | 0.6760 | 0.7367 | 0.1204 | 0 | 0 | 0.365 | 0.01948 |
| lat_open_d1|degree_preserving@T12@rho0.35 | 372 | 1.3140 | 0.6296 | 0.4791 | 0.0505 | 0.5187 | 0 | 0 | 0.871 | 0.01021 |
| lat_open_d1|degree_preserving@T24@rho0.35 | 1464 | None | 0.0000 | 0.0000 | 0.0000 | 0.4556 | 0 | 0 | 0.924 | 0.00967 |
| lat_open_d1|empty@T8@rho0.35 | 168 | None | None | None | None | None | 0 | 0 | 0.000 | None |
| lat_open_d1|empty@T12@rho0.35 | 372 | None | None | None | None | None | 0 | 0 | 0.000 | None |
| lat_open_d1|empty@T16@rho0.35 | 656 | None | None | None | None | None | 0 | 0 | 0.000 | None |
| lat_open_d1|empty@T24@rho0.35 | 1464 | None | None | None | None | None | 0 | 0 | 0.000 | None |
| lat_open_d1|empty@T32@rho0.35 | 2592 | None | None | None | None | None | 0 | 0 | 0.000 | None |
| lat_open_d1|shuffled_links@T12@rho0.35 | 372 | 0.2355 | 0.2769 | 1.1758 | 0.0000 | 0.5209 | 0 | 0 | 0.617 | 0.01136 |
| lat_open_d1|shuffled_links@T24@rho0.35 | 1464 | 0.1575 | 0.0781 | 0.4959 | 0.0000 | 0.4556 | 0 | 0 | 0.751 | 0.01172 |
| lat_open_d2@T8@rho0.35 | 392 | 0.2895 | 0.0846 | 0.2923 | 0.0000 | 0.3769 | 0 | 0 | 0.714 | 0.02076 |
| lat_open_d2@T8@rho1.0 | 392 | 1.0000 | 0.0846 | 0.0846 | 0.0000 | 0.3769 | 0 | 0 | 0.714 | 0.02250 |
| lat_open_d2@T12@rho0.35 | 972 | 0.4220 | 0.1604 | 0.3802 | 0.0505 | 0.0505 | 0 | 0 | 0.753 | 0.01866 |
| lat_open_d2@T12@rho1.0 | 972 | 1.0000 | 0.1604 | 0.1604 | 0.0264 | 0.0505 | 0 | 0 | 0.753 | 0.02024 |
| lat_open_d2@T16@rho0.35 | 1936 | 0.4056 | 0.1248 | 0.3077 | 0.0393 | 0.0615 | 0 | 0 | 0.773 | 0.01866 |
| lat_open_d2@T16@rho1.0 | 1936 | 1.0000 | 0.1248 | 0.1248 | 0.0393 | 0.0479 | 0 | 0 | 0.773 | 0.02024 |
| lat_open_d2@T24@rho0.35 | 4056 | 0.3309 | 0.0533 | 0.1609 | 0.0142 | 0.0828 | 0 | 0 | 0.820 | 0.01866 |
| lat_open_d2@T24@rho1.0 | 4056 | 1.0000 | 0.0533 | 0.0533 | 0.0142 | 0.0615 | 0 | 0 | 0.820 | 0.02024 |
| lat_open_d2@T32@rho0.35 | 7200 | 0.2000 | 0.0208 | 0.1041 | 0.0000 | 0.0724 | 0 | 0 | 0.844 | 0.01866 |
| lat_open_d2@T32@rho1.0 | 7200 | 1.0000 | 0.0208 | 0.0208 | 0.0000 | 0.0471 | 0 | 0 | 0.844 | 0.02024 |
| random_layered@T12@rho1.0 | 128 | None | 8.1275 | None | 9.7231 | 0.1451 | 0 | 0 | 0.445 | 0.01956 |
| random_layered@T24@rho1.0 | 512 | None | 18.7568 | None | 19.5178 | 0.1112 | 0 | 0 | 0.840 | 0.01924 |
| sprinkling_d1@T12@rho1.0 | 128 | 0.9589 | 0.0111 | 0.0128 | 0.0089 | 0.1187 | 0 | 0 | 0.657 | 0.02068 |
| sprinkling_d1@T24@rho1.0 | 512 | 0.5530 | 0.0016 | 0.0017 | 0.0012 | 0.1621 | 0 | 0 | 0.530 | 0.01962 |
| sprinkling_d1|degree_preserving@T12@rho0.35 | 128 | 0.2980 | 0.0098 | 0.0267 | 0.0043 | 0.1560 | 0 | 0 | 0.756 | 0.01388 |
| sprinkling_d1|degree_preserving@T24@rho0.35 | 512 | 0.2498 | 0.0011 | 0.0046 | 0.0009 | 0.2331 | 0 | 0 | 0.603 | 0.01330 |
| sprinkling_d1|shuffled_links@T12@rho0.35 | 128 | 0.3935 | 0.0072 | 0.0147 | 0.0017 | 0.3604 | 0 | 0 | 0.638 | 0.01510 |
| sprinkling_d1|shuffled_links@T24@rho0.35 | 512 | 0.2970 | 0.0006 | 0.0017 | 0.0002 | 0.4556 | 0 | 0 | 0.795 | 0.01300 |
| sprinkling_d2@T12@rho1.0 | 128 | 0.3529 | 0.0014 | 0.0024 | 0.0006 | 0.5736 | 0 | 0 | 0.909 | 0.02091 |
| sprinkling_d2@T24@rho1.0 | 512 | 0.5566 | 0.0000 | 0.0000 | 0.0000 | 0.6817 | 0 | 0 | 0.943 | 0.01983 |

## 5. 诚实边界

- 标定控制先失败的版本（extent≈T）测的是边界饱和，不是方向性；该缺陷已写入 pre-registration rev5，没有事后放宽阈值。
- MIC 环面不能用于方向投影（信号绕回会进入另一半空间）——`rev4` 记录，E01 仍用环面，其判据不依赖方向。
- 支撑前沿按构造贴着光锥，因此各向异性判据只压在持续（θ-激活）前沿上。
- 全部为合成规则+合成图：即便 supported，也只到数值实现/理论兼容级，不构成 CNF/TOE 预言。
- 失败与不确定条目同等入台账（append-only），历史条目不得改写。

