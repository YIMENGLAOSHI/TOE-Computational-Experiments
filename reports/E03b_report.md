# E03b 执行报告 · 渐近复验 + 符号计数保持零模型

- 契约 SHA-256：`e7c9d728bb97d2239129bdfe85f9400d380cbe3006a6c741fdea8b7f33b847ab`
- 预注册 SHA-256：`8bc7a30e1fd6a7c97e3385a2158f2dd9b3a1b6a33c9e427e18c47373f5706177`（磁盘一致：True）
- 生成时间：2026-12-26T09:06:01Z
- **总裁决：INCONCLUSIVE / claim=inconclusive**
- 理由：C-layer undetermined: c1=True c2=True c3=False c4=False | the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
- 证据上限 E4_local_numeric；E03 的回执与否证台账原样保留，本实验改变的是被判对象（T 档、窗、零模型）。

## 1. A 层前提

- 锥/上游/标定/零对照/反向对照/重放：见下
  - cone=True cone_bound=True upstream=True
  - 标定 A−1 偏差 `{'24': 0.0, '32': 0.0, '48': 0.0}` → True
  - zero=True negative=True integrity=True
- **A7 渐近诊断**（log-log 斜率，限制 v+≤0.15 / A≤0.1）：{'slope_v_plus': 0.0045, 'slope_anisotropy': 0.0, 'slope_v_hop': -0.0498, 'limits': {'v_plus': 0.15, 'anisotropy': 0.1}, 'gradeable': True, 'note': None} → True
- **A8 零模型有效性**：{"sign_preserving": {"census_kept": true}, "degree_preserving": {"census_drift": 0.38}, "pass": true} → True
- **A 层状态：PASS**

## 2. B 层 尺度稳定 + 窗碎屑（只裁决 lat_open_d1，T=64 仅外推）

| ρ | 状态 | S(v+) | S(v−) | S(A) | debris_bias | b1/b2/b3/b4 |
|---|---|---|---|---|---|---|
| 1.0 | None | None | None | None | None | None/None/None/None |
| 0.7 | None | None | None | None | None | None/None/None/None |
| 0.35 | None | None | None | None | None | None/None/None/None |

## 3. C 层 幅度 / 单调 / 解耦 / 归因可分

- A 中位（ρ=1.0/0.7/0.35）：{'1.0': 1.0, '0.7': 1.1476, '0.35': 1.4361}
- C1 单调 True · C2 幅度 True（门 1.15）
- C3 预算 0.5·|A−1| = 0.2181；零模型偏差 {} → False
- C4 归因可分（旧锚点偏离 ≥ 新锚点）：False（容差 0.02，符号普查漂移 {}）
- T=64 外推检查（不进 S()）：{'rho1.0': 1.0, 'rho0.35': 1.4131812420785805}
- 零模型是否维持前沿（决定 C3/C4 可否裁决）：{}
- C3/C4 可裁决性：False · the census-preserving null sustains no front, so A is undefined there and C3/C4 cannot be graded (reported, not passed)
- **C 层状态：FAIL**

## 4. 逐格摘要

| cell | 节点 | 杆 | A | v+ | v− | 支撑v | slack | cens-drift | 裁决 |
|---|---|---|---|---|---|---|---|---|---|
| lat_open_d1@T24@rho0.35 | 1464 | 4163 | 1.4065 | 0.6880 | 0.4892 | 0.7385 | 0.1511 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T24@rho0.7 | 1464 | 4163 | 1.1627 | 0.6880 | 0.5917 | 0.7385 | 0.1385 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T24@rho1.0 | 1464 | 4163 | 1.0000 | 0.6880 | 0.6880 | 0.7385 | 0.1148 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T32@rho0.35 | 2592 | 7471 | 1.4872 | 0.7035 | 0.4730 | 0.7167 | 0.1481 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T32@rho0.7 | 2592 | 7471 | 1.1476 | 0.7035 | 0.6130 | 0.7167 | 0.1312 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T32@rho1.0 | 2592 | 7471 | 1.0000 | 0.7035 | 0.7035 | 0.7167 | 0.1228 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T48@rho0.35 | 5808 | 16967 | 1.4361 | 0.6917 | 0.4816 | 0.7122 | 0.1557 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T48@rho0.7 | 5808 | 16967 | 1.1300 | 0.6917 | 0.6121 | 0.7122 | 0.1467 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T48@rho1.0 | 5808 | 16967 | 1.0000 | 0.6917 | 0.6917 | 0.7122 | 0.1385 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T64@rho0.35 | 10304 | 30303 | 1.4132 | 0.6931 | 0.4904 | 0.7037 | 0.1714 | 0.0000 | INCONCLUSIVE |
| lat_open_d1@T64@rho1.0 | 10304 | 30303 | 1.0000 | 0.6931 | 0.6931 | 0.7037 | 0.1267 | 0.0000 | INCONCLUSIVE |
| lat_open_d1|degree_preserving@T48@rho0.35 | 5808 | 16967 | None | 0.0000 | 0.0000 | 0.0000 | 0.8818 | 0.3167 | INCONCLUSIVE |
| lat_open_d1|empty@T48@rho0.35 | 5808 | 0 | None | None | None | None | None | 0.5000 | INCONCLUSIVE |
| lat_open_d1|shuffled_links@T48@rho0.35 | 5808 | 16967 | None | 0.0000 | 0.0000 | 0.0000 | 0.7268 | 0.3266 | INCONCLUSIVE |
| lat_open_d1|sign_preserving@T48@rho0.35 | 5808 | 16967 | None | 0.0000 | 0.0000 | 0.0000 | 0.6398 | 0.0000 | INCONCLUSIVE |

## 5. 诚实边界

- A8 把**零模型自身的有效性**变成前提：旧 `degree_preserving` 锚点会改变边的位移符号类别计数，所以它无法把'方向性来自几何排列'与'来自边普查'分开——本报告用数据说明这一点，而不是继续拿它当零点。
- 渐近状态与尺度稳定拆成**两条独立结论**（A7 斜率 + B 散布）：不再出现'判据不过却不知道差在哪'。
- 窗宽消融（debris_bias）与 B 同权重：挑窗被写成可判定的失败，而不是留给解释。
- **R2 未闭环**：度序列与符号计数都保持的重连让格网**完全不维持持续前沿**（$v_+=v_-=0$），因此 $A$ 在零模型上无定义，C3/C4 只能报 INCONCLUSIVE——把 "零模型不传播" 当作 "方向性已被排除" 是错的，反之亦错。
- **下一代协议必须先满足的门槛（写在这里，不在本代里改判据）**：零模型需要 (i) 保持度序列与符号计数，(ii) 仍然维持可测前沿（例如只做局部小比例重连，或采用 "分段保持序" 的重排），(iii) 用支撑前沿与持续前沿两套统计同时报数。
- 全部合成规则与图族；即便 supported，也只到数值实现/理论兼容级，不构成 CNF/TOE 预言。
- 失败与不确定条目同等入台账；E03 的 `rejected` 不因本实验而改写。

