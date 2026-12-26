# E01 预注册 · 有限局域因果网络的传播锥、尺度稳定性与有效维数

**状态**：本文件在执行前写定并计算 SHA-256，写入契约 `prediction_freeze.preregistration_sha256`。
运行结束后任何阈值改动都会让 `EvidenceAdapter.build_receipt()` 拒收回执（代码强制，非约定）。
**上位依据**：`YIMENGLAOSHI_TOE仿真项目群_全面发展与E01实施方案` 第六、七节；`面向 TOE 仓库验证的仿真与代理模型项目全方面发展方案` 4.1/4.2/4.4。

---

## 0. 主张边界（先说清楚这次不证明什么）

- 本实验研究的是**有限有向无环图 + 局域更新规则**的传播结构，不是时空本体论。
- E01 通过 ≠ TOE 通过，只等于"该数学/计算命题在其冻结范围内通过其预注册检验"。
- 图上的谱维数 / 球增长维数是**图性质**，不得称 Hausdorff 维数，不得称"时空维数已被导出"。
  （实施方案 §2.1：相似维数不能直接称 Hausdorff 维数；§四：层级几何重采样不得直接叫 RG。）
- 全部输入为合成图与合成动力学，故 `sim_only=true`，证据等级上限 `E4_local_numeric`；
  本实验无权产生任何 E2/E3 级结论，也无权为 TOE 主张提供"外部经验"证据。
- 若结果只恢复"扰动沿图论光锥以 ≤1 边/延迟单位传播"这一已知离散事实，
  其等级为**数值实现/理论兼容**，不是独立新预言（实施方案 §7.6 末段）。

## 1. 模型（定义即参数，全部声明来源）

状态：每个节点 $x_v \in [0,1]$，初始 $x_{s}=1$（持续注入），其余 0。

$$\frac{dx_v}{dt} = -\lambda x_v + w\,(1-x_v)\sum_{u\in \mathrm{Pa}(v)} x_u(t-\Delta)$$

- 一条有向边消耗一个延迟单位 $\Delta = 1$；父节点取值一律取 $t-\Delta$ 的历史快照（因果锥由此可检验）。
- $(1-x_v)$ 因子使状态有界。无线性版本的"泄漏驱动"在平均度 > 1 的图上指数发散，会把数值伪影当成前沿。
- 激活定义：$\mathrm{act}_v = \min\{t : x_v(t) \ge \theta\}$；起波定义：$\mathrm{onset}_v = \min\{t : x_v(t) > \epsilon_{\mathrm{on}}\}$。

| 参数 | 值 | 单位 | kind | provenance |
|---|---|---|---|---|
| $\lambda$ | 0.05 | 1/Δ | defined | analytic |
| $w$ | 0.9 | 1/Δ | defined | analytic |
| $\theta$ | 0.5 | – | defined | analytic |
| $\epsilon_{\mathrm{on}}$ | 1e-6 | – | defined | analytic |
| 注入幅值 | 1.0 | – | defined | analytic |
| $m_{\text{substeps}}$ | {2,4,8,16,32} | – | defined | analytic |
| 图族规模 $N$ 目标 | {64,128,256,512,1024} | – | defined | analytic |
| 桶数公式 | $\mathrm{buckets}=\mathrm{round}(N^{1/(d+1)})$ | – | defined | analytic |
| 种子基 | 20261225 + family_idx·1000 + size_idx·30 + k | – | defined | analytic |

**源点选择规则 A3（仅用图结构，不看任何动力学结果）**：在所有节点中取前向可达集 $|\mathrm{reach}(v)|$ 最大者，
并列取 rank 最小者。

**首点选择规则 A4（消融用）**：源点取 rank 最小层内的同类节点，仅用于消融，不参与主判据。

## 2. 图族与对照（实施方案 §7.3 A–E）

| 组 | 图族 | 角色 |
|---|---|---|
| A | `lattice_dag_d1`、`lattice_dag_d2`（Z^d 环面 MIC × 因果桶，Chebyshev 锥边） | 确定性几何基线 |
| B | `random_layered`（相邻桶二部随机边，密度 0.12） | 是否只是图随机性 |
| C | `sprinkling_d1`、`sprinkling_d2`（Poisson 撒点，因果序 cover 关系） | 连续几何候选 |
| D | `degree_preserving(sprinkling_d*)`（桶保持边交换 MCMC，入出度不变） | 区分几何效应与度分布效应 |
| E | `shuffled_links(sprinkling_d*)`、`empty(...)` | 零模型 |

**标准基线（解析）**：图论光锥 $r(t) \le d_{\max}$，且 $\mathrm{onset}_v \ge \mathrm{dist}_{\mathrm{dir}}(s,v)-1-2\Delta/m$。
扰动支撑集必须 $\subseteq \mathrm{reach}(s)$，超出部分为 0。

## 3. 估计量（命名 + 冻结拟合窗）

| 记号 | 估计量 | 窗口 |
|---|---|---|
| $v_{\mathrm{eff}}$ |  Hop 半径阶梯 $r(t)$ 的 OLS 斜率，$r(t)=\max\{\text{hops}_v: \mathrm{onset}_v\le t\}$ | $t\in[0.25\,t_{\mathrm{end}},\,0.9\,t_{\mathrm{end}}]$，24 采样点 |
| $g_{\mathrm{gain}}$ | $\ln(\max_{v: \mathrm{dist}=d} x_v(t_{\mathrm{end}}))$ 对 $d$ 的 OLS 斜率 | $d\in[1,4]$（`gain_depth_cap`，防止深层壳层被次网格到时噪声支配） |
| $d_B$ | $\ln B(r)$ 对 $\ln r$ 的 OLS 斜率，$B$ 为无向测地球 | $r\in[2,\lfloor R_{\max}/2\rfloor]$ |
| $d_s$ | $-2\,\mathrm{OLS}[\ln P(t),\ln t]$，$P$=随机回返概率（无向投影） | $t\in[3,\max(4,\lceil 0.2\,t_{\max}\rceil)]$，$t_{\max}=64$ |
| 粗粒化闭合 | 块图（按桶分块）$d_s$ 偏差与 `edge_retention` | 同上 |
| 聚合 | 组内**中位数**（先定，不按结果挑选）；尺度稳定性统计 $S=\max/\min-1$ | 跨 5 档规模 |
| 不确定度 | 种子Bootstrap percentile 95%（$nb=600$，seed=20261225） | – |

**独立实现复核（实施方案 §7.5"求解：离散迭代 + 独立实现复核"）**：
$d_s$ 主路 = 归一化拉普拉斯全谱（numpy）；对照路 = 纯 stdlib 分布精确推进（8 个代表源点，度加权）。
两者 $|d_s^{(1)}-d_s^{(2)}| \le 0.05$ 否则判 `tool_wrong` → QUARANTINED。

## 4. 执行矩阵（算力预算在结果之前定死）

- 规模：N ∈ {64,128,256,512,1024}（记录实现规模 $n$；桶数由公式给出，非挑选）。
- 确定性族（A/C 基础图）：1 个种子（图无随机性时 seeds=[20261225] 仅作管线一致性）。
- 随机族（B/C/D/E）：N ≤ 512 用 **30** 个种子；N ≥ 1024 用 **12** 个种子（算力封顶规则，先于结果确定；
  相应 $S$ 统计与 CI 宽度必须一并报告，不得因低种子数而免除判据）。
- 收敛套：$m \in \{8,16,32,64\}$（seed 0 全梯；所有种子的主指标在 $m=32$ 取值），主指标为**暂态到达时间** $\bar{\tau}_{\mathrm{onset}}$（壳层 $1\le d\le 4$ 的 onset 均值），通过条件同时要求最细两档相对变化 $\le 0.05$ 与
   一阶 Richardson 外推残差 $\le 0.03$（只查前者会放过尚未进入渐近区的阶梯，只查外推会掩盖阶梯未收敛）。
  （rev 2，首次执行前修订：原写 $g_{\mathrm{gain}}$。显式 Euler 的不动点 $x^*=wS/(wS+\lambda)$ 与步长无关，
   用末端振幅充当收敛判据等于自证通过；改用对 $1/m$ 敏感的暂态量。）
- $t_{\mathrm{end}} = \max(12, \mathrm{buckets}+2)$。

## 5. 判据（唯一裁决口径：PASS / FAIL / KILL / INCONCLUSIVE / QUARANTINED）

### E01-A 因果一致性（实现层，必须全过，否则整套结果隔离）
- A1 `violation_rate` == 0（任何 > 0 即 KILL，失败类型 `formalism_wrong` 优先排查实现）。
- A2 `premature_onset_rate` == 0（容差 $2\Delta/m$，已在 §1 声明）。
- A3 负对照：`inplace_broken` 变体必须让 A1 或 A2 触发；若未触发 → 整套 QUARANTINED（检查器空转，`tool_wrong`）。
- A4 零对照：`empty` 图必须 `influence_fraction` ≤ 0.02；否则 QUARANTINED（"什么都能传播"的估计量无效）。

### E01-B 尺度稳定性（每个图族独立判定）
- B1 $S(v_{\mathrm{eff}}) = \max/\min - 1 \le 0.15$ 跨 5 档规模。
- B2 $S(g_{\mathrm{gain}}) \le 0.15$；且 $g_{\mathrm{gain}}$ 符号在 5 档规模内不变号。
- B3 Bootstrap 95% CI 宽度 / |中位数| ≤ 0.20（种子数少的档位必须显式标注）。
- 不满足 B1 或 B2 → FAIL（命题在冻结范围内不成立，失败类型 `conjecture_wrong`）；
  因规模档数不足或 CI 过宽无法判定 → INCONCLUSIVE。

### E01-C 连续几何候选（只有 A、B 全过才裁决 C；否则记 "not reached"）
- C1 $|d_s - (d_{\mathrm{spatial}}+1)| \le 0.35$（几何族；$d_{\mathrm{spatial}}+1$ 为其无向投影的预期值）。
- C2 与 D 组（度保持代理）$|d_s^{\text{main}} - d_s^{D}| > 0.3$，否则 FAIL 且失败类型 `definition_wrong`
  （结论来自度分布而不是局域几何）。
- C3 最大三档规模的 $d_s$ 两两差 ≤ 0.25。
- C4 粗粒化闭合：块图 $|d_s^{\mathrm{cg}} - d_s| \le 0.3$ 且必须报告 `edge_retention`；
  超阈 → 记为"同族闭合不成立"，不得称 RG 流。

### 总评
- supported：A 全过 ∧ B 全过 ∧ C 全过。
- rejected：A1/A2/C2 触发 FAIL/KILL。
- inconclusive：B/C 因 CI、规模或收敛不足无法判定。
- quarantined：A3/A4/独立实现复核/收敛套/哈希任一失败。
- **即使 supported，最高也只到"数值实现/理论兼容"**；不得写成 CNF/TOE 独立预言（实施方案 §7.6）。

## 6. 停止线（先于结果声明）

1. 若 A3/A4 任一失败：立即停止扩算，先修工具，本轮全部回执标 QUARANTINED。
2. 若某图族最小规模档即触发 KILL：不得为救结论而放大 $m$、缩小 $\theta$ 或增删规模档。
3. 若 $m=2\to 32$ 仍不收敛：判 INCONCLUSIVE，禁止用"再算一档看看"的方式逼近通过。
4. 不得以放宽本文件阈值的方式复活历史 FAIL 案例（FALSIFIED_CLAIMS 永久回归，方案 §4.4）。

## 7. 产物与指纹

- 契约：`experiments/E01/contract.json`（含本文件 SHA-256）
- 每格回执：`evidence/receipts/<contract8>_<cell>.json` + 同名 `.contract.json`
- 原始/派生数据：`data/raw/`、`data/derived/`
- 汇总报告：`reports/E01_report.md`（含全部失败与不确定条目）
- 闸口：`python -m toe_cx.gatekeeper --dir evidence/receipts --self-test`

x

x

x

x

x

x
