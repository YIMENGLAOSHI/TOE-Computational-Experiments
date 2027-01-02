# TOE-Computational-Experiments

**SIMULATION_ONLY** — 本仓所有数值结论均为合成图 / 本地数值实验（证据等级上限 `E4_local_numeric`）。
本仓不声称验证了万物理论（TOE），不为任何物理主张提供外部经验证据，也不得接入实体控制回路。

计算实验的**编排与证据总入口**：统一实验契约、runner、五维验收闸、否证台账，以及首项实验 E01。
它不复制领域真源——索网归 CDSI、系留绳归 hoptether / cavewire、治理图归 garden-simulator。

## 为什么存在

两份审查方案的结论一致：仿真资产已经很多，但**没有一个地方规定"一次计算实验要交什么"**。
于是同一句"仿真显示……"在不同仓里含义完全不同。本仓把方案 §5 的接口规范落成可执行代码，
并让 CI 成为唯一有牙齿的裁判。

| 层 | 承载 | 严禁 |
|---|---|---|
| L1 理论 / 离散模型 | TOE-SYLVA、CDSI 猜想（PG/PA）、`toe_cx/adapters/cdsi.py` | 把 0 sorry 当物理成立 |
| L2 物理求解 | CDSI BarNet、hoptether RK4、garden-memristor | 把代理模型当终验 |
| L3 保真度基准 | garden-sim2real、garden-benchmark | 只报标定点的虚实差距 |
| L4 代理与验收 | PFE 方法线、garden-gatekeeper、garden-sindy-null | 提出方给自己授证据等级 |
| L5 垂直压力测试 | cavewire、caveofdr-sim、vehicle-universal-ir、urban-rural-cluster-sim | 跨领域同形即宣称机制统一 |

## 目录

```
schemas/     experiment_contract.schema.json, result_receipt.schema.json  (Draft 2020-12, additionalProperties:false)
toe_cx/      hashing · schema_validator · contract · model · runner · evidence · gatekeeper
             observables · graphfamilies · causal_model      # E01 的科学层
             adapters/  cdsi · hoptether · cavewire · garden_simulator   # 版本化外部接口
claims/      主张登记表（引用 TOE-SYLVA/CDSI 编号，不复制理论正文）
experiments/ E01 预注册 + 执行器
baselines/   解析基线（图论光锥）
null_models/ 零模型与代理模型说明
benchmarks/  已知答案的校验夹具（环 d_s=1、环面 d_s=2 …）
evidence/    receipts/ 回执 + ledgers/ 台账
FALSIFIED_CLAIMS/  否证台账（append-only）
reports/     自动汇总报告
papers/      成文结果（`papers/paper08/`：从干预响应矩阵读出因果环；`papers/paper09/`：噪声下的因果环判读）
ci/          工作流隐患扫描与 CI 止血手册
tests/       unittest（stdlib），含反向对照
```

## 契约的核心字段（为何不是走形式）

- `identity`：`commit_sha` 必为 40/64 位十六进制，或显式 `untracked:<sha16>`——不接受"最新版本"。
  `reviewer != executor` 由代码校验：自己给自己打分直接判无效（方案 §三）。
- `environment`：`seeds_locked` 必须为 `true`，并记录种子清单哈希。
- `numerics.convergence_suite` 必须为 `true`；`independent_implementation` 必须写出对照实现名。
- `evidence_design`：基线、零模型、负对照、消融、数据拆分、`evidence_level`、`sim_only` 全必填。
- `prediction_freeze`：预注册文件的 SHA-256 写进契约；写回执时会**重新计算磁盘上的哈希**，
  看到结果后再改阈值 → 直接拒收回执（`EvidenceAdapter.build_receipt`）。

## E01 在做什么

有限有向无环图上的一组局域更新规则
`dx_v/dt = -λx_v + w(1-x_v)Σ_{u∈Pa(v)} x_u(t-Δ)`，一条边消耗一个延迟单位。

- **A 层（门槛）**：扰动支撑集必须 ⊆ 前向可达集，且到达时间不得早于 `dist-1-2Δ/m`；
  反向对照 `inplace_broken`（父节点取当前值）**必须**触发违规，否则整套结果判 QUARANTINED。
- **B 层**：传播速度与逐跳增益跨 5 档规模是否稳定。
- **C 层**：无向投影上的谱维数 `d_s` 与球增长维数 `d_B` 是否给出候选的有效维数，
  并要求与**度保持重连图**显著分离（否则结论来自度分布而非局域几何）。

`d_s` 有两条独立实现：归一化拉普拉斯全谱（numpy 快路）与纯标准库的分布精确推进，
两者在测试夹具上吻合到 `1e-15`（`benchmarks/ds_known_graphs.json`）。

| 实验 | 问题 | 裁决 |
|---|---|---|
| E01 | 有限局域因果网络的传播锥、尺度稳定性、有效维数 | **rejected**（冻结判据下尺度稳定性不成立，已入否证台账） |
| E02 | 离散索网是否按 O(h²) 收敛到膜方程连续极限 | **supported**（实测阶 2.01；零模型分离 330×/1250×） |
| E03b | E03 两个残差的处置：渐近复验 + 符号计数保持零模型 | **inconclusive**（B 层全过：slope 0.0045/0.0、标定精确；但中性零模型不维持前沿 ⇒ C3/C4 无定义，拒绝把无定义折算成结论） |
| E04 | 离散索网动力学 vs **解析**连续谱（方膜本征频率、能量、简并） | **supported**（$\omega_h<\omega_c$ 于全部模态与档位；最细两档收敛阶 [2.0011, 2.0003]/[2.0082, 2.0021]；(m,n)/(n,m) 简并误差 0.0e+00；去杆 10% 使带内峰数 2→1（覆盖 97% 种子），基频下移 -0.104）|
| E07 | （探针，非协议）实测提交规则的首达律 | $t(d)=(d-1)+1/m$，$m=16/32/64/128$ 全部成立（$T=20$，线性模式）⇒ 每桶 1 hop + 亚桶偏移。它同时**否证了我对 E06 失败原因的解释**，并独立复现了 $sup\_R\approx1.22$（$v_+/v_-$ = 1.2193/1.2252/1.2225/1.2297），与 E03e 的 1.220126 同一量级 |
| E06 | 位移空间（无限格）代理能否等价于有限格动力学 | **已注册、刻意不执行**：12 个变体的代理全部给出 $v_+=v_-$（比值恰为 1.0），钳位与延迟两种解释**都被 spike 否证**（加不加 $[0,1]$ 逐行相同；换驱动只把 $0.5$ 换成 $1.0$，对称性不动）。根因是状态空间选错——模型在 (层, 位置) 上演化，位移代理强行加了真实系统没有的锥。因此**不产出回执**（明知会隔离的仪器落进台账只会伪装成"执行过"），缺陷以 `expectedFailure` 留在测试里，并由 `ci/check_e06_status.py` 双向锁住 |
| E03f | 阶梯再加一档 $m=512$：E03e 的 $sup\_R$ 平台是细化伪影，还是真的稳住 | **supported**："
| E08 | 用**亚桶首达时间**独立复测各向异性：E03f 那个 0.0 残差是收敛还是台阶量化锁死 | **supported（经 rev2 域对齐后；措辞按 §4h 新规修正）**：远场 $d\in[12,24]$ 上首达仪器给 $sup\_R(256)=1.211348$、$sup\_R(512)=1.211544$，对提交台阶值 $1.220126$ **差 0.008582**（阈 0.1；该检验只能排除 $>8.2\%$ 量级的分歧，故此处成立的是「两仪器**不矛盾**」，而非「吻合到 0.9\%」这种能力声明），自身残差 **0.000162**（阈 0.05）；$\rho=1$ 行 13 对位移**逐位相同**。⇒ **E03f 的"逐位不变"不是量化锁死**：不受半径整数化影响的独立仪器给出同一比值。"原 E08 冻结的近场窗 $d\in[2,8]$ 给 $1.092762$，与提交值差 0.127——按原规则会判 **rejected**，而那是一个由我的窗口造出的假否证（§7 已记录，数据照登不删）。**新增物理**：$sup\_R$ 随半径带变化（近场 1.09 / 全区间 1.18 / 远场 1.21），负侧每-hop 延迟随半径下降（截距 $-3.33$ vs 正侧 $-1.82$）⇒ 前沿**不是自相似的**，本仓库所有 $sup\_R$ 现一律标注为**远场**值。回执 3 张 （`evidence/ledgers/E08_summary.json`）|
| E09 | 每个前缘节点自己的 logistic（用去饱和run 实测的 $a(t)$ 驱动）能否解释 E05 留下的 1.4% | **rejected / conjecture_wrong**：16 个节点全部可用（skip 0），预测**onset** 时刻近乎完美（中位 0.0、最大 0.0078 bucket），但预测**activation** 一律偏早——正侧 0.164–0.309、抑制侧 0.520–0.941 bucket，最差 0.941406 对阈 0.164609，且 100% 的节点偏差方向相同 ⇒ **每节点独立饱和不成立，偏差来自上游削顶的网络反馈**。守卫全部实际生效：S2-d 采样漂移 0.019531 < 阈 0.082305（不是积分器分辨率造出来的），S1 闭式解对 RK4+二分达 1.3e-10。附带量到：onset→θ 延迟随距离的增速在抑制侧是自由侧的 **2.9×**（0.288 vs 0.099 bucket/hop）。回执 16 项指标 / 8 张（契约 `b00bdf00`；收敛字段语义修正前的 8 张已归档）|
| E09d | 先自纠：$L$ 的判定力在**正确**的时间分辨率（$\delta t=1/m$）下重算，两条 $\delta t$ 并列报告 | **inconclusive，但 $L$ 从「判不了」变成「判得起」**：$g=0.011514\pm0.005336$ 已分辨 ✓，可 $f=1-D/g\in[-1.739266,0.628939]$（$\Delta f=1.184>0.25$）仍横跨判决点 $0.5$——**分辨分子不等于分辨率整体**，除以 $g\approx D$ 使相对误差近似相加。反解得判定点需 $\delta t\le0.00103447$ 即 $m\ge967$（$T$ 不变，约 $4\times$ 算力），且 $L$ 的预测比值在 $m=128/256$ 间只动 $3.5\times10^{-5}$，细化不会把中心值推走。缓存与台账偏差 **0.0**（逐位相同）⇒ 分析确实建立在被判过的那份数据上。我原先**预测**换 $\delta t$ 即可判定，这个预测错了，错法已写成测试 `tests/test_e09d.py::TestDenominatorInflation`。回执 1 张（契约 `8b96a50e`，prereg `b646ab1f`，`code_fingerprint=f2d2cc7fc5bf5812`）|
| E09f | $m=512$ 收敛档：**只判仪器**，给"加分辨率能买到多少误差棒"一个实测斜率 | **supported（关于仪器）**：$\Delta f$ 由 $1.184103$（$m=256$）缩到 **$0.486002$**（$m=512$），落在冻结预测带 $[0.35,0.70]$ 内且**比线性外推 $0.592$ 还好**（每翻倍缩 $2.44\times$）；中心值只动 $3.8\times10^{-4}\le g/8=0.001439$ ⇒ "细化买误差棒、不动被测量"这条一直被外推使用的前提**第一次被实测**。$g$ 同步稳定（$0.011514\to0.011524$）。**同时暴露一条我自己写下的规则互斥**：$f$ 区间已是 $[-0.60176,0.370244]$，上界 $0.370\le0.5$ 已满足 E09d 的否证条件，但功率线 $\Delta f\le0.25$ 更严、按冻结规则本档**不得判 $L$**（PREREG 3.4），故此处只记录冲突不改写判决——见 §4m。回执 1 张（契约 `4f21fc9e`）|
| E09b | 在**远场带** $d\in[12,24]$ 上，每节点 logistic 能否解释**比值** $A$ 的饱和位移 | **inconclusive（自判效力不足）**：$B_2$ 观测 $|\Delta A|=0.011588$ 对阈 $0.04$ 通过，但**待解释效应只有 0.017755** ⇒ 阈宽于效应，该检验无法区分 $L$ 与「完全忽略饱和」的模型；无阈值的点估计给出 $f=-0.0064$，即 $L$ 对这道位移的解释量**约为零**（其预测比值距去饱和实测仅 7.4e-05：$A^{pred}=1.243232$ vs $A^{lin}_{line}=1.243306$，而饱和实测 $A=1.25482$）。$B_1$ 单线 onset 比值与全场台账 $sup\_R$ 差 0.008778（采样可迁移 ✓）；首次发射的 $B_3$ 因**跨模型锚点**与 $B_4$ 因**时间/比值单位混用**而误判 QUARANTINED，rev1 已改为同模型双对照 $B_3a/B_3b$ 与比值空间守卫——两处缺陷与原始数字全部保留在台账。回执 2 张（契约 `f5174b24`，prereg `4958b7a1`）|
| E09c | 区间传播：这套仪器**有没有能力**判定 $L$（不新增任何测量） | **inconclusive（判定为『仪器不可判定』）**：间隙 $g=0.011514\pm0.112461$ 其误差棒是效应本身的 **9.8\times** ⇒ $g$ 未被分辨，$f$ **不存在**（按 PREREG 规定不得从分不清的分母造数）；**【本行由 E09d 更正】**$\delta t=1/W$ 用错了估计器：本协议回归的是**逐子步记录**的到达时刻，量化应为 $1/m=0.0039$，不是整 bucket。$\delta t$ 改正后 $g=0.011514\pm0.005336$ **是被分辨的**（E09c 说没有），但 $f$ 的区间反而宽到 $[-1.74,0.63]$（$\pm1.18$）——除以一个小数把误差放大了；结论仍是 inconclusive，**理由换了**。另外 $\ge967$ 被我标成「bucket、对应 $T\approx2148$ 层、不可达」也是单位错误：它是子步数，即 $m\approx967$、$T=25$ 不变，代价约现有的 $4\times$，**可达**。缓存与台账一致性 $\le1.7\times10^-7$ ✓；回执记录 `code_fingerprint`，因为 `Contract.sha256(stable=True)` **故意**丢弃时间戳——修完 bug 重跑不会换新前缀 |
            "$sup\_R(512)=1.220126$（两轴逐位相同，对合差 **0.0**），与 $m=256$ 相比残差 **0.0** "
            "$\le0.05$；F0 用今天的代码重算归档档位，两个处理格**逐位复现** E03e；"
            "$\rho=1$ 行在 $m=512$ 仍是精确 $A=sup\_R=1.0$；锥序 0 违反。"
            "**但结论被我自己封顶**：相邻两档之间斜率逐位不变，而原始场仍在变——$A_0$ 移 **1.69%**、"
            "`cone_slack` 2.32%、`onset_delay_mean` 0.16% ——说明 $F_1$ 所依赖的"
            "「整数半径上的 OLS 斜率之比」已经对 $m$ 不再敏感。因此这里只许可说"
            "「**在冻结档位对上稳定**」，不许可说「已证明极限存在」。"
            "另记：第一版 F0 对标定格是**空通过**（归档矩阵里根本没有 $m=256$ 档），"
            "已改为显式 `f0_not_applicable` + 缺档记为不可验证；台账新增 `m_sensitivity` 表。"
            "回执 3 张，契约 `5fa44ecb` |
| E03d | 旋转正对照 + x↔y 对合对称（换轴代替换零点） | **rejected（口径错 `definition_wrong`）**：D1–D4 全过——同轴 $A$=1.2301/1.2252/1.2386、正交轴 $A$=**1.000000**、对合逐档镜像到小数第 6 位、跨尺度散布 0.011；但把 D1–D3 换到 $\varepsilon$-onset 支撑前沿重算，$sup\_R$=1.011/1.211/1.193（最粗档不过 1.10 阈）⇒ 结论依赖阈值族。rev8 修了我的量纲错误（速度 vs 比值），rev9 的撞墙假设**被 rev10 的重跑证伪**（$E$ 27→29 一位小数未变），真相是短窗楼梯量化：$sup\_R$ 分辨率 0.159/0.124/0.101 ⇒ 粗档无功率，但按冻结合取仍记否证，**不豁免**；功率要求写进 E03e（窗 $\ge12$ bucket）。**该否证只关于 E03d 自己的档位集合**：继任检验 E03e 在有功率的档位上判 $H_{same}$（见下一行），E03d 的裁决按冻结规则保持 rejected，不因继任改写|
| E03e | 支撑前沿各向异性 $sup\_R$ 随**数值细化**的收敛：$H_{same}$（可达性自带方向） vs $H_{\theta}$（方向只在阈值规则里） | **supported（$H_{same}$）**：$sup\_R$ 平台 = **1.220126**，两轴逐位相同（对合差 0.0），同档激活前沿 $A$=1.224138 ⇒ 相差仅 **0.33%**，故方向性不是 $\theta$ 制造的；E1 残差 2.52%、E2 残差 0.0、E5 精确（$\rho$=1 时 $A$ 与 $sup\_R$ 均 =1.000000）、E6 锥序违反 0；噪声底板实测 $J_A=J_{sup\_R}=0.0$（4 个独立实现全同）⇒ 阶梯摆动是**确定性的 $m$ 依赖**而非抽样噪声，所以「平台」只意味着「在冻结残差对 128→256 下一致」，**不**等于已到达渐近值。第一次执行（对 64→128）判 **QUARANTINED**（$A$ 动了 2.71% > 2% 阈），rev2 加长阶梯至 256 后重判；被取代的 12 张回执连同 MANIFEST 归档在 `evidence/receipts/superseded/b76e7b22/` |
| E05 | 摘掉自饱和 $(1-x_v)$ 后的**线性极限**能否复现实测 onset 前沿（$sup\_R$ 是可导出量还是裸测量） | **supported**：在已归档档 $m=256$ 上**逐位复现**（$v_+$ 0.88433 / $v_-$ 0.724786 / $sup\_R$ 1.220126，$\Delta=0.0$，容差 $2\delta_v=0.1646$）；同一规则下**激活**前沿却不复现（$A^{lin}=1.206383$ vs 实测 1.224138，差 1.4%）⇒ 饱和只作用于 $\theta$ 家族，onset 家族纯粹是线性加权可达性；T1 证书为 Kronecker 恒等（残差 **0.0**）+ 迹矩 $\mathrm{tr}(P^k)$（相对差 $3.3\times10^{-16}$）——**不是**本征值比较：$\kappa(V)\approx2.5\times10^6\sim1.7\times10^8$，原本的 $10^{-9}$ 绝对预算比稠密特征值能达到的精度紧三个数量级，rev2 换了仪器而主张一字未改。回执 5 张（契约 `8558bb1c`；上一版 `8177add5` 已连同 MANIFEST 归档，判定相同）|
| E03 | 植入方向性(ρ)的因果传播：有效速度、各向异性、锥界、上游泄漏 | **rejected**（A 层 7/7 全过、标定控制精确给 A=1.0000；但持续前沿幅值随尺度漂移，B 层未过；C3 未与度分布解耦） |

三条实验的预注册都记录了自己的修订：E01 把收敛主指标从"末端振幅"改成"暂态到达时间"
（显式 Euler 的不动点与步长无关，用它做收敛判据等于自证通过）；E02 修正了 1D/2D 的参数化
不变量并改用四次型载荷（均布/线性载荷超收敛到机器精度，测不出阶）；E03 的标定控制
（各向同性必须给 A=1）先否掉了节点数反推 extent 与 MIC 环面两种设计，才把范围收窄到
`lat_open_d1`——**这些都是在跑正式矩阵之前发生的，且逐条写进了预注册**。

## 程序总况

一页纸的协议一览、证据链形状、负结果台账内容与当前在跑的协议：`reports/PROGRAM_STATUS.md`

**接手这份工作请先读 `reports/AGENT_HANDOFF.md`**：现状、本环境的硬约束（只通 api.github.com、后台进程会被回收、内存 $\Theta(m\times n)$）、我踩过的坑与守卫测试、以及按价值排序的后续规划（P0 让 $m\ge967$ 跑得起来 + 逐位等价性门槛；P1 把"功效阈吞掉结论"做成通用守卫；P2 用已缓存的驱动序列做 $\theta$ 稳健性，零算力）。
（其数字全部现取于 `evidence/ledgers/`，与磁盘不符时以磁盘为准）。

## 正式回执索引

每条回执对应一格：契约哈希、文件 SHA-256、裁决、逐度量判定与冻结阈值锚点，
全部由磁盘上的回执推导（`evidence/ledgers/E0*_receipt_index.json`），并已复核 schema 与契约哈希。

## 复现

```bash
python -m unittest discover -s tests -v               # 842 项，含反向对照（1 个预期失败：E06 代理的已知缺陷）
python -m experiments.E01.run_e01 --mode quick        # 小矩阵，不落回执
python -m experiments.E01.run_e01 --mode full         # 全矩阵 + 回执 + 报告
python -m experiments.E02.run_e02 --mode full         # E02：离散索网 ↔ 膜极限
python -m experiments.E03.run_e03 --mode full         # E03：方向性因果传播
python -m experiments.E03b.run_e03b --mode full        # E03b：渐近复验 + 中性零模型
python -m experiments.E03c.run_e03c --mode full        # E03c：双重差分归因（局部/中程零模型）
python -m experiments.E03d.run_e03d --mode full        # E03d：旋转正对照 + x↔y 对合（rev11；D5 见 §rev10 的量化分析）
python -m experiments.E04.run_e04 --mode full          # E04：索网动力学 vs 解析连续谱三面夹
python -m experiments.E05.run_e05 --mode quick          # E05 T1 算子证书（Kronecker + 迹矩）
python -m experiments.E03f.run_e03f --mode quick        # E03f 估计器精确性闸门
python -u experiments/E07/probe_delay.py                # 首达律 t(d)=(d-1)+1/m
python3 ci/check_e06_status.py                          # 断言 E06 仍未执行
python3 ci/check_cross_protocol.py                      # 223 项跨工件一致性
python3 ci/check_power_coherence.py --check            # 功效线/判决点自洽（报告 reports/power_coherence.md）
python3 ci/check_hist_equivalence.py --m 128         # 历史环形缓冲 vs 已入库的 m=128 缓存（逐位）
python3 ci/check_hist_equivalence.py --m 512         # 同上，m=512（27 层，约 16 min）
python3 ci/probe_hist_memory.py                     # 单层时间/峰值 RSS 三档（128/512/1024）
python3 -m experiments.E09g.run_e09g --mode quick   # E09g：θ 网格与三道门（不跑格网）
python3 -m experiments.E09g.run_e09g --mode full     # E09g：跨 θ 重测 A，出回执与台账（格网层已缓存）
python3 -m experiments.E09g.run_e09g --mode lattice --seconds 240   # 付格网层：sat/lin × θ=0.25/0.75
python3 -m experiments.E09e.run_e09e --mode shard --tag committed1024 --seconds 240   # m=1024 分片（约 33 min，可续跑）
python3 -m experiments.E09e.run_e09e --mode shard --tag linear1024 --seconds 240      # 同上，去饱和侧
python3 -m experiments.E09e.run_e09e --mode assemble                # 出 m=1024 判决与回执（读缓存，不重算）
python3 -m experiments.E10a.run_e10a --mode quick   # E10a：两套 sup_R 估计器对账（零仿真，秒级）
python3 -m experiments.E10a.run_e10a                # 同上，出回执与台账
python3 -m experiments.E10b.run_e10b --mode quick   # E10b：把细格到达按 1/m 取整能否复现 E03f 的驻留（零仿真）
python3 -m experiments.E10b.run_e10b                # 同上，出回执与台账（判决 FAIL，反例已登记）
python3 -m experiments.E10c.run_e10c --mode quick   # E10c：台阶仪器的 sup_R 能否由 E08 到达时间复算（零仿真）
python3 -m experiments.E10c.run_e10c                # 同上，出回执与台账（判决 PASS，偏差 0.000000）
python3 -m experiments.E10d.run_e10d --measure 16   # E10d：按 E08 的方式测一档到达时间（半径上界 24，勿吃默认值 8）
python3 -m experiments.E10d.run_e10d --mode quick   # E10d：sup_R 的闭式＝整数跳点权重比（六档，判决 FAIL）
python3 -m experiments.E10d.run_e10d                # 同上，出回执与台账
python3 -m experiments.E10e.run_e10e --mode quick   # E10e：六档两个速度，比值驻留是抵消还是量化（零仿真）
python3 -m experiments.E10e.run_e10e                # 同上，出回执与台账（判决 FAIL，猜想被否）
python3 -m experiments.E11.run_e11                # E11：到达时间反演 vs band 拟合，量同一个速度（零仿真；判决 FAIL）
python3 -m experiments.E12.run_e12                # E12：每跳延迟 Δ(d) 与平台，band 速度是窗口平均（零仿真；判决 PASS）
python3 -m experiments.E13.run_e13                # E13：前缘天花板 x*=1-lam/(wS) 的实测对账（四格约 45 s；判决 FAIL，成因是准入窗口）
python3 -m experiments.E13b.run_e13b              # E13b：准入改成"壳层自停 1e-9"，判了 8 层、判不出负侧（INCONCLUSIVE）
python3 -m experiments.E13c.run_e13c              # E13c：准入门槛从主张里推出（SETTLE=TOL），29 层准入、28 层对上、C2 第 1 层例外（FAIL）
python3 -m experiments.E13d.run_e13d              # E13d：把适用域冻结成 d>=2，再用四个没跑过的 (rho, lam) 去问——41 层 40 层对上，C4 负侧第 11 层是"前缘未到"（FAIL）
python3 -m experiments.E13e.run_e13e             # E13e：准入改成"前缘到了没有"（onset 测得）+ K 扫描必须不变——53 层全对上，含 rho=0.05/0.90 两个新格（PASS，条件式）
python3 -m experiments.E13f.run_e13f             # E13f：天花板的"接近速率"是不是延迟方程的根（3.93 而非 6.30）——桶末包络是阶梯，仪表资格先判不合格（FAIL/tool_wrong，读数作废；速率需子步探针）
python3 -m experiments.E13g.run_e13g             # E13g：同一个根，换单点逐子步——速率是从 0.7 铺到 7.7 的坡度，3.93 只是它经过的一层（FAIL/conjecture_wrong，64 个节点 61 个超 2%）
python3 -m experiments.E14.run_e14              # E14：一维链上的梯度控制——冻结的窗口预言被否证，但读数指向 b_d 而非 κ；仪器控制把假设写进了仪器（FAIL/tool_wrong，读数作废）
python3 -m experiments.E14b.run_e14b             # E14b：T 由覆盖规则定、b_d 先算后跑——被驱动节点读到的是自己的松弛系数 b_d（最差 7.2%），2% 架在 κ 上的刀按构造不可能通过（PASS/supported）
python3 -m experiments.E15.run_e15                # E15：两个父、一条回边——尾部读数跟谁走（四主张 PASS，三格，无回执）
python3 -m experiments.E16.run_e16 --predict-only  # E16：判别式做成三个纯函数，先只算预言（不碰模型）
python3 -m experiments.E16.run_e16                # E16：四个种子族 74 图，量判别式自己声明的失效边界（~55 s；判决 FAIL）
python3 -m experiments.E16b.run_e16b              # E16b：深窗仪器、换新种子复验——F1/F2/F4 站住，F3/F5/F6 塌（~28 s；判决 FAIL）
python3 -m experiments.E17.run_e17               # E17：塌缩读数归谁所有——环的值也是某个节点的 b，读数+b 不含环信息（~32 s；判决 FAIL）
python3 -m experiments.E18.run_e18               # E18：换观测量——推一下稳态看谁动，DAG 假阳 0.000（~90 s；判决 FAIL，原因是标签）
python3 -m experiments.E18b.run_e18b             # E18b：同一台门，推动幅度 5%→50%→500%，检出率一位小数不变（~273 s；判决 FAIL）
python3 -m experiments.E19.run_e19               # E19：3 规模 × 4 环长、标签按构造给出，假阳 0.000 / 植入回路 60/60（~38 min；判决 PASS）
python3 -m experiments.E20.run_e20               # E20：随机子集探测的命中公式，推 57%–98% 的节点才到 0.95（~21 min；判决 FAIL，Q5 上界一格越界）
python3 -m experiments.E21.run_e21               # E21：幅度里的方向与序（再分析 E19，不新积分；判决 FAIL，T3 规则设计错误）
python3 -m experiments.E21.posthoc_order         # E21 事后：按幅度排序重建环序，216/225 用例正确（非预注册）
python3 -m experiments.E22.run_e22               # E22：出样族（LxL 环面网格，L-1 条互不相交的 L-环）——有无/序站住，环长的"划分"读法塌（~169 s；判决 FAIL）
python3 -m experiments.E22.posthoc_blocks        # E22 事后：三种环长读法一起报——划分 3/12、众数块 12/12、最大块 12/12（非预注册）
python3 -m experiments.E23.run_e23               # E23：环长互不相等的环串联——逐段环长 40/40 读对，而"划分必须不成立"的负向预言被推翻（~54 s；判决 FAIL）
python3 -m experiments.E24.run_e24               # E24：出边分岔 × 工作点 2×2——孔洞只在有出边的格子里出现，两个预测都塌（~101 s；判决 FAIL）
python3 -m experiments.E24b.run_e24b             # E24b：把工作点真的拉下来（λ×2），缺失的对一处不剩（~36 s；判决 PASS，余量薄）
python3 -m experiments.E25.run_e25               # E25：工作点四档扫描（λ×1/1.5/2/3）——96/96 段全对，而"缺失对随 x* 掉到零"的曲线不存在（~157 s；判决 FAIL）
python3 -m experiments.E26.run_e26               # E26：两条环共用一个枢纽——块并成 k1+k2-1、判据失效方式与预注册一字不差（~9 s；判决 PASS）
python3 -m experiments.E27.run_e27               # E27：读数的价格——全额 n-1 次逐段环长全对、半额就读小 12/12；m=3 只有 7/12 判出有环（~53 s；判决 FAIL）
python3 -m experiments.E28.run_e28               # E28：存在性值多少次推动——中位 3 次、范围 2–5，与环大小和规模都无关；孪生 2400/2400 不误报（~2 s；判决 PASS）
python3 -m experiments.E29.run_e29               # E29：把尺换粗（ε=0.2、θ=10%）——整轮归零，判据只能读到"变了一点点"（~107 s；判决 FAIL）
python3 -m experiments.E29b.run_e29b             # E29b：只换族（环点散落 + 噪声边）——存在性 24/24，环长塌成 4/24：读的是闭环闭包（~100 s；判决 FAIL）
python3 -m experiments.E30.run_e30               # E30：给读数加逐条噪声——存在性 36/36 六档不变，孪生误报 p=1% 就 57%、p=20% 到 100%：判据不再区分"有环"与"有噪声"（~128 s；判决 FAIL）
python3 -m experiments.E31.run_e31               # E31：把噪声改成按行相关（丢行 / 错行）——丢行 4824 复本零误报、存在性 q=0.2 仍 36/36；错行 q=1% 只 6.0%（独立噪声是 57%）；环长等式两臂都 0/12（~131 s；判决 FAIL）
python3 -m experiments.E32.run_e32               # E32：第三种相关失败——方向翻转（真边记反）——单条翻转 64.8% 就在无环图上造出环，而单条凭空加边也 56.9%（我赌 ≤30%）；环族单翻转 100% 仍"有环"（~152 s；判决 FAIL）
python3 -m experiments.E33.run_e33               # E33：把误报拆成"恰好 k 条假边 + 漏检率 d"——k=1/2/3 是 56.6/81.6/92.1%，逐格对上并集律 1-(1-0.566)^k；漏检只值 3.1 pp（我赌 ≥10 pp）（~50 s；判决 FAIL）
python3 -m experiments.E35.run_e35               # E35：误报率能不能在跑之前算出来——零自由参数的闭式 c/N 复现 56.35%（模型 56.71%）、并外推 k=2/3 到 0.85/0.55 pp；但把比例反解回"几条假边"，最坏一格误差 1.24 条（我赌 ≤0.90）（~56 s；判决 FAIL）
python3 -c "from experiments.E22.decide import decide; print(decide({\"0\":[1,2],\"1\":[0,2],\"2\":[0,1]}, 3))"  # 第三方入口：只吃影响矩阵
python3 -m experiments.E13.probe_front_profile --T 12 --m 64   # E13 探针：每层峰值/种子（不出回执，不主张任何事）
python3 ci/check_support_numbers.py              # 机器核验：文档表格里的每个 sup_R/速度/整数比/天花板都必须是算出来的
python -m experiments.E05.run_e05 --mode full           # E05：线性极限复现 onset 前沿（~25 min，含 T1 谱证书）
python -m experiments.E05.run_e05 --mode assemble       # 用缓存重判定 + 落回执
python -m experiments.E05.run_e05 --mode quick          # 只跑 T1 证书（CI 用，破坏即非零退出）
# E03e 的处理格每档 ~2-12 min CPU（m 线性），runner 支持逐档合并落盘、最后汇总：
python -m experiments.E03e.run_e03e --mode cell --cell 25,0,0.35   # 处理格（轴 0）
python -m experiments.E03e.run_e03e --mode cell --cell 25,1,0.35   # 处理格（轴 1，与上一格互为对合）
python -m experiments.E03e.run_e03e --mode cell --cell 12,0,1.0    # ρ=1 精确性行
python -m experiments.E03e.run_e03e --mode assemble                # 判定 + 回执 + 报告
python -m toe_cx.gatekeeper --self-test               # 检查器自检（必须能拒绝坏输入）
python -m toe_cx.gatekeeper --dir evidence/receipts   # 五维验收闸，RED 即拦截
```

Python ≥ 3.10，核心零第三方依赖；`numpy` 用于谱/稠密求解（缺失时退回标准库路径），
`scipy` 仅用于 E02 的 2D 参考解（缺失时该通道 INCONCLUSIVE，不静默通过）。
D3 为可选域后端（scipy / mujoco），不参与核心裁决。

## 成文结果：论文 08

`papers/paper08/` 是 `E18`–`E30` 这条证据线的成文结果，一篇**方法／协议论文**（不是理论物理论文），
成稿 `08_从干预响应矩阵读出因果环.docx`（13 页、7 图 7 表），源 `paper08.md`，图与 receipt 在 `figs/`，
全部数字由 `extract_data.py` 从台账重算（无手写数）。四句话：
- **有没有回路**：2–5 次推动判出（E28 中位 3、最大 5；六族 92/92 张有环图全判出，87 张无环孪生 0 误报）。
- **回路多长**：满额 `n−1` 次推动；块大小 = 环长当且仅当该环的闭包等于环节点集本身（E23/E25 136/136 段、E26 `k1+k2−1` 12/12、E29b 4/24、E24/E25 孔洞尾巴）。
- **次序**分三档：方向站得住（E21 225/225），环序可用（E22 11/12；E21 事后非预注册 216/225），预注册的完整次序重建没做成（E21 T3）。
- **失效边界**：E29 把尺换粗（ε=0.20、θ=10%）整轮归零——尺的问题，不是判据的问题；E30 给读数加噪，p=1% 时 24 张无环图 57% 被读成有环，而存在性六档全 36/36——不是变瞎，是变成"永远说有环"（正文 §7.1）。

八轮预注册实验两 PASS（E26、E28）六 FAIL，失败原因与两次公开撤回都写在正文与 `reports/E2*_receipts.md` 里；
本仓不因论文需要而改任何判据、阈值或断言。

论文留下的那条"抗噪性尚未测量"已在 E30 里填了第一笔（见 §4ax）：逐条噪声下，$p=1\%$ 时 24 张无环孪生
有 57% 被读成有环，而存在性一档没掉——**判据不是变瞎，是变成"永远说有环"**。真数据上用它必须先带零模型基线。

E31（见 §4ay）把 E30 自己写下的那条适用条件做成实验——**按行相关**的噪声，两个方向：

- **丢行**（整行读丢，只能删边）：4824 个复本**零误报**，存在性到 $q=0.20$ 仍 36/36（冗余旁路替它挡漏检）。
- **错行**（整行挂错源点，会挪边）：$q=1\%$ 时孪生误报只有 **6.0%**，$q=20\%$ 才 62.5%——比独立噪声的 57%/100% 慢一个量级。
- 唯一在两个方向上都立刻碎的仍是**环长乘性等式**（$q=1\%$ 时族 A 0/12）。
- 于是"零模型基线"必须**按噪声方向配**：同是 1% 损坏，本底是 57% / 0 / 6% 三种，跨方向搬会错判。

E32（见 §4az）补第三种相关失败——**方向翻转**（真边 $u\to v$ 记成 $v\to u$），用最小剂量问"一条够不够"：

- **一条翻转**在无环孪生上造出环的比例 **64.8%**（622/960）；**一条凭空加边**是 **56.9%**（546/960）——
  我预注册赌加边 $\le30\%$，错了。分界线不是"翻转 vs 加边"，而是"有没有产生**后向边**"：
  这些族真边只朝前指，补集里约一半本身就后向。
- 环族上单条翻转 **100%** 仍判"有环"（480/480 与 960/960）：闭包里别的回路立刻顶上。
- 剂量线：孪生误报 $f=0$ / 0.5% / 1% / 2% / 5% → **0 / 23.1 / 31.8 / 49.9 / 92.9 %**，环族存在性五档全 36/36。

E33（见 §4ba）把误报拆开——**恰好 $k$ 条假边**与**漏检率 $d$** 各自独立设定，4×4 表、每格 960 复本：

- 假边是**并集**不是叠加：$k=1,2,3$ 实测 **56.6 / 81.6 / 92.1 %**，逐格对上 $1-(1-0.566)^k$（81.1 / 91.8）。
- **漏检几乎不管用**：固定 $k=1$，$d=5\%$ 只把误报压低 **3.1 pp**（我赌 ≥10 pp，FAIL）——删真边拆不掉归路，图太密（$m$ 均值 79.1）。
- E30 那个 57% 有解（事后）：每图期望 1.32 条假边，按逐图 $K\sim\mathrm{Bin}(132,1\%)$ 平均并集律得 **52.7%**，实测 57.0%。

E35（见 §4bb）换个方向：**不跑就把误报率算出来**。无环图上"加 $u\to v$ 造环"等价于"图里已有 $v\rightsquigarrow u$ 的路"，
数这种有序对的占比 $c/N$ 就得到零自由参数的闭式 $P_k=1-\binom{N-c}{k}/\binom{N}{k}$：

- $c/N$ 的族均 **0.567**（逐图 0.333–0.835），$k=1$ 实测 **56.35%**，模型 **56.71%**（差 0.36 pp）——那个 0.566 是**算得出来的**。
- 同一条闭式外推 $k=2,3$：预测 80.09 / 90.39%，实测 **80.94 / 90.94%**（差 0.85 / 0.55 pp），**没有喂过任何数据**。
- 逐图秩相关 $\rho=0.801$：误报的**大小**由 $c/N$ 决定，不是判据的笼统脾气。
- 两条 FAIL：$k\ge2$ 上"不放回"修正反而比并集律差 0.24 pp（假边自环的漏项抵消了并集的高估）；把比例**反解**回假边条数，均值 0.318 过线但最坏一格 1.24（$r\to1$ 时 $\hat k$ 的一倍标准差就 0.87——阈值没先估分辨率，设计错）。

E36（见 §4bd）把这两条 FAIL 拆成两件可判的事：**漏掉的那条通道有多大**、**分辨率能不能买**。

- 漏掉的通道是"假边自己拼环"，最小的那一支由**反向对**数 $q$ 算：缺口 $\approx q\binom{N-2}{k-2}/\binom{N}{k}$。
  $k=3$ 上预测 0.0114、实测 **0.0115（差 $1\times10^{-5}$）**；$k=2$ 上算小了 2.7 倍（更长假环没算），$k=4$ 上算大了 15%。
- 补上缺口后 $k=4$ 误差从 **2.32 pp** 降到 **0.03 pp**（并集律在 2.58 pp）：E35 的 W3 FAIL 应读作"闭式漏了一项"，不是"闭式不如并集"。
- **$k\ge5$ 出现封顶**：纯噪声环不能超过"抽不到 c 边"的概率 $(1-c/N)^k$——$k=5$ 实测 1.56% 正压在上限 1.52% 上，于是"饱和"不是必然（W3 预注册 FAIL：$k=5$ 池化 0.9865 $<0.995$）。
- **分辨率买得回来**：三格各 10 批 × 300 复本，$\hat k$ 的 sd 0.209/0.173/0.054 对公式 0.241/0.149/0.072（比值 0.87/1.16/0.76），平均误差 **0.196**、最大 **0.675**——同样的格，E35 在 40 复本上是 1.24。W4 预注册 PASS。

E38（见 §4be）把 E36 留下的 $k=2$ 缺口（实测 1.04% 对反向对闭式 0.38%，算小 2.7 倍）查到底了，**判决 PASS**：

- **被当成"无噪声基准"的 $M$ 不是 DAG**：24 张图每张恰好带 $n-1$ 个自环（14 节点 13 个、16 节点 15 个，无一例外），
  `decide()` 在 `_adjacency` 里把自环剥掉，所以判决从不显示它们；剥掉后 24/24 无环。
- **"纯噪声环"不是环，是链**：两条假边共用节点 $y\to z$、$z\to x$，再由底图里一条路 $x\Rightarrow y$ 接上（$x=y$ 即反向对）；
  三边以上的纯假环在 DAG 上不存在。冻结预测 $(S+q)/\binom{N}{2}$：$k=2$ 预测 **0.01317**、实测 **0.01502**（差 0.00184，阈 0.004），
  逐图 Spearman **0.882**；比反向对闭式高 3.94 倍——E36 那句"更长的假环没算"其实是"链没算"。
- **逐对核验**：316 个共用节点的非边组合里，被公式计数的 104 对**全部**真的造出环，未被计数的造环反例 **0** 个。
- **纯份额峰在 $k=3$**（0.0150 → **0.0188** → 0.0153 → 0.0135）：链对随 $k$ 变多，而"抽到的 $k$ 条边全不在 c 集"的概率按 $(1-c/N)^k$ 掉，交点落在 $k=3$。

## 成文结果：论文 09

`papers/paper09/` 是 `E30`–`E35` 这条抗噪证据线的成文结果，同属**方法／协议论文**，
成稿 `09_噪声下的因果环判读.docx`（11 页、7 图 5 表），源 `paper09.md`，图与 receipt 在 `papers/paper09/figs/`，
全部数字由 `papers/paper09/extract_data.py` 从台账重算（无手写数）。三句话：

- **它怎么坏**：不是变瞎，是**永远说有环**——$p=1\%$ 时无环孪生 57.0% 被读成有环，$p=20\%$ 100%，而有环图六档全 36/36。
- **为什么这样坏**：一条假边撞上一条已有的路就闭出环，而判据"有环即止"，所以是**并集**不是叠加（$k=1,2,3$ → 56.6/81.6/92.1%）。
- **能算**：$P_k=1-\binom{N-c}{k}/\binom{N}{k}$，零自由参数；族均 56.71% 对实测 56.35%，$k=2,3$ 未喂数据也差不到 1 pp；逐图 $\rho=0.801$。
  反解 $\hat k$ 有下限：$r\to1$ 时一倍标准差 0.87 条，比预注册阈值 0.90 还粗。

五轮预注册（E30/E31/E32/E33/E35）全部 FAIL，失败原因、自我披露与"不声称"逐条写在 `papers/paper09/README.md` 与正文 §9；
本仓不因论文需要而改任何阈值、判决点或断言。论文 08 §7.1 留下的"噪声下会怎样"由这一篇接管，论文 08 不再自行扩写。

## 已知的自我约束

1. 空图、打乱链接、度保持重连是**强制对照**，缺失即不予通过。
2. 负结果与 PASS 同等入台账；`FALSIFIED_CLAIMS/` 不允许删除历史条目，修订只能新增版本。
3. 收敛判据用的是暂态到达时间，不是末端振幅——显式 Euler 的不动点与步长无关，
   用振幅做收敛检验等于自证通过（预注册 rev 2 记录了这个纠正过程）。
4. 词面相似不构成接口：`rank(B)` 不是规范代数，层级重采样不是 RG，
   `d_s` 接近 2 不是"时空涌现"。适配器只报数量与残差，不做命名升级。

## 许可

MIT（见 `LICENSE`）；上游模块归属与引用边界见 `NOTICE.md`。
