# E03c 预注册 · 用「维持前沿的中性别零模型」做双重差分，检验方向性是否来自长程排列

**状态**：本文件在任何 E03c 被裁决单元格执行之前写定并冻结（SHA-256 进契约）。
**上游**：E03（`rejected`，残差 R1/R2）→ E03b（`inconclusive`：新零模型中立但**不维持前沿**，
A 在其上无定义）。E03/E03b 的回执与台账一律不改写（append-only）。
**本代只做一件事**：把"C3 解耦"从**单点比值比较**升级为**双重差分（DiD）**，并先把零模型的
可测性与自身偏置设成门槛，避免拿一个坏掉的零点去下结论。

## 0. 为什么要 DiD（这是本代的定义性改动）

E03/E03b 的 C3 比较的是「同一 ρ 下模型与零模型的 A 之差」。这有一个隐藏前提：
**零模型上的估计量没有偏置**。探测数据直接否掉这个前提：

| 构型 | A(ρ=1.0) |
|---|---|
| 开边界格网（模型） | 1.0000（标定精确） |
| 局部符号保持重连 fr=0.05 | 1.1170（T=24）/ 0.9377（T=32） |

不规则图上 A 天然偏离 1（阈值前沿在局域度扰动下的响应不同）。因此单点差
`A_null(0.35) − A_model(0.35)` 混进了**估计量偏置**。DiD 把偏置减掉：

    ΔA_model = A_model(0.35) − A_model(1.0)
    ΔA_null  = A_null (0.35) − A_null (1.0)
    R        = |ΔA_null| / |ΔA_model|

判读（先冻结）：R ≤ 0.5 ⇒ 植入方向性的响应主要来自**长程几何排列**（打乱排列后响应塌陷）；
R ≥ 1.0 ⇒ 响应在保持度序列与符号计数的乱序介质里同样出现甚至更强 ⇒
**不能归因于排列**，E03 当年那句「方向性被度/边剖面混淆」的怀疑在更强零点上也成立。

## 1. 零模型（E03c 专用，已实现于 `graphfamilies.local_sign_preserving_rewire`）

同时满足三条（每条都在回执里留字段，不靠命名保证）：

1. **度序列不变**、**杆数不变**、**边位移符号计数不变**（`{dx<0, dx=0, dx>0}` 逐类相等；
   实现内有 `assert`，失败即抛错，不允许静默通过）；
2. **仅局部位移**：新杆的空间位移 ≤ `r * h`，r 是本代的显式实验因子（r=1 局部 / r=3 中程）；
   非周期图必须用**裸距离**而不是环最短距离（rev1 修掉的缺陷，测试锁住）；
3. **维持可测持续前沿**：$v_+ > 0$ 且 $v_- > 0$（A9），否则该档记 `NOT_GRADED`，
   **不得**折算成"解耦成立"或"解耦失败"——这正是 E03b 栽过的坑。

`swap_fraction` 取 **0.2**，位移半径取 **r ∈ {1, 3} 个格点**（`radius = r * h`），T 取 **{24, 32}**，
每个零模型配置 **seeds = 12**。

### rev1 修订（先于执行；由本代自测抓到的两个缺陷逼出）

1. **局部位移的单位之前是环形距离**：开放格网（`period=None`）里用环最短距离判定位移，
   让跨 39 格的长杆被当成"局部"（`tests/test_did.py::test_locality_radius_respected` 直接失败）。
   已改为：仅当图确有周期时才用环形距离。修正后最长杆 = 1.0 ≤ 半径界。
2. **只改半径还不够，必须把半径变成被设计的维度**：若零模型只在 1 格内重排，它几乎等于模型本身，
   此时 R≈1 只能读成"**局部结构已足够产生该响应**"，**不能**读成"长程排列无关"。
   因此本代同时跑 r=1（局部）与 r=3（中程），并加解读护栏：
   - 只有当 **r=3 档给出与 r=1 一致的方向**时，才允许命名结论；
   - 两档方向不一致（一个 dependent 一个 independent）→ 强制 `INCONCLUSIVE`，
     报告写"响应由局部与中程结构共同携带，本代尺寸不足以分离"；
   - `R ≈ 1 且 12 个种子的 ΔA 窄于噪声`时，必须显式说明"零模型与模型几乎同构"的限度。
3. seeds 定为 12：预算封顶（400+ 次级联）。CI 变宽是**先声明的代价**，不允许因为区间变宽就临时加种子。

## 2. 模型、参数、窗与阶梯（与 E03b 完全一致，便于跨代对照）

$\dot x_v=-\lambda x_v+(1-x_v)\sum_{u\in Pa(v)} w_{uv}x_u(t-\Delta)$，
λ=0.05、w=0.9、θ=0.5、ε_on=1e-6、Δ=1、ρ∈{1.0, 0.35}、注入 x_src≡1；
$E=2\lceil1.25T\rceil+1$；拟合窗 $[0.45,0.9]\,t_{end}$（绝对量，单位换算见 E03b 教训）；
$m_{substeps}\in\{8,16,32,64\}$，主值 m=32；**seeds=30**（零模型与随机族），模型为确定性单种子。

## 3. 判据

### E03c-A 前提（任一不过 → QUARANTINED 或该档 NOT_GRADED，不得进入 C 的比值）
- A1/A2/A5/A6：沿用 E03/E03b（锥不被越界、上游零泄漏、反向对照开火、收敛阶梯 + 确定性重放差为 0）。
- A3 标定：`MODEL A(ρ=1.0) − 1 ≤ 0.05` 于 T=24/32（E03b 已达 0.0，此处复验）。
- **A9 零模型可测性（新）**：每个 (T, fr) 档，30 个种子中 ≥ 80% 满足 $v_+>0 \wedge v_->0$；
  未达标档位记 `NOT_GRADED` 并从 R 的分母/分子中**同时**剔除（成对剔除，禁止只剔一边）。
- **A10 零点偏置上限（新）**：$|A_{null}(\rho=1) - 1| \le 0.20$（中位数）。超过说明 DiD 的
  偏置消除假设本身不成立 → 该档 C 判 `INCONCLUSIVE` 并报 `null_bias`，不得继续解读 R。
- A11 保守性：`census_drift(local) == 0` 且 `degseq_invariant == True` 且 `nonisomorphic == True`。

### E03c-B 稳健性（只裁决可测档）
- B1 模型 ΔA 的跨档散布 ≤ 0.35（T=24 vs 32，仅两档故放宽为"同号且比值 ∈[0.6,1.7]"）；
- B2 种子散布：`S(A_null(0.35))`（30 种子）≤ 0.5，且 Bootstrap 95% CI 不含 0（对 ΔA_null）；
- B3 支撑前沿并列报告（`v_plus_support/v_minus_support`），不参与裁决，只用于判断
  「持续前沿的结论是否是阈值选择的产物」。

### E03c-C 归因
- C1 符号一致：`ΔA_null` 与 `ΔA_model` 同号（否则报 `definition_wrong`：零点在反向漂移）。
- C2 **归因判定（本代主结论）**：取可测且满足 A10 的档，$R \le 0.5$ → `arrangement-dependent`；
  $R \ge 1.0$ → `arrangement-independent`（方向性响应不能归因长程排列）；
  0.5 < R < 1.0 → `INCONCLUSIVE`（介于两可，禁止四舍五入选边）。
- C3 报告 R 的种子自助分布（30 个 R 值的中位数与 CI），并逐档列出 `A_null(1)`、`A_null(.35)`、
  `ΔA_null`、`ΔA_model`、`R`，任何一个数都能从回执反推。

### 总评
- supported：全部门槛过 且 C2 落在任一明确侧（dependent 或 independent）。
- rejected/inconclusive：C2 落中间带、A9/A10 剔除后无可测档、或 C1 符号不一致。
- quarantined：A1/A2/A3/A5/A6/A11 任一失败。
- 等级上限 `E4_local_numeric`；即便 `arrangement-independent` 也只否定"归因于排列"，
  不宣称任何 TOE 结论。

## 4. 停止线

1. A9 剔完所有档 → 直接 INCONCLUSIVE，并写"零模型无法同时满足中立性与可测性"，
   **禁止**改用非保持符号计数的零点凑数据（那是回到 E03 已否掉的旧锚点）。
2. A10 不过 → 该档作废，不得用减小 fr 到"看起来偏置小"为止（fr 已冻结为 {0.05,0.2}）。
3. R 落在 (0.5, 1.0) → 报 INCONCLUSIVE，不允许追加 fr 直到 R 越界。
4. 阈值、T、fr、seeds、窗全部先冻结；后续只能新增 rev 与新实验号，不改写本节结论。

## 5. 产物

`experiments/E03c/{PREREGISTRATION.md,contract.json}`、`evidence/receipts/<sha8>_E03c-*.json`(+sidecar)、
`data/derived/E03c_cells.json`、`evidence/ledgers/E03c_summary.json`、
`reports/E03c_report.md`、`reports/E03c_receipts.md`。
复核：`python ci/verify_receipts.py --dir evidence/receipts`、
`python -m toe_cx.gatekeeper --dir evidence/receipts`、
`python ci/make_receipt_index.py --experiment E03c`。

---

## 7. 执行后记录（只记账，不改 §3 的任何判据）

- 契约 SHA-256：`e9cfc42dfaa2e38b…` · 预注册 SHA-256：`19d64ecac9f9cdb4…`
- A 层：PASS（标定偏差 `{'24': 0.0, '32': 0.0}`，
  重放差 0.0，收敛阶梯通过，锥/上游全零）
- 每档 DiD：
  - `T24|fr0.2@r1`：可测率=1.0，A_null(ρ=1) 偏置=True，dA_model=0.406452，dA_null=0.424707，R=1.0449，落点=arrangement-independent
  - `T24|fr0.2@r3`：可测率=0.9167，A_null(ρ=1) 偏置=False，dA_model=0.406452，dA_null=0.094318，R=None，落点=None，A10 not met: estimator bias on the null exceeds the limit, DiD premise void
  - `T32|fr0.2@r1`：可测率=1.0，A_null(ρ=1) 偏置=True，dA_model=0.487245，dA_null=0.422926，R=0.868，落点=band
  - `T32|fr0.2@r3`：可测率=0.8333，A_null(ρ=1) 偏置=False，dA_model=0.487245，dA_null=-0.122425，R=None，落点=None，A10 not met: estimator bias on the null exceeds the limit, DiD premise void
- R 中位 **0.9565**，两档判定一致：False → **C 层 INCONCLUSIVE**，
  总裁决 **INCONCLUSIVE / inconclusive**。
- 按停止线 3：R 落在 (0.5, 1.0) 且 r=1 两档分别给出 `arrangement-independent` 与 `band` 时，
  **不选边、不追加 swap_fraction、不动 R 的分带边界**。
- 已知局限（写清楚，不留白）：
  1. 严格局部零模型（最大杆跨度 1.0）几乎等同模型本身，因此 R≈1 只能说明
     "再局部的重排也保得住响应"，**不能**升格为"响应与排列无关"；
  2. 中程零模型（r=3）的 A_null(ρ=1) 偏置 0.29/0.59 已被 A10 判为不可用，
     所以"中程排列是否携带响应"在本代**没有答案**，不是答案为零；
  3. DiD 只消去与 ρ 无关的加性偏置；r=3 的偏置明显与 ρ 相互作用（ΔA_null 变号），
     这正是必须剔除它而不是套公式的理由。
