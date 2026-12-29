# E09g — 激活比 $A$ 对阈值规则 $\theta$ 的稳健性（P2）

等级：`E4_local_numeric`。状态：**已冻结**（先注册，后计算）。

## 0. 为什么这条协议必须存在

E03d 当年就是栽在"结论依赖阈值族"上：结论在一个 $\theta$ 上成立、在相邻的 $\theta$ 上换个样子，
而报告里只写了一个 $\theta$。当前仓库对 $A=v_+/v_-$ 的一切引用都默认 $\theta=0.5$
（`experiments/E03/run_e03.py:50` 的 `PARAMS["theta"]`，`toe_cx/causal_model.py:122,214` 用它定义
`act` 事件），而 $L$ 的整条讨论（E09 → E09b → E09e）都建立在 $A$ 上。

所以 E09g 只问一件事：**把 $\theta$ 换掉，$g=A^{\mathrm{sat}}-A^{\mathrm{lin}}$ 还站得住吗。**
这个问题不回答，$g=0.011514$ 就只是一个"在某个特定阈值规则下"的数，而不是系统的性质。

## 1. 只回答一个问题，两个层级

跨 $\theta\in\{0.25,\ 0.5,\ 0.75\}$，$g(\theta)$ 是否保持**符号与量级**。

- **R1（replay，纯分析，分钟级）**：$\theta$ 只决定"何时算作激活"，**不进入动力学** $x_v(t)$；而
  26 个带节点的逐子步驱动 $a(t)$ 已经在缓存里（`data/derived/E09b_raw.json` 的
  `committed.drive_min` 是饱和侧的驱动、`linear256.drive_min` 是去饱和侧的驱动）。用**同一个**
  标量积分器 `E09.integrate_scalar` 在这些 $a(t)$ 上重取 $\theta$ 穿越时刻，即得
  $A^{\mathrm{sat}}_{\mathrm{rep}}(\theta)$、$A^{\mathrm{lin}}_{\mathrm{rep}}(\theta)$、$g_{\mathrm{rep}}(\theta)$。
- **R2（lattice，实测，4 次 $m=256$ 运行 ≈ 28 分钟）**：把 $\theta$ 当**模型参数**改掉，重跑
  committed 与 linear 两侧（$\theta=0.25$、$0.75$ 各两次），得 $A^{\mathrm{sat}}_{\mathrm{lat}}(\theta)$、
  $A^{\mathrm{lin}}_{\mathrm{lat}}(\theta)$、$g_{\mathrm{lat}}(\theta)$。$\theta=0.5$ 的单元格**不重跑**，
  直接继承 `E09b_raw.json` 的 `committed` / `linear256`（同代码、同种子、同 $m$）——重跑一遍只会
  多付 7 分钟买同一个数。

**层级关系（写死，不允许事后调换）**：R2 是实测，R1 是代理。R1 只有通过 G1 才有资格被引用；
两者在 $\theta=0.5$ 同时存在时，若 R1 与 R2 的 $g$ 差超过 $0.04$（E09b 既有的 `BAR_B`），
**必须报告 R2、把 R1 标为不可用**，不得挑对结论更顺的那个。

## 2. 门（先过门，再谈结论）

- **G1 replay 锚点（只关 R1 的资格）**：$\theta=0.5$ 处 replay 的两侧比值必须与 E09b 台账实测
  吻合：$|A^{\mathrm{sat}}_{\mathrm{rep}}(0.5)-1.25482|\le0.04$ 且
  $|A^{\mathrm{lin}}_{\mathrm{rep}}(0.5)-1.243306|\le0.04$（两个台账值取自
  `evidence/ledgers/E09b_summary.json` 的 `A_meas_act` / `A_lin_line_act`，`BAR_B=0.04` 也是 E09b 的既有线，
  不新设阈值）。不过 ⇒ R1 记 `not_estimable`，$g(\theta)$ 只能由 R2 给出。
- **G2 覆盖**：每个 $(\theta,\text{side})$ 至少要 4 个可用节点（`E08.fit_line` 的既有门槛）。
  不足即该单元格记 `not_estimable`；**不得**少点硬拟合、不得为凑点数改节点集、不得改 band。
- **G3 链路校验**：R2 在 $\theta=0.5$ 上必须复现台账 $g=0.011514$（差 $\le10^{-6}$）——这条只校验
  估计器链路没被改动，不是科学主张。

## 3. 判据（冻结，先于任何 $\theta\ne0.5$ 的数）

- **S1（主判据）**：在所有两侧都可估的 $\theta$ 上，
  $$\operatorname{sign} g(\theta)\ \text{一致}\quad\text{且}\quad \frac{\max_\theta |g(\theta)|}{\min_\theta |g(\theta)|}\le 2.0 .$$
  比值 $2.0$ 是**先验**的"同量级"（差一倍以内），不是从数据里挑出来的。
- **S2（只报告）**：$g(\theta)$ 在每个 $\theta$ 的具体数值、以及 $f(\theta)=1-|A^{\mathrm{lin}}_{\mathrm{rep}}(\theta)-A^{\mathrm{sat}}_{\mathrm{meas}}(\theta)|/|g(\theta)|$
  （E09b 的 $f$ 定义逐字沿用，只把 $\theta$ 变成自变量；$f$ 只在两侧都有数时报告）。
  $f$ 是点估计，不设通过线，也不能翻转 S1。
- **判决**：
  - S1 成立且 G1/G2/G3 都过 ⇒ `PASS` / `supported`：$A$ 对 $\theta$ 的这一族变换稳健，$L$ 的讨论可以
    继续在 $\theta=0.5$ 上表述，且这一表述现在有跨 $\theta$ 的证据。
  - S1 不成立 ⇒ `FAIL` / `rejected`（`failure_type=definition_wrong`）：$A$ 的定义绑定了阈值族。
    **必须写明**：$L$ 的讨论需要在每个 $\theta$ 上重述，$g=0.011514$ 不得再被当作"系统的"数来引用。
  - 可估 $\theta<2$ ⇒ `QUARANTINED`（`tool_wrong`）：覆盖不足，测到的不是 $A$。

**定向预判（可被推翻，先写下）**：我预期 $g$ 随 $\theta$ 单调、且 $\max/\min<2$——理由是 $\theta$ 变大
只是把两侧的到达时刻都往后推，$A$ 是同一批节点的**斜率之比**，一阶上抵消。若实测比值 $>2$，
说明这个"一阶抵消"的想法是错的，方向感必须如实上报，不得改用另一个 $\theta$ 网格来补救。

## 4. 不做的事（红线）

- 不挑使结论最干净的 $\theta$；看到结果后不改 $\theta$ 网格、不改 band $d\in[12,24]$、不改节点集、不改 $m=256$。
- 不用 $f$ 的点估计冒充结论；$f$ 不合格时只出现在"为什么不能判"的论证里。
- 不把 R1（代理）与 R2（实测）混着报：每个数都标明来源层。
- 不改 $\theta=0.5$ 的任何既有裁决（E09/E09b/E09e 的判决原样保留）。

## 5. 产物

`experiments/E09g/{PREREGISTRATION.md,run_e09g.py}`、`evidence/ledgers/E09g_summary.json`、
`evidence/receipts/*_E09g-*.json`、`data/derived/E09g_raw.json`（逐次落盘，中断可续）。

## 6. 成本

R1：秒级。R2：4 次 $m=256$ 格网运行，按 E09b 实测单次 ≈ 400–430 s 计，单核 ≈ 28 分钟；
在 E09e 的 $m=1024$ 跑动期间并行执行会各自变慢，分片落盘保证不重复付费。
