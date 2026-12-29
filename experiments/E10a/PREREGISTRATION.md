# E10a — 两套 $sup\_R$ 估计器的正式对账（P3）

等级：`E4_local_numeric`。状态：**已冻结**（先注册，后计算）。**零新仿真**：全部输入都是已提交的派生数据。

> 目录名说明（handoff §5 P3）：`E10` 这个名字在 provenance 工具的历史里被占用过，故本次整理的目录取
> `experiments/E10a`，不复活裸 `E10`。

## 0. 为什么这条协议必须存在

仓库里关于 $sup\_R$ 的一句话，被两台仪器说过两遍，而两个数不一样：

| 仪器 | 读数 | 出处 |
|---|---|---|
| 整数半径台阶（模型自带的支撑前沿拟合，$m=256$ / $512$） | **1.220126** | `data/derived/E03f_cells.json` 的 `T25\|ax0\|rho0.35` 的 `per_m` |
| 亚桶首达时间（离线对 $t(d)$ 做线性拟合，$m=256$ / $512$） | **1.211348 / 1.211544** | `data/derived/E08p_arrivals_m256_ax0.json` / `_m512_ax0.json`，拟合函数 `experiments/E08/evaluate_aligned.py:fit_window` |

E08 当时只说"差 $0.008778$，小于阈 $0.10$"，于是结案。但 E09c/E09d 之后，这件事有了更难看的一面：
**"两套分辨率对应两套主张"**——同一个量在不同离散化下读数不同时，仓库没有一条规则说"以哪个为准、
差多少算差"。本协议只做一件事：把这两个读数放在同一把尺子上，判它们是不是**同一个量的两级量化读数**。

## 1. 只回答一个问题

$1.220126$ 与 $1.211348$ 是同一量的两级量化读数，还是两台仪器在量两个不同的东西。

三个可算子问题（各自独立、各自冻结）：

- **S1（离散仪器的格子）**：整数台阶估计器的可取值在 $T=25$ 上是一组**离散**数
  $L=\{\ sup\_R_0(m)\ :\ m\in\text{E03f 的已扫档}\ \}$。若连续估计器的读数**严格落在 $L$ 相邻两格之间**，
  则它报出了离散仪器无论如何都报不出的数——这是"两级读数"而不是"两套主张"的最硬证据。
- **S2（连续仪器自身稳不稳）**：连续仪器在两档 $m$ 之间只差 $1.96\times10^{-4}$。若它自身的
  $m$ 残差 $\le 0.10\times(\max L-\min L)$，则"差异"不可能来自连续仪器这一侧。
- **S3（时间量化能解释多少）**：把 E08 的 $t(d)$ **吸到 $1/m$ 的子步格点上**（这是整数台阶仪器
  必然做的事）之后重拟合，看 $sup\_R$ 移动多少。若移动量 $\le 0.25\times|\text{两族之差}|$，
  则两族之差**不是**时间量化造成的。

## 2. 输入（只读、逐字冻结）

- `data/derived/E03f_cells.json` → 单元格 `T25|ax0|rho0.35` 的 `per_m.{16,32,64,128,256,512}` 的
  `sup_R0`、`sup_vp0`、`sup_vm0`、`front_far`；并核 `E03f` 的 rung 集合与 `cells/…` 一致。
- `data/derived/E08p_arrivals_m256_ax0.json`、`data/derived/E08p_arrivals_m512_ax0.json` →
  `arrivals{d→t}`（$d\in[-24,24]$ 整数）。
- `data/derived/E08_arrivals.json` → `reference.e03e_contract`（E03e 合约哈希）与
  `reference.{sup_R,v_plus,v_minus}`（提交值），用来核"对账对象没被换过"。
- 拟合函数**逐字复用** `experiments/E08/evaluate_aligned.py:fit_window`（band $d\in[12,24]$），
  **不新写第二个拟合器**——两个拟合器对账会变成三个问题。

**准入门（G0）**：任一输入缺失、或 `E08_arrivals.json.reference.sup_R` 与 `E03f_cells` 的
`per_m.256.sup_R0` 不一致（差 $>10^{-6}$）⇒ `QUARANTINED`（`tool_wrong`），不做任何主张。

### 勘误一（写 §3 第 3 条时差点写成一个必然清空的闸门）

第 3 条最初写"$L$ 只取 `front_far >= 24` 的档"。查表才发现该单元格所有档的 `front_far` 都是
`23.0`：band 上界是 $24$，前沿只铺到 $23$，按原规则**六档全被排除、协议必然 `QUARANTINED`**。
覆盖门改成拟合点数（每侧 $\ge4$，`E08.fit_line` 的既有门槛），`front_far` 只报告、不做门限。
这条勘误发生在**任何吸附后的数被算出来之前**，且改的是我自己的准入闸门，不是判据。

## 3. 变换（先定义，后看数）

1. **吸附**：$\tilde t(d) = \operatorname{round}(t(d)\cdot m)/m$，$m\in\{256,512\}$。
   这一条不是新仪器：它把连续读数显式投影到整数台阶仪器必然所在的格点上。
2. **重拟合**：对 $\tilde t$ 用同一个 `fit_window` 取 $\tilde v_\pm$、$\widetilde{sup\_R}$。
3. **格子**：$L$ 只取 `front_far >= 24`（即覆盖 graded band 上界）的档；不足两档 ⇒ `QUARANTINED`。

## 4. 判据（冻结，先于任何吸附后的数）

设 $\delta = sup\_R^{\mathrm{sub}}(256) - 1.220126$（两族之差，已发表：$\delta=-0.008778$），
$\sigma_c = |sup\_R^{\mathrm{sub}}(512)-sup\_R^{\mathrm{sub}}(256)|$（连续仪器的 $m$ 残差），
$\sigma_d = \max L-\min L$（离散仪器的 $m$ 游走），
$\kappa = \max_m |\widetilde{sup\_R}(m) - sup\_R^{\mathrm{sub}}(m)|$（吸附引起的移动）。

- **S1**：存在相邻 $a<b\in L$ 使 $a < sup\_R^{\mathrm{sub}}(256) < b$，**且** $b-a\ge 0.01$。
  （$0.01$ 是先验的"一格必须比两族之差粗"，否则"落在格间"只是数值噪声。）
- **S2**：$\sigma_c \le 0.10\,\sigma_d$。
- **S3**：$\kappa \le 0.25\,|\delta|$。

**判决（优先级冻结：任一 FAIL ⇒ FAIL；否则任一 INCONCLUSIVE ⇒ INCONCLUSIVE；否则 PASS）**
- 三条都过 ⇒ `PASS` / `supported`：同一量的两级量化读数。**并且**从此 $sup\_R$ 的引用必须带
  （仪器、band、$m$）；任何 4 位小数的单值都记为**欠规定**。
- S1 不成立 ⇒ `FAIL` / `rejected`（`failure_type=definition_wrong`）：两族量的不是同一个量，
  1.220126 与 1.211348 之间必须选一个并说明另一台仪器为何不算数。
- S2 不成立 ⇒ `FAIL` / `rejected`（`failure_type=instrument_wrong`）：连续仪器自身在两档间不稳，
  则它不能当"连续尺"用。
- S3 越界（$0.25|\delta|<\kappa\le 0.75|\delta|$）⇒ `INCONCLUSIVE`（差异由时间量化部分解释，
  未达"不是量化"的强结论）；$\kappa>0.75|\delta|$ ⇒ `PASS` 但结论改写为**"差异就是时间量化"**，
  且 S1 的读法随之改为"同一读数在两种时间格点下的位移"。

## 5. 停条件

- 吸附后任一侧可用点 $<4$（`E08.fit_line` 的既有门槛）⇒ 该档记 `not_estimable`，
  $\kappa$ 只用可估档；两档都不可估 ⇒ `QUARANTINED`。
- 任何一步需要**改 band、改 $m$、改 $L$ 的入选规则**才能让判据成立 ⇒ 停下，按 FAIL 报。

## 6. 明确不做

- 不重跑 E03e/E03f 的格网，不改它们的 $m$ 集合，不给整数台阶仪器换拟合带。
- 不改 E08 的拟合器、不换 band、不动已提交的 1.211348/1.211544。
- 不复活任何旧裁决：E08 的"小于阈 0.10"仍在，本协议只是把"小于阈"升级成"为什么小"。
