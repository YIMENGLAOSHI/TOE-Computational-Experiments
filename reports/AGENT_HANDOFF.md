# AGENT_HANDOFF — 接手说明：现状、踩过的坑、下一步规划

面向**下一个接手的 agent**。写给没有本会话记忆的读者。
本页所有数字都由脚本产出，复算命令附在 §4；请勿在任何文档里手写数字（§3 第 8 条解释了为什么）。

## 0. 一句话现状

TOE 的 E01–E09f 已执行并入库：**16 条协议台账**（supported 7 / inconclusive 5 / rejected 4）、
**178 张活跃回执**、135 条跨协议一致性检查通过、346 项测试通过（1 项 expected failure 是刻意的）、
五维闸门 GREEN、CI 全绿。**唯一悬着的科学问题是 $L$**（每节点 logistic 饱和延迟能否解释激活家族比值位移），
而它现在卡在**算力形态**上而非判据上：判定 $L$ 需要 $m\approx900$–$1024$ 的子步分辨率，
`LocalCausalDAG` 的历史缓冲使内存 $\Theta(m\times n)$，本机 3.9 GB / swap 0 装不下 $m=1024$。

## 1. 结论链（一行一条，细节在 `reports/PROGRAM_STATUS.md`）

| 协议 | 判据要点 | 结论 | 契约前缀 |
|---|---|---|---|
| E01 | 植入方向性的基本传播判据 | rejected | `4587f302` |
| E02 | 度分布零模型对照 | supported | `2bb508ba` |
| E03 | 持续前沿幅值随尺度漂移 | rejected | `7f9fba2c` |
| E03b / E03c | 尺度外推 / 随机图稳健性 | inconclusive ×2 | `e7c9d728` `b30898c8` |
| E03d | 旋转正对照 + 对合（**口径错**，档位无功率） | rejected | `81956558` |
| E03e | 有功率档位上 $H_{same}$：$sup\_R=1.220126$ | supported | `fdb80e53` |
| E03f | $m=512$ 平台稳定（**只到"稳定"，不到"渐近"**） | supported | `5fa44ecb` |
| E04 | 因果锥与上游泄漏判据 | supported | `70f81d05` |
| E05 | 去饱和极限逐位复现 onset 前沿，但 $A$ 不复现（差 1.4%） | supported | `8558bb1c` |
| E08 | 亚桶首达时间仪器与全场 $sup\_R$ 一致（差 0.008778） | supported | `60121e49` |
| E09 | $L$ 在**绝对时刻**上被否证（激活误差 0.52–0.94 bucket，符号全偏早） | rejected | `b00bdf00` |
| E09b | 比值空间判据：阈宽于效应 ⇒ **自判效力不足** | inconclusive | `f5174b24` |
| E09c | 区间传播 $\delta t=1/W$：$g$ 未分辨 ⇒ 仪器不可判定 | inconclusive | `a11da83e` |
| **E09d** | 更正 $\delta t$ 为 $1/m$：$g$ 分辨了，$f$ 反而更宽 | inconclusive | `8b96a50e` |
| **E09f** | $m=512$ 标定档：**只判仪器** | supported | `4f21fc9e` |
| E06 | 已注册**未执行**（代理给不出左右不对称；expected failure 是设计的一部分） | — | 见 `experiments/E06` |
| E09e | 已注册**未执行**（$m=1024$ 撞内存墙） | — | `experiments/E09e/PREREGISTRATION.md` |

三条最常被误引的数：$sup\_R=1.220126$（远场支撑前沿，**不是**激活前沿）；$A=1.224138$（饱和激活前沿）；
$A^{lin}=1.206383$（去饱和激活前沿）⇒ 待解释效应 $E=0.017755$。

## 2. $L$ 到底停在哪一步

- **E09**（绝对时刻）已否证 $L$：单节点 logistic 的预测延迟方向都不对。
- **E09b** 在比值空间本该再否证一次（点估计 $f=-0.0064$，即 $L$ 几乎不解释位移），
  但我冻结的判定阈宽于效应 ⇒ 自判 inconclusive。
- **E09d** 抓出我自己的一处根基错误：$\delta t$ 应取 $1/m$（`onset/act` 在**每个子步**后写入）而不是
  $1/W$（那属于整数半径台阶估计器）。$\delta t$ 改正后 $g=0.011514\pm0.005336$ **被分辨**，
  可 $f\in[-1.739266,0.628939]$（$\Delta f=1.184103$）仍横跨判决点。
  **教训：分子分母各自分得清 ≠ 比值分得清**（$D\approx g$ 时误差除以小分母）。
- **E09f**（$m=512$）实测：$\Delta f:1.184103\to\mathbf{0.486002}$（比线性 $2.00\times$ **更快**，每翻倍
  $2.44\times$）；中心值只动 $3.8\times10^{-4}$（预算 $g/8=0.001439$）；$f\in[-0.60176,\mathbf{0.370244}]$。
- **一条不体面但必须留档的冲突（§4m）**：$f_{hi}=0.370\le0.5$ 已经满足 E09d 的**判决规则**，
  但 $\Delta f=0.486>0.25$ 触发**功率线**禁止判定。我在看到数据之后**没有放宽任何一条线**——
  那正是 E09b/E09d/E09f 一路在防的动作。所以 $L$ 现在是"仪器判得起、我自己不准判"。
  出路只有把 $\Delta f$ 真正压进 0.25：$m\approx900$（按 E09f 斜率），而不是改常数。
## 3. 本环境/本仓库的硬约束与已付过学费的坑

**网络**
1. 沙箱只通 `api.github.com`，`github.com` 与 git-over-https 均不通。推送只能走 API 脚本：
   `python3 /workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/tools/qwenwork_push_incremental.py
   YIMENGLAOSHI TOE-Computational-Experiments main <msgfile>`。
2. **该脚本必须从 git 索引取文件（`git ls-files -s`）。** 两个反例我都踩过：
   按目录 `rglob` 遍历 → 把 `data/derived/` 里 88 MB 的分层检查点送去 `POST /git/blobs`，GitHub 回
   `422 input was too large`（看起来像网络故障，其实是体积）；改成"跳过 gitignored 路径" →
   **误删了 main 上 10 个"被 pattern 忽略但已提交"的文件**，其中含 `data/derived/E09b_raw.json`——
   那正是 E09d/E09e 复核所用的运行缓存。ignore 规则描述的是 git 可以忽略什么，不是仓库里有什么。
   远端树与本地 `HEAD^{tree}` 现在一致；推送脚本会做逐 blob 比对，不要绕过它。
3. CI 里 provenance 需要完整历史：**`actions/checkout` 必须 `fetch-depth: 0`**，浅克隆会把所有回执
   的引入提交算成 HEAD（我因此吃过一次假绿变假红）。
4. 会话历史里出现过**明文 GitHub PAT**（未写入仓库，但已在对话与脚本参数中出现）。接手者第一件事
   建议让所有者**轮换它**；任何情况下不要把 token 提交进仓库。

**文件写入**
5. `Path.write_text()` 以 `"w"` 打开 ⇒ **先截断**。一次 `UnicodeEncodeError`（emoji 写成
   `"\ud83d\udea8"` 产生游离代理对）把 `reports/PROGRAM_STATUS.md` 抹掉 440 行，全靠 git 恢复。
   本页及所有文档改写一律用 `tmp 文件 + os.replace()`（atomic）。守卫：
   `tests/test_docs_consistency.py::test_program_status_is_not_truncated`（章节锚点齐全 + 尺寸下限）。

**长任务**
6. 后台进程会被回收：`nohup`、`setsid` 都逃不过单次工具调用结束时进程组被杀（实测 45 秒即 `Terminated`）。
   长跑一律**分片**：`python3 -u -m experiments.E09f.run_e09f --mode shard --tag <key> --seconds <N>`，
   每层写检查点，下一轮从检查点继续。
7. **从检查点恢复必须重新 `mod.initialize(prm, None, random.Random(seed))` 再覆盖 state**：
   `step()` 依赖 `self.p/_src/_ddist/_hops/_order`，只反序列化 state 会在恢复后的第一层
   `KeyError: lambda_leak`。E09e 当初的等价性检验**没抓到**它（那 27 层在一个调用里跑完、从未 resume）。
   守卫：`tests/test_e09f.py::TestResumeIsExact`（跨越恢复边界、要求逐位相同；另有一条专门复现旧失败）。
8. **内存是 $\Theta(m\times n)$，不是时间**：`toe_cx/causal_model.py:190` 每**个子步**向 `state.hist`
   追加一行 $n=75{,}625$ 的 Python float 列表（≈1.4 MB/行），`keep≈m+margin` 已有裁剪但队列长度仍随 $m$ 线性。
   实测（fresh process，26 个跟踪节点）：

   | $m$ | 单层耗时 | 单层后峰值 RSS | 27 层能否完成 |
   |---|---|---|---|
   | 128 | 7.8 s | 626 MB | ✓（E09e 等价性检验用的就是它） |
   | 512 | 37.3 s | 1734 MB | ✓（E09f 两次运行完成，16.8 分钟/次） |
   | 1024 | ~68 s（按 $m$ 线性推断） | **>3 GB，单层未完** | ✗ 本机 `MemTotal=3916 MB, SwapTotal=0` |

   把 `track_inputs` 全部关掉**照样**爆——所以主因不是我的驱动序列缓存。相关记录：
   `experiments/E03d/PREREGISTRATION.md:117`（早写下"历史轨迹留在 hist 而时延只需回看 $m$ 步"），
   这次是把它撞成了硬失败。

**证据与文档**
9. `Contract.sha256(stable=True)` **故意**丢弃墙钟字段：修完 bug 重跑不会换契约前缀。所以"哪版代码
   产出了这张回执"由 `evidence/provenance.json` 单独记录（含 `code_fingerprint`）。当前 204 条记录，
   其中 **182 张回执由"已非今日"的代码产出**——这是事实，不是待修的 bug，别靠重发旧回执抹掉它。
10. 回执与 `provenance.json` **必须分两次提交**：回执只有先存在，`ci/provenance.py` 才能把它追溯到引入
    提交；同一提交里做不到。第二次提交只改 `evidence/provenance.json`。
11. **文档里的数字一律脚本生成**：`python3 ci/sync_doc_numbers.py`（幂等，回执数/测试数/probe 数）。
    我本轮凭记忆在提交正文写了"179 receipts"，真值 178，已在下一次提交里更正而非 amend——
    提交正文里的错也是记录的一部分。

## 4. 复现链（照抄可用）

```bash
cd /workspace/31bebaac-182b-406e-b3ae-1b3a09da444d/work/output/TOE-Computational-Experiments

# 只读分析/复核（不新增测量，秒级）
python3 -u -m experiments.E09d.run_e09d --mode full          # 读 data/derived/E09b_raw.json
python3 -u -m experiments.E09f.run_e09f --mode assemble      # 读 data/derived/E09f_raw.json

# 长跑（分片，每片 <~13 分钟；层检查点在 data/derived/E09*_ckpt_*.pkl，未跟踪）
python3 -u -m experiments.E09f.run_e09f --mode shard --tag committed512 --seconds 700
python3 -u -m experiments.E09f.run_e09f --mode shard --tag linear512   --seconds 700

# 每次新增证据后必须走的链（顺序有意义）
python3 ci/make_receipt_index.py --experiment E09f --out-md reports/E09f_receipts.md \
        --out-json evidence/ledgers/E09f_receipt_index.json
python3 ci/verify_receipts.py --dir evidence/receipts            # 期望 verified=178 failed=[]
python3 -m toe_cx.gatekeeper --dir evidence/receipts --out reports/gate.json   # 期望 GREEN
python3 ci/check_cross_protocol.py                                # 期望 135 passed, 0 failed
python3 ci/sync_doc_numbers.py                                    # 期望 touched 后 idempotent
python3 -m unittest discover -s tests                             # 期望 346 pass / 1 expected failure
python3 ci/provenance.py && python3 ci/provenance.py --check      # 第二次提交里带上
```
## 5. 未来工作规划（按价值/成本排序，含"什么情况下应当放弃"）

### P0 — 让 $m\ge967$ 在本机跑得起来：`state.hist` 环形化（+$L$ 的正式判定）
- **做什么**：把 `toe_cx/causal_model.py:190` 的逐子步 `append(list)` 换成定长 `numpy` 环形缓冲
  （float64）。$n=75{,}625$ 时 Python 行 ≈1.4 MB、float64 行 ≈0.61 MB，$m=1024$ 的历史从 ~1.5 GB
  降到 ~0.62 GB，配合复用临时数组应能进 3.9 GB。
- **唯一的通过条件**：改动后必须与**冻结路径逐位相同**。已有门：`evidence/ledgers/E09e_equivalence.json`
  （重算 E09b 缓存的 $m=128$ 全 27 层，时刻差严格 $0.0$）。**扩一条到 $m=512$**（已有缓存可比）。
- **精度陷阱（会咬人，先写在这）**：`toe_cx/causal_model.py:167` 的时延项按索引取行（安全），但
  `:265` 的 `peak_inventory = max(sum(s) for s in state.hist)` 依赖 **Python 左结合的 `sum`**；
  `numpy.sum` 用成对求和，**位不等价**。所以要么保留 Python 累加顺序（`row.tolist()` 后 `sum`），
  要么把 `peak_inventory` 从等价性比较中显式分离出来并单独说明。别用"误差在 $10^{-16}$ 内"糊过去——
  本仓库所有裁决都建立在逐位相同上。
- **失败即停**：若无法做到逐位相同，**P0 作废**，$L$ 继续留在"待判 + 明确价码"，转 P1/P2。
  这条不是可 negotiable 的：近似相同 = 换了实验。
- **通过之后的流程**（全部已就绪）：`experiments/E09e/run_e09e.py --mode shard --tag committed1024`
  与 `--tag linear1024`（约 31 分钟/次，分 8–10 片），再 `--mode full` 出台账。
  E09e 的判据**早已冻结**：$\delta t\le0.00103447$、$\Delta f\le0.25$、$f_{hi}\le0.5$、漂移预算 $g/4$；
  $m=1024$ 按 E09f 斜率预期 $\Delta f\approx0.20$。
- **预期结论与两种出口**：$f_{hi}\approx0.24\le0.5$ ⇒ $L$ 被否证（与 E09 一致，且在比值空间站住）；
  若意外落到 $f_{lo}\ge0.5$，E09e PREREG §4 已写明必须回头核对 E09 测的是不是同一个量——
  **不得**直接宣布"L 成立"。

### P1 — 把"功效阈与判决点不自洽"变成一条通用守卫（§4m 的发现，零算力）
- **做什么**：新增纯函数 + CI 检查：给定 (点估计 $c$、半宽 $h$、判决点 $d$、功效线 $B$)，
  报告 $h\le B$ 与 $|d-c|$ 是否自洽——即功效线**有没有可能**比判决规则更严而吞掉已到手的结论。
  本例：$c\approx-0.116,d=0.5,B=0.25$ ⇒ 排除 $d$ 只需 $h\lessapprox0.62$，$B$ 严了约 2.5 倍。
- **回望三条历史判据**（E09b 的"阈宽于效应"是反方向同一种病），只报告、**不改写任何旧裁决**。
- **成本**：约 20–30 分钟纯代码 + 测试。**价值**：这是本仓库最可迁移的一条方法论产出。

### P2 — $A$ 对阈值规则 $\theta$ 的稳健性（E03d 的教训还没还完）
- **做什么**：`E09`/`E09b` 已在缓存里存了去饱和模型的**逐子步驱动序列**（`data/derived/E09b_raw.json` 的
  `drive_min`），因此可以纯分析地在 $\theta\in\{0.25,0.5,0.75\}$ 下重取 `act` 时刻、重算 $A$、重算 $g,f$。
  **不需要任何新格网运行**（分钟级）。
- **为什么重要**：E03d 当年就是栽在"结论依赖阈值族"。目前 $A$ 的一切引用都默认 $\theta=0.5$，
  而 $L$ 的整条讨论都建立在 $A$ 上。若 $g$ 随 $\theta$ 显著变化，$L$ 的问题本身就需重新表述。
- **建议编号**：E09g（先注册再算；判据必须是"跨 $\theta$ 的 $g$ 是否保持符号与量级"，
  而不是"挑一个让结论最干净的 $\theta$"）。

### P3 — 两件收尾工作
- **E06 永远保持"已注册未执行"**，其 expected failure 是代理缺陷的活证据；
  `ci/check_e06_status.py` 会拦住任何偷偷执行。别为了让 CI 全绿去"修好"它。
- **两套 $sup\_R$ 估计器的正式对账**：E08 已比较过（差 0.008778），但 E09c/E09d 又暴露"两套分辨率
  对应两套主张"的更深问题。值得一次 E10 级别的整理（注意：仓库历史里 `E10` 这个名字已被 provenance
  工具化占用过，编号请以 `experiments/` 下现有目录为准）。

## 6. 红线（这些是我本轮/历轮真实付出代价后才确立的）

1. **看到数据之后不调阈值、不换 $\delta t$、不改判决点。** `pf["exclusion_rules"]` 是给人看的约束，
   不是装饰。E09b 的 `BAR_B=0.15→0.04` 是**收紧**且当时结果变弱，所以可自证清白；把线**挪向**答案一侧不可。
2. **不用点估计冒充结论。** $\Delta f$ 不合格时，$f=-0.0064$ 这种数只能出现在"为什么不能判"的论证里。
3. **不重发旧回执来抹掉历史**（`superseded/<prefix>/MANIFEST.json` 的归档方式才是允许的）。
4. **不假设"稳定"等于"渐近"**（E03f 的措辞已被 E08 用实测推翻过一次）。
5. **不在文档里手写数字**，不凭记忆写提交正文（见 §3 第 11 条）。
6. **不把 `github.com` 当成可达**，不绕过逐 blob 校验；索引驱动的推送脚本是唯一入口。

## 7. 接手后的头三十分钟

1. `git log --oneline -8`（最近：E09d 更正 $\delta t$ → E09e 注册→内存墙实测→E09f 注册 + 执行）；
   `python3 -m unittest discover -s tests` 应得 346 pass / 1 expected failure。
2. 读 `reports/PROGRAM_STATUS.md` 的 §4h→§4m（本仓库的"错误史"，比结论更有指导价值）。
3. 决定走 P0 还是 P1/P2：P0 是唯一能把 $L$ 关掉的路，但它先要过逐位等价性这道门；
   P1/P2 零算力且各有独立产出，可并行。
4. 任何新增证据走 §4 的链条 + §3 的两段提交（回执一次、`provenance.json` 一次），然后
   `qwenwork_push_incremental.py` 推送并等 Actions 变绿再收工。

## 8. 一句话留给下一位

这份档案最值钱的不是七个 supported，而是那五处**我自己写错又被自己抓住**的地方
（E09b 的阈宽于效应、E09c/e 的 $\delta t$ 与 $m$/bucket 单位、E09f 的两道门互斥，加上本轮的
`write_text` 截断与"按 gitignore 推送删掉已跟踪文件"）。请把它们当成默认怀疑清单，而不是背景故事。
