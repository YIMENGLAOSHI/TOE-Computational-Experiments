# GitHub Actions 工作流普查与 CI 止血清单

- 扫描对象：YIMENGLAOSHI 自有仓库（`files_scanned=55`，仓库总数 136）
- 方式：**只读**静态扫描（API 取默认分支树 + raw 文件），不执行任何仓的 CI，不改动任何文件
- 命中缺陷：105 条 / 涉及 45 个仓库；其中严重级 1 条，涉及 1 个仓库

## 按规则汇总

| 规则 | 级别 | 命中 | 说明 |
|---|---|---|---|
| `F4_missing_timeout_minutes` | 中 | 58 | 作业无 timeout-minutes，长跑会占死 runner。统一给 10-25 分钟。 |
| `F5_no_concurrency_guard` | 低 | 46 | push 触发无 concurrency，短时间内重复排队浪费额度（含付费分钟）。 |
| `F2_continue_on_error` | 严重 | 1 | 用 continue-on-error 掩盖红灯，等于让 CI 说谎。删除或改为显式 Known Gaps 台账。 |

## 按仓库汇总（Top 20）

| 仓库 | 缺陷数 | 严重 | 规则 |
|---|---|---|---|
| ai-revit-refactored | 5 | 1 | F2, F4, F5 |
| petro-index | 5 | 0 | F4, F5 |
| evidence-schema | 4 | 0 | F4, F5 |
| garden-cases | 4 | 0 | F4, F5 |
| garden-matfalsify | 4 | 0 | F4, F5 |
| garden-memristor | 4 | 0 | F4, F5 |
| garden-nv-char | 4 | 0 | F4, F5 |
| garden-sindy-null | 4 | 0 | F4, F5 |
| njmu-literature | 4 | 0 | F4, F5 |
| petro-bio-platform | 4 | 0 | F4, F5 |
| score-universal-ir | 4 | 0 | F4, F5 |
| ai-capsule | 2 | 0 | F4, F5 |
| bloom-scores | 2 | 0 | F4, F5 |
| eda-coverage-audit | 2 | 0 | F4, F5 |
| flora-vcell-audit | 2 | 0 | F4, F5 |
| flow-topological-storage | 2 | 0 | F4, F5 |
| garden-baserate | 2 | 0 | F4, F5 |
| garden-contamination | 2 | 0 | F4, F5 |
| garden-ecosystem | 2 | 0 | F4, F5 |
| garden-entropy-protocol | 2 | 0 | F4, F5 |

## 立刻要改的（严重级明细）

- **ai-revit-refactored** · `ci.yml` · `F2_continue_on_error`：masks a failing check; plan 4.5 forbids this

## 覆盖度（同样重要）

- 有工作流的仓库：**45 / 136**，其余仓库默认分支里根本没有 `.github/workflows/` —— 它们不受任何 CI 保护，方案里的「主干常红」问题在它们身上表现为「从未变绿过」。
- 脚本级 F1（`.format()` 吞 `${ }`）本次在方案点名的 8 个仓的前 120 个脚本里没有命中：要么根因已修，要么生成器不在被扫描的路径/深度内。这条**不能**当成「已经没有 F1 了」。

## 解读边界

- 静态扫描只能指出**结构缺陷**，不能证明某个 job 的失败原因；方案点名的 4 个红灯仍需按 `ci/CI_FIX_PLAYBOOK.md` 逐 job 复现。
- `F7_unpinned_action` 命中量大是正常现象（`actions/checkout@v4` 之类），本扫描只对 `@master/@main/@latest` 报警，不对 `@vN` 报警。
- 无工作流的仓库不在分母里：`files_scanned=0` 的仓视为未覆盖，而非通过。

生成：`python ci/make_ci_triage_report.py`（本文件由脚本产出，请勿手改数字）。
