# CI 止血手册（P0，对应方案 §4.5 与 §1.3 的实测红灯）

本文件是**给你自己动手改上游仓**用的，本仓不代为修改任何上游仓库。
每条都写清现象、根因方向、修法、发布门禁。

## 0. 先做安全项（最高紧急）

1. 吊销所有曾以明文出现在对话/文档/脚本里的 GitHub token，改用 fine-grained PAT（最小权限、最短有效期）。
   本次会话里那个 `ghp_…` token 已经出现在明文里——**按方案 §七 第 1 条，它应当被视为已泄露并立即轮换**。
2. 若 token 曾进入任何 Git 历史：`git filter-repo` 清洗 + 开启 Secret Scanning / Push Protection。
3. 公开仓与私有仓边界复核：本仓只写公开可复算内容；`ctdna-internal-archive` 类含逐患者材料的仓必须保持 Private，公开仓内只放脱敏聚合量。
4. 在本仓 `toe_cx/gatekeeper.py` 的 `SECRET_PATTERNS` 已固化 `ghp_` / `github_pat_` / PRIVATE KEY / password / patient_id / DAR / IRB 扫描，可直接复用到其它仓的 CI。

## 1. 四类根因（覆盖方案点名的 5 个红灯）

| 根因 | 命中仓 | 症状 | 修法 |
|---|---|---|---|
| **A. Python `.format()` 吞掉 `${{ ... }}`** | vehicle-universal-ir、bioir-spec、seam-audit、evidence-schema 的 docker-publish | `denied: denied`（登录时 secret 为空/被截断） | 生成 YAML 一律改 `.replace()` 或 Jinja2；CI 里加 `actionlint` + 本仓 `ci/scan_workflows.py` 静态门 |
| **B. 无头渲染 / 环境缺依赖** | CDSI `sanity`（18 秒失败） | MuJoCo 找不到 GL 后端；requirements 未钉版本 | 钉死 `requirements.lock`；显式 `MUJOCO_GL=osmesa` 并写 egl 回退；sanity 60 秒内 100% 通过才允许合并 |
| **C. 导入/语法/模板级快败** | garden-sim2real `check`（5 秒失败） | 秒级失败几乎总是 import 路径或 YAML 模板 | 加 `python -m compileall` + `python -c "import <pkg>"` 前置步；YAML 由模板生成时先跑 `scan_workflows.py --fail` |
| **D. 契约/一致性失败** | vehicle-universal-ir `conformance.yml`、`release - v0.1.0` | AST 白名单超限、两段语义测试向量未同步 | 先修白名单/测试向量，再谈发布；`release` 门禁 = conformance 全绿 ∧ actionlint 全绿 ∧ 镜像推送成功 |
| **E. 底层数值/理论口径冲突** | TOE-SYLVA `Spectral Budget Splice`（23/24 通过，仅它红） | 阈值漂移 / 数值病态 / 脚本 bug 三者之一 | 拆成 PR 快筛 + Nightly 全量；输出显式错误码 + 失败样本 JSON；禁止 `continue-on-error: true`；确属未解缺口则转 `Known Gaps` 台账显式登记 |

## 2. 立刻可跑的自查

```bash
# 本仓（已内置）
python ci/scan_workflows.py --paths .github/workflows --fail
python -m toe_cx.gatekeeper --self-test

# 全账号工作流普查（只读，需要 GH_TOKEN）
python ci/scan_workflows.py --github YIMENGLAOSHI --out /tmp/workflow_findings.json
```

`--fail` 只在 F1（format 吞 `${{`）与 F2（continue-on-error 掩盖红灯）出现时返回非零——
这两类是"CI 在骗人"，其余（缺 timeout、无 concurrency、动作未 pin）是稳健性问题，登记但不拦。

## 3. 建议的统一发布门禁（所有活跃公开仓）

```yaml
# 需要同时满足，才允许打 tag / 出 Release
- conformance / tests 全绿
- actionlint + scan_workflows --fail 全绿
- 回执可离线复核：python ci/verify_receipts.py --dir evidence/receipts
- 五维验收闸 GREEN：python -m toe_cx.gatekeeper --dir evidence/receipts
- 镜像推送或包发布成功，且 tag 与 commit_sha 在回执里可追溯
```

## 4. 门禁不可绕过的设计点

- 回执文件命名带契约哈希：换协议 → 新文件名，旧回执不被覆盖（`superseded/` 留痕）。
- 预注册文件哈希写进契约，写回执时重新计算磁盘哈希；改阈值即拒收。
- `reviewer == executor` 直接判契约无效（自证通过被代码拒绝，而不是靠自觉）。
- 负对照必须"确实开火"：`inplace_broken` / 空图 / schema 坏样本任一未触发 → QUARANTINED。

## 5. 补充：F8 = 连 job 都不会启动的失败（本仓真实踩过两次）

`startup_failure` 的特征是 **run 结束、jobs 列表为空**：CI 没跑任何测试，却显示 failure，
很容易被当成"测试挂了"而没人去看 YAML。两个真实来源：

| 触发 | 现场 | 修法 |
|---|---|---|
| 步骤名里有未加引号的冒号 | `- name: E03c reduced matrix (DiD null: neutral AND percolating)` | 改名用破折号，或整体加引号 |
| 步骤名里写了裸 `${{ }}` | 守卫步骤自己用了 `${{ ... }}` 示例 | 名称里不要放表达式（本仓曾因此在 CI 上直接 startup failure） |
| `run: \|` 块里有顶格正文 | heredoc 内容退回第 0 列，块被截断 | 保持块内缩进 ≥ 块缩进 |

`ci/scan_workflows.py` 的 F8 规则 + `tests/test_core.TestWorkflowScanner`（含真实 yaml 解析）
把这三类变成会红灯的检查——**而且必须在自己的仓上先生效**：本仓的 `--paths .github/workflows --fail`
现在每次 CI 都跑。
