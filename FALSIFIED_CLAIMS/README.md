# FALSIFIED_CLAIMS（已否证台账，append-only）

`verdict.state ∈ {FAIL, KILL}` 的回执会自动在此登记一条 `FC-<contract_sha10>.json`，
字段包含：原主张、冻结判据与阈值、触发否证的输入哈希、种子样本、失败类型
（`conjecture_wrong` / `definition_wrong` / `formalism_wrong` / `tool_wrong`）、一键复现命令、后续去向。

规则（方案 4.4）：
1. 一条严格检验后的否证，科学增量高于十条未检验的自洽推论；
2. 台账条目不得删除，协议修订只能新增版本并保留旧编号；
3. 历史否证案例转为永久回归夹具，防止后续靠放宽阈值把旧错误"复活"为通过。
