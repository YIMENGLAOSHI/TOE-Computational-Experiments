# 主张登记表（引用，不复制）

本目录只登记"哪条主张、由谁承载、允许到什么证据等级"。理论正文与 Lean 证明的真源在
`TOE-SYLVA`；索网/分形猜想正文在 CDSI 的猜想文档；契约里只出现 `theory_claim_id` 编号。

三条硬规则（源自两份方案的 §四、§十）：

1. **词面相似不是接口。** `rank(B)` 不是规范代数；层级重采样不是 RG；相似维数不是
   Hausdorff 维数；`d_s` 接近 2 不是"时空维数被导出"。登记时必须写"可做的最强映射"与
   "禁止的跳跃"两栏（`claims/claims.csv` 的 notes 列）。
2. **等级不由提出方授予。** 契约要求 `reviewer != executor`，`sim_only=true` 把上限钉在
   `E4_local_numeric`，含 `assumed` 来源参数时不允许升级到仪器级。
3. **负结果同等入册。** 被否证的主张保留编号与判据，修订只能新增版本。

机器可读版：`claims.csv`。回执通过 `bind_claim(claim_id, equation_id, result_id)` 与之相连。
